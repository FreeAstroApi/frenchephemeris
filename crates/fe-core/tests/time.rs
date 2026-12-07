// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-FrenchEphemeris-Commercial
// Copyright (C) 2026 Gabriel Naulleau EI, trading as FreeAstroAPI
//! Time scales vs Swiss (black-box julday/revjul/deltat) and ERFA (dtdb).
//! Fixtures: tests/fixtures/time/gen_time.py.

#[macro_use]
mod common;

use fe_core::time::*;
use serde_json::Value;

fn fixture() -> Value {
    let p = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/time/time.json");
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// Full fixture including the Swiss-oracle part (private corpus; see tests/common).
fn oracle() -> Value {
    serde_json::from_str(&common::read_oracle("time/time.json")).unwrap()
}

fn bits(v: &Value) -> f64 {
    f64::from_bits(v.as_u64().unwrap())
}

fn cal(v: &Value) -> Calendar {
    if v["cal"] == "G" {
        Calendar::Gregorian
    } else {
        Calendar::Julian
    }
}

#[test]
fn julday_matches_swiss_exactly() {
    require_oracle!("time/time.json");
    let f = oracle();
    let mut n = 0;
    for c in f["julday"].as_array().unwrap() {
        let jd = julday(
            c["y"].as_i64().unwrap() as i32,
            c["m"].as_u64().unwrap() as u32,
            c["d"].as_u64().unwrap() as u32,
            bits(&c["h_bits"]),
            cal(c),
        );
        assert_eq!(jd.to_bits(), bits(&c["jd_bits"]).to_bits(), "{c}");
        n += 1;
    }
    for c in f["known"].as_array().unwrap() {
        let jd = julday(
            c["y"].as_i64().unwrap() as i32,
            c["m"].as_u64().unwrap() as u32,
            c["d"].as_u64().unwrap() as u32,
            c["h"].as_f64().unwrap(),
            cal(c),
        );
        assert!((jd - c["jd"].as_f64().unwrap()).abs() < 1e-9, "{c} -> {jd}");
    }
    assert!(n > 3000);
}

#[test]
fn revjul_matches_swiss() {
    require_oracle!("time/time.json");
    let f = oracle();
    let mut max_dh: f64 = 0.0;
    for c in f["julday"].as_array().unwrap() {
        let (y, m, d, h) = revjul(bits(&c["jd_bits"]), cal(c));
        assert_eq!(
            (y as i64, m as u64, d as u64),
            (c["ry"].as_i64().unwrap(), c["rm"].as_u64().unwrap(), c["rd"].as_u64().unwrap()),
            "{c}"
        );
        max_dh = max_dh.max((h - bits(&c["rh_bits"])).abs());
    }
    eprintln!("revjul max |hour - swe| = {max_dh:e} h");
    assert_eq!(max_dh, 0.0, "revjul hour must be bit-identical to swe");
}

#[test]
fn tdb_vs_erfa_dtdb() {
    let f = fixture();
    let (mut full, mut trunc): (f64, f64) = (0.0, 0.0);
    for c in f["dtdb"].as_array().unwrap() {
        let jd = c["jd"].as_f64().unwrap();
        let v = c["v"].as_f64().unwrap();
        full = full.max((tdb_minus_tt_seconds_full(jd) - v).abs());
        trunc = trunc.max((tdb_minus_tt_seconds(jd) - v).abs());
    }
    eprintln!("TDB-TT max error: full {full:e} s, truncated {trunc:e} s");
    assert!(full < 1e-12);
    assert!(trunc < 0.5e-6);
}

#[test]
fn delta_t_vs_swiss() {
    require_oracle!("time/time.json");
    let f = oracle();
    let mut worst_compat: f64 = 0.0;
    eprintln!("year  swe       default   d(default)  d(compat)");
    for c in f["swe_deltat"].as_array().unwrap() {
        let (y, jd, s) = (c["year"].as_f64().unwrap(), c["jd"].as_f64().unwrap(), c["swe"].as_f64().unwrap());
        let d = delta_t_seconds(jd);
        let k = delta_t_seconds_with(jd, &DeltaTModel::SWISS2_COMPAT);
        if (y as i64) % 100 == 99 || (y as i64) % 100 == 9 {
            eprintln!("{y:6.0} {s:9.3} {d:9.3} {:+9.3} {:+9.3}", d - s, k - s);
        }
        // The fixture holds Swiss's "cold" swe_deltat (ṅ −25.80). Inside a chart before
        // 1800 Swiss has its DE441-based file loaded and corrects to ṅ −25.936; expect that.
        let swiss_in_chart =
            if y < 1800.0 { s + fe_core::time::tidal_correction_seconds(jd, -25.80, -25.936) } else { s };
        if y < 1800.0 {
            worst_compat = worst_compat.max((k - swiss_in_chart).abs());
        } else if y < 1950.0 {
            assert!((k - s).abs() < 0.35, "1800-1950 compat within 0.35 s, year {y}");
        }
    }
    eprintln!("SWISS2_COMPAT max |dT - swe(in chart)| before 1800: {worst_compat:.4} s");
    assert!(worst_compat < 0.02);
}

#[test]
fn delta_t_sanity() {
    // Observed era: USNO values (J2000: 63.83 s; 2020-01-01: 69.3612 s).
    let j = julday(2020, 1, 1, 0.0, Calendar::Gregorian);
    assert!((delta_t_seconds(j) - 69.3612).abs() < 1e-9);
    assert!((delta_t_seconds(2451545.0) - 63.83).abs() < 0.02);
    // Monotone growth into the future, finite in the API range.
    let a = delta_t_seconds(julday(2100, 1, 1, 0.0, Calendar::Gregorian));
    let b = delta_t_seconds(julday(2400, 1, 1, 0.0, Calendar::Gregorian));
    assert!(a > 69.0 && b > a && b < 2000.0);
    assert!(DELTA_T_MODEL.starts_with("FE-DT/2"));
}

/// Delta T vs Swiss table for the report:
/// `cargo test --release --test time delta_t_report -- --ignored --nocapture`.
#[test]
#[ignore]
fn delta_t_report() {
    require_oracle!("time/time.json");
    let f = oracle();
    println!("| year | swe 2.10 (s) | FE default (s) | default − swe (s) | Moon Δλ (\") | SWISS2_COMPAT − swe (s) |");
    println!("|---:|---:|---:|---:|---:|---:|");
    for c in f["swe_deltat"].as_array().unwrap() {
        let (y, jd, s) = (c["year"].as_f64().unwrap(), c["jd"].as_f64().unwrap(), c["swe"].as_f64().unwrap());
        let d = delta_t_seconds(jd);
        let k = delta_t_seconds_with(jd, &DeltaTModel::SWISS2_COMPAT);
        println!(
            "| {y:.0} | {s:.3} | {d:.3} | {:+.3} | {:+.2} | {:+.3} |",
            d - s,
            (d - s) * 0.000152 * 3600.0,
            k - s
        );
    }
}

/// `DeltaTModel::HORIZONS` (= `SWISS_COMPAT`, Swiss Ephemeris 3.00) against Delta T published
/// by JPL Horizons, −9999 … 1950 (fixtures/time/gen_horizons_deltat.py; public JPL data).
#[test]
fn delta_t_vs_horizons() {
    let p = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/time/horizons_deltat.txt");
    let txt = std::fs::read_to_string(p).unwrap();
    let mut n = 0;
    let mut worst: (f64, f64) = (0.0, 0.0);
    for line in txt.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let mut it = line.split_whitespace().map(|v| v.parse::<f64>().unwrap());
        let (jd, hz) = (it.next().unwrap(), it.next().unwrap());
        let d = delta_t_seconds_with(jd, &DeltaTModel::HORIZONS) - hz;
        if d.abs() > worst.0.abs() {
            worst = (d, jd);
        }
        n += 1;
    }
    eprintln!("HORIZONS vs JPL Horizons: {n} epochs, worst {:+.4} s at JD {}", worst.0, worst.1);
    assert!(n > 60);
    assert!(worst.0.abs() < 0.05, "worst {worst:?}");
    assert_eq!(DeltaTModel::SWISS_COMPAT, DeltaTModel::HORIZONS);
}

#[test]
fn horizons_model_is_continuous() {
    let m = DeltaTModel::HORIZONS;
    let (j0, j1) = delta_t_observed_range();
    let j1950 = julday(1950, 1, 1, 0.0, Calendar::Gregorian);
    for &j in &[j0, j1, j1950] {
        let (a, b) = (delta_t_seconds_with(j - 1e-6, &m), delta_t_seconds_with(j + 1e-6, &m));
        // ≤ 0.001 s: the published spline coefficients are rounded to 0.001 s, so knots (1950.0
        // falls on one with the calendar-year argument) carry steps of that size.
        assert!((a - b).abs() < 1.5e-3, "jump at {j}: {a} {b}");
    }
    // At the Gregorian reform (1582-10-15) the calendar-year argument jumps by 0.03 year, so
    // Delta T steps by 0.047 s (Moon 0.007″). Horizons shows no such step there; its exact
    // argument convention near 1582 is not documented. The fixture's worst case (0.040 s) is here.
    let jgreg = 2_299_160.5;
    let (a, b) = (delta_t_seconds_with(jgreg - 1e-6, &m), delta_t_seconds_with(jgreg + 1e-6, &m));
    assert!((a - b).abs() < 0.06, "step at 1582: {a} {b}");
    // Spline / long-term formula join at -720 (Julian 1 Jan): Horizons itself joins within ~0.4 s.
    let jm720 = julday(-720, 1, 1, 0.0, Calendar::Julian);
    let (a, b) = (delta_t_seconds_with(jm720 - 1e-6, &m), delta_t_seconds_with(jm720 + 1e-6, &m));
    assert!((a - b).abs() < 1.0, "join at -720: {a} {b}");
}
