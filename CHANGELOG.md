# Changelog

All notable changes to FrenchEphemeris are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

## 1.6.0 — 2026-12-07

### Changed
- **Swiss-compatible Delta T now follows Swiss Ephemeris 3.00** (released 2026-12-04), which
  takes JPL Horizons' Delta T: the Addendum 2020 spline (calendar-year argument) from −720,
  the Horizons formula 65.62 + 31.351922682·T² s before −720, both corrected from
  ṅ = −25.82 to the DE441 Moon (−25.936″/cy²). New `DeltaTModel::HORIZONS`, which
  `SWISS_COMPAT`, `EngineConfig::SWISS_DELTA_T`/`SWISS_TIME`, `swiss_delta_t=True` and the
  JavaScript package now use. It reproduces Horizons to 0.04 s over −9999 … 1950. Charts
  move only before about 1700: Delta T changes by up to about 3 minutes between 720 BCE and
  1300 CE (Moon up to about 1.7′), and by much more before 720 BCE. From 1955 nothing changes.
  The Swiss Ephemeris 2.10 model stays available as `DeltaTModel::SWISS2_COMPAT` and
  `EngineConfig::SWISS2_DELTA_T`/`SWISS2_TIME`.
- **No future leap seconds.** The CGPM decided in 2026 that no more leap seconds will be
  inserted. `utc_to_jd` / `jdet_to_utc` no longer treat a time as UT1 once
  ΔT − (TAI − UTC) − 32.184 s exceeds 1 s (the Swiss Ephemeris 2 rule for an unknown future
  leap second): UTC is TT − 69.184 s at every date from 2017, as in Swiss Ephemeris 3.00.
  Future UTC inputs move by DUT1 (over 1 s from about 2031, several seconds by 2050).

## 1.5.0 — 2026-10-31

### Added
- **JavaScript package** (`npm install frenchephemeris`): the engine compiled to WebAssembly
  for Node.js, Deno, Bun and browsers, with the mobile data set (1800 to 2400) included.
  Positions, houses, ayanamsas, fixed stars, charts and charts from Mars, with the same numbers as
  the Python package (`crates/fe-wasm`, `js/`, `tools/build_npm.sh`).
- **Every naked-eye star.** The fixed-star catalogue grows from 1,175 to 8,969 objects: every
  Hipparcos star with V ≤ 6.5 that has a Hipparcos 2007 solution, with IAU names where they
  exist and SIMBAD designations otherwise. Every name and designation that worked before returns
  the same star and string (checked key by key). The native library grows by about 2.3 MB.

### Fixed
- Star records whose SIMBAD V magnitude has no bibcode said `no V` in their provenance; they now
  say `V SIMBAD (no bibcode)`. The magnitudes were unaffected.

## 1.4.0 — 2026-10-31

### Added
- **Charts away from Earth** (optional extension: `frenchephemeris.ext.space`, cargo feature
  `space`). An observer on the surface of Mercury, Venus, the Moon, Mars, Jupiter, Saturn,
  Uranus, Neptune or Pluto, at the centre of a world, or at any point in space: positions with
  speeds, azimuth and elevation, houses and angles on the world's own rotation, Earth's
  tropical zodiac or the world's native zodiac, Mars Sol Date and local Mars time. IAU 2015
  rotation models; validated against JPL Horizons (docs/SPACE_REPORT.md).

## 1.3.0 — 2026-10-30

### Changed
- **Works right after `pip install`.** The wheel includes a lossy data set for years 0 to
  2400 (`lite`, 7.7 MB: planets and Sun within 0.007″ of JPL, minor bodies within 0.013″ (Eros 0.03″), Moon within
  0.35″), so no download is needed to start.
- **Lighter default download.** `python -m frenchephemeris.packs download` now fetches
  `modern` (JPL's exact numbers for 1800 to 2401, ~69 MB); the former `standard` set is
  `full` (`standard` still works).
- **Fallback packs.** With exact packs installed, the built in set answers only for dates or
  bodies they do not cover; each result comes from one pack (`Pack::with_fallback`,
  `Engine(..., fallback_packs=[...])`, `FRENCHEPHEMERIS_NO_FALLBACK=1` to disable).

### Added
- `tools/build_ext_pack.py --source-pack <pack> --source-bodies planets`: refits of our own
  packs across source seams (DE441/DE442 at 1550); `tools/fetch_bundled_packs.py`.

## 1.2.0 — 2026-10-30

### Added
- **J.N. Bhasin ayanamsa**: Lahiri − 1°07′, the rule in Bhasin's introductory note to his
  translation of *Sarvarth Chintamani* (1′18″ below Swiss's mode of this name).
- **"Vedic"/Sheoran ayanamsa**: δ Cancri (Asellus Australis) at 103°29′32.9375″, from
  Sheoran's *The Science of Time and Timeline of World History* (2017), Table 1.16
  (0.57″ from Swiss's value). 46 of the 47 classic modes are now available.
- **`--set mobile`** (2.03 MB): planets, Sun, Moon and the minor bodies for 1800–2400 in the
  new quantized pack format (series kind 2, bit-packed integer coefficients; docs/FORMAT.md).
  Smaller than Swiss Ephemeris's files for the same bodies and years (2.12 MB). Accuracy
  against the full JPL packs: planets, Sun and minor bodies ≤ 0.007″, Eros 0.025″, Moon
  0.36″. Batch speed about half of the full packs (2.4 million positions/s).
- `tools/build_ext_pack.py`: `--quant`, `--tol-scale`, `--source-pack` (refit a minor-body
  pack); records may hold up to 64 coefficients.

## 1.1.0 — 2026-10-30

### Changed
- **Delta T FE-DT/2.** IERS Bulletin A predictions for the 13 months after the last observed
  value (`tools/update_delta_t.py`), then extrapolation with the mean rate of the last 10 years
  instead of 12 months. Future positions move: Moon about 0.07″ in 2027, 0.85″ in 2050, 2.8″ in
  2100. Two Swiss-comparison test tolerances at future dates were widened accordingly.

### Added
- `--set modern`: DE442 for 1800–2401, bit-identical to JPL (~69 MB with the minor bodies).
- `--set compact`: lossy 6.5 MB refit for 1800–2400 (`tools/build_ext_pack.py --era compact`),
  used only when no bit-identical pack is installed.
- `frenchephemeris.house_variants`: house variants anchored on a point other than the
  Ascendant — Sun, Moon or a node on the 1st cusp (sunrise, moonrise, nodal charts), Sun or
  Moon on the 7th (sunset, moonset), equal houses with the MC in the middle of the 10th
  (Vehlow-MC), whole-sign houses starting at any sign, and angles only.
- `frenchephemeris.minor_uncertainty`: the 1-sigma error of Chiron, Pholus, Eris and Eros
  positions (arcsec) and an `is_uncertain` flag (3 sigma above the 0.001° display step),
  from JPL's orbit covariance propagated forward and backward (`tools/minor_uncertainty.py`),
  never below JPL Horizons' own 3-sigma at the dates checked. Chiron: about 0.06″ in 2000,
  6″ in 1000, 2.6′ in 720.

## 1.0.0 — 2026-10-30

First public release. FrenchEphemeris has served all of FreeAstroAPI's production traffic
since 0.1.4. From this version on, the public API (`frenchephemeris`, `swe_compat`, the
Rust `fe-core` crate and the FEPK pack format) follows Semantic Versioning: breaking
changes need a new major version.

- Published on PyPI (`pip install frenchephemeris`) with wheels for Linux, macOS and
  Windows.
- The Swiss Ephemeris comparison scripts are kept in a private validation corpus; the
  public test suite runs without them.

No changes to computed positions since 0.1.4.

## 0.1.6 — 2026-10-30

### Licensing
- **Commercial Licence Agreement v1.0** (COMMERCIAL-LICENSE.md) replaces the draft terms:
  B2B licence for the full term of copyright, all updates, OEM use excluded, warranty of
  title with an IP remedy, liability capped at the price paid, French law, Paris courts.
- **Contributor Licence Agreement v1.0** (CONTRIBUTING.md): non-exclusive licence of each
  right with commitment to keep contributions available under an open-source licence.
- SECURITY.md states a support period of at least five years for security updates.

No code changes.

## 0.1.5 — 2026-10-30

### Added
- **`python -m frenchephemeris.packs download`** fetches the data packs from the `packs-v1`
  GitHub release and checks each SHA-256 (`--set standard|dev|extended|asteroids|all`).
  Packs go to `$FRENCHEPHEMERIS_DATA` or a per-user data directory, which
  `open_default()` now searches before a source checkout's `data/packs/`.
- CI (rustfmt, clippy, Rust and Python tests on the development packs) and wheel builds
  for Linux x86_64/aarch64, macOS arm64/x86_64 and Windows x64.
- README quickstart.

### Changed
- Tests, tools and harness scripts no longer contain machine-specific paths: Rust tests
  read `FE_PACK_DIR`, Swiss-oracle checks run only when `SE_EPHE_PATH` is set, and Python
  tests skip when no pack is installed.
- Code formatted with rustfmt and clean under `clippy -D warnings`; minimum Rust 1.88.

## 0.1.4 — 2026-10-30

### Performance
- **Multi-threaded callers.** `calc_ut`, `calc_tt`, `houses_ut` and `houses_ex2` keep the GIL:
  a single position takes a few microseconds, and releasing the GIL for it made concurrent
  threads contend (8 threads ran at a third of the single-thread rate). Batch, search,
  eclipse and other long calls still run without the GIL.
- **`swe_compat`** passes the sidereal mode only for `FLG_SIDEREAL` calls, as an int where
  the binding accepts one (a string made the binding fail an int conversion on every call).
  Call-by-call throughput: ~600,000 tropical / ~400,000 sidereal positions per second, the
  same with 1 or 8 threads.

## 0.1.3 — 2026-10-30

### Fixed
- **Star-anchored ayanamsas with true positions.** True Citra, True Revati, True Pushya,
  True Mula and the galactic-centre modes now place their reference star (or Sgr A*) with
  the body's own aberration and light-deflection settings. With `FLG_TRUEPOS`,
  `FLG_NOABERR` or `FLG_NOGDEFL` the sidereal position was measured against the apparent
  star instead, up to ~19″ off (True Pushya: dasha dates moved by up to two days).

### Added
- `tools/build_ext_pack.py --assemble-partial`: build a pack of just the chunks next to the
  main pack, e.g. `fepk-de441-ext-near-future-v1.bin` (2401–2580, 2 MB).

## 0.1.2 — 2026-10-29

### Fixed
- **Lunar points in equatorial and J2000 coordinates.** Mean and true node, mean and
  osculating apogee and the interpolated apsides ignored `FLG_EQUATORIAL` / `FLG_J2000` and
  returned ecliptic-of-date values (e.g. a declination of 0 for the node). They are now
  rotated to the requested frame like every other body.
- The Python package imports on Python 3.9 again (as declared in `requires-python`).
- **House position on a cusp.** `house_pos` placed a point lying exactly on a cusp (an
  angle or cusp evaluated at its own longitude) just below the cusp because of rounding,
  so `int(house_pos)` gave the previous house (e.g. the Ascendant in house 12). A point
  less than 1 mas before a cusp is now placed on it.
- **Topocentric houses: point on the IC.** `house_pos` with `T` returned 10 (the MC) for a
  point exactly on the IC; it now returns 4.

## 0.1.1 — 2026-10-29

### Fixed
- **Eclipse visibility at a place.** `lun_eclipse_how` and `sol_eclipse_how` now report
  no eclipse when the Moon (lunar) or the Sun (solar) is below the apparent horizon at the
  observer, and zero attributes when there is no eclipse at all. Previously an eclipse
  could be reported as visible from places where the body was below the horizon.
- **Local lunar eclipses at high latitude.** `lun_eclipse_when_loc` now follows the Moon's
  altitude through the eclipse instead of inferring visibility from the next moonrise and
  moonset, which failed when the Moon stayed up or down for long periods (|latitude| ≥ 66°).
- **Local solar eclipses.** `ECL_NONCENTRAL` is set for local partial phases when the
  shadow axis misses the Earth.
- **Planets behind the solar disc.** The gravitational light deflection of a body seen
  behind the Sun is now computed from the solar mass enclosed within the ray's impact
  parameter (solar Model S, Christensen-Dalsgaard et al. 1996): continuous at the limb and
  zero at the centre. Previously it grew without bound near exact superior conjunction,
  shifting positions by up to ~100″ and speeds by up to ~3°/day for a few minutes.

### Changed
- The fixed-star catalogue no longer contains values derived from Gaia data releases
  (their licence carries share-alike terms). Radial velocities and a few cluster positions,
  motions and distances now come from non-Gaia published catalogues; the Hipparcos New
  Reduction is read from CDS catalogue I/311 (values identical).
- IOTA occultation predictions are used for validation only and are no longer distributed.

## 0.1.0 — 2026-10-29

First release.
