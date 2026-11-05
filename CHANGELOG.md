# Changelog

## Unreleased

### Added

- **Offline catalogue schema `v3`: all nine Seestar bands, plus LP-G, for every row.**
  `gaiadb.DATA_VERSION` is now `v3`; the schema gains `r/g/b_s30pro_mag`,
  `r/g/b_s50pro_mag`, `g_lp_s50_mag`, `g_lp_s30pro_mag`, `g_lp_s50pro_mag` (each with
  `_err`), `method` and `xp_flag`, and the S50 columns are populated to the catalogue's
  own V < 17.5 limit rather than G < 15. The values are the synthetic magnitudes of the
  paper *The Seestar photometric system*, integrated from Gaia DR3 continuous XP spectra
  through its adopted passbands: one IR-cut edge for all S50 planes (686.3 nm; the
  paper's decision 0003, replacing the 693 nm + B-tail passbands of 0.4.0) and one edge
  per plane for the S30 Pro and S50 Pro (decision 0004, replacing
  `tools/unit_passbands.ecsv`). The LP-G columns are the green plane with the LP
  (duo-band) filter in place of the UV/IR cut, one per model because the LP-to-broadband
  difference is model- and colour-dependent; their passbands are not fitted to sky data.
  `tools/build_gaia_v3.py` folds that paper's catalogue tree into a `gaiadb` dataset
  (`tools/HOSTING.md`). `gaiadb.SEESTAR_BANDS` maps a model name to its three columns,
  `gaiadb.SEESTAR_LP_BANDS` to its LP-G column. **`v2` datasets still
  read**: `gaiadb.cone` now pads columns a part does not carry with nulls, so an older
  part comes back with the new columns masked instead of raising. The default cache
  directory changes with the version, so `Project(catalogue_backend="auto")` falls back
  to TAP until the `v3` parts are fetched (or `SEESTAR_GAIA_DATA` is pointed at a copy).

- **Passbands for the S30 Pro and S50 Pro**, fitted by the same method as the S50's:
  sensor QE digitised from the manufacturer's plot, times a UV/IR-cut model whose red
  edge is fitted from each unit's own 20 Cep frames by zeroing the zero-point colour
  term. `tools/unit_passbands.ecsv`, built by `tools/fit_unit_passbands.py` from
  `tools/digitise_sensor_qe.py`, which now reads all three sensors' plots through one
  code path. Calibrating against a unit's own bands instead of the nearest classical
  one cuts the blue plane's calibrator scatter 3.2x on the S30 Pro (263 to 81 mmag) and
  3.6x on the S50 Pro (317 to 89 mmag). See
  `docs/background-info/s30pro-s50pro-passbands.md`.

  **The single-edge model the S50 used does not fit either new sensor**: their green and
  red planes want IR-cut edges ~24 nm apart where the S50's agreed to 1 nm. The edge is
  now fitted from the red plane, whose peak sits under the filter, and the residual is
  carried by multiplicative corrections to the weak green and blue shoulders. Run on the
  S50 as a control the new parameter comes out at x1.016 -- inert where the old model
  already worked. The S50's published passbands are unchanged and still authoritative,
  because the catalogue's 34.2M `*_s50_mag` values were integrated through them.

  *Superseded for the `v3` catalogue* by the passbands of the paper *The Seestar
  photometric system* (see the `v3` entry above). The shoulder model was an exactly
  determined fit, so it could not fail, and its large shoulders were an artefact of that.
  `unit_passbands.ecsv` stays for reproducibility.

### Fixed

- **`gaiadb.propagate_epoch` relabelled `ra` and `dec` as proper motions.** Filling a
  masked `pmra` returns a `Column` that keeps its `mas / yr`, and the arithmetic carried
  that unit onto the result. Every number was right, so the only symptom was that any
  `SkyCoord` built from a propagated catalogue raised -- which is the whole cross-match
  path, and therefore all of `Project(epoch=...)`. Assigning a bare array over the
  column instead drops the unit entirely, so the fix writes values *into* the existing
  columns.

### Documentation

- The README, `docs/index.md` and `docs/install.md` now describe the offline Gaia
  catalogue and the synthetic S50 bands, which shipped in 0.4.0 with no mention in any
  introduction. The README also installs from PyPI rather than telling every reader to
  clone the repository and run `uv sync`, lists the extras, and no longer says ASTAP has
  to be installed by hand. **The PyPI project page keeps the old README until the next
  release** — a published sdist cannot be replaced.
- `docs/architecture.md` covers all three runtime downloads rather than only the example
  data, and points at `tools/HOSTING.md` for the deployment side.
- Corrected: the wheel is ~140 kB, not "under 100 kB"; the all-sky catalogue is 6.35 GB,
  not "~10 GB"; and `tools/HOSTING.md` credited the wrong build tool for it.

## 0.4.0 — 2026-09-12

The offline Gaia catalogue becomes real. The whole sky is built and hosted — 148.7M rows
in 12288 parts — and it carries synthetic magnitudes in the Seestar's *own* R/G/B bands,
so a Bayer plane can be calibrated against its own passband instead of against the nearest
classical one. This is also the first release in which the two runtime downloads work at
all: both pointed at a URL that does not exist, and nothing was hosted behind it.

### Added

- **Synthetic Seestar-system magnitudes in the offline Gaia catalogue.** Six new
  `gaiadb.COLUMNS` — `r_s50_mag`, `g_s50_mag`, `b_s50_mag` and their `_err` — carrying AB
  magnitudes in the S50's *own* R/G/B bands, integrated from Gaia DR3 XP spectra through
  the unit's fitted passbands. Calibrating a Bayer plane against its own band removes the
  zero point's colour term instead of fitting it: measured on 57 fifteen-minute 20 Cep
  stacks, G +0.054 → −0.002, R −0.132 → −0.002 and B +0.548 → ≈0 mag/mag, with the B-plane
  calibrator rms falling from 347 to 104 mmag. Named per unit model — the S30, S30 Pro and
  S50 Pro use different sensors and will need their own curves.

  **Populated only below G = 15.0** — 34,238,688 of the catalogue's 148,667,792 rows, 23.0%:
  ESA publishes *sampled* XP spectra for the bright subset of the XP population and no
  further. Elsewhere the columns are masked and `v_jkc_mag` remains the reference, which is
  what every consumer still reads today.
- **`Project.fetch_catalogue()`** — downloads the offline catalogue for this field at the
  radius that actually matters. That is `catalogue_radius_deg` (2.221° at the default
  `catalogue_half_deg`), which reaches the corners of the cached box a whole night's
  dithering covers, *not* the field of view. Asking for a frame's worth pulls 11 HEALPix
  parts where the project needs 14, and the only symptom is `catalogue_backend_used()`
  quietly answering `"tap"`.
- `gaiadb.read_part` — one part file as a Table, tolerating a part written before a column
  existed. What lets a build tool add columns to a dataset a part at a time.
- `gaiadb.write_part` and `gaiadb.finalise_manifest`, so a dataset can be built one
  HEALPix part at a time and indexed once at the end. 12288 parts is many hours of work
  and a build has to survive being killed. A part may carry only some of the schema — the
  columns come from two Gaia tables and the expensive one is 790 GB in bulk form — so
  absent columns are written entirely null, read back masked, and listed in the manifest's
  new `columns_present`.
- `tools/build_gaia_s50.py`, which adds the six columns to an existing dataset part by
  part from ESA's bulk XP CDN, plus the passband curves it integrates through
  (`tools/bayer_passbands.ecsv`). See `tools/HOSTING.md`.
- **`docs/background-info/s50-photometric-system.md`** — where the S50's bands sit against
  Johnson-Kron-Cousins and SDSS, the conversions between them (also as
  `s50-transformations.ecsv`), whether those conversions need a term beyond a linear
  colour term, and what the S50 references do to a real stack's zero point. Built by
  `tools/build_s50_system_figures.py` from 235,740 stars, every magnitude synthesised from
  the same XP spectra so no cross-system zero point enters the comparison. Two results
  worth knowing before using the bands: **R_S50 is Sloan r**, not Cousins R, to 4 nm of
  effective wavelength and 4 mmag of scatter; and nothing in the S50 reaches I or i, which
  sit entirely beyond its 693 nm IR cut. The page also records a trap for anyone measuring
  a *stack*: saturation clipped in the individual subs survives averaging as a real flux
  deficit while the stacked peak stays well under the clip level, so no pixel-value test
  detects it and it has to be excluded by magnitude.

### Changed

- **`gaiadb.DATA_VERSION` is `v2`**, for the schema change above, and the dataset it names
  is now on the server: the full sky, 12288 parts, 148,667,792 rows, 6.35 GB, verified by
  checksum over HTTPS. No `v1` was ever hosted, so nothing is superseded and no client can
  be stranded on the old URL — `catalogue_backend="auto"` simply stops falling back to TAP
  for fields it can now answer from disk.

### Fixed

- **Neither runtime download worked.** `gaiadb.BASE_URL` and `astap.BASE_URL` both pointed
  at `crowdsky.univie.ac.at/seestar/…`, which does not exist; the assets live under
  `/seestar_assets/`. Nothing was hosted behind the old path either, so `astap.download()`
  and `gaiadb.download()` could only ever fail. Both corrected, and both verified against
  the live URLs from a clean cache.
- **`gaiadb.download` reused a cached manifest and never refreshed it.** The manifest is
  the index of what the server carries, and that index grows: anyone who fetched it while
  only one region was published would be told their field is not carried long after it
  was. It is now re-fetched on every call, which costs a few kB.
- **`gaiadb.write_part` refuses a part containing a duplicate `source_id`.** A build tool
  laundered integer columns through float64, and a Gaia `source_id` needs 61 bits where
  float64 keeps 53 — so identifiers were rounded together and distinct stars merged into
  one row's identity. In a 1.5° cone of the region deployed at the time: 83 duplicated
  identifiers, two physically distinct stars 40″ and 0.5 mag apart sharing one id, and 45%
  of identifiers altered. Nothing downstream noticed, because the photometry stayed
  plausible — it was just attributed to the wrong star. The check is complete rather than
  a sample: an identifier occurs once in Gaia and the partition is derived from it, so a
  repeat can only ever appear within a single part.

## 0.3.0 — 2026-08-10

Aperture sizing is no longer fooled by extended emission, and every photometry entry point
takes a `mask=`. Found while reducing a transit of HD 189733 b, whose field contains M27.

### Fixed

- **Extended emission no longer sizes the aperture.** On a field containing a nebula the
  curve-of-growth cuts — bright, round, isolated — selected the *nebula* rather than stars,
  and the aperture for the whole frame was measured from its growth curve. On a real M27
  600 s stack, of 5469 green detections and 578 bright round sources exactly **one** cleared
  the 40 px isolation cut: M27 itself (`a = 42 px`, `b/a = 0.82`). The resulting green
  aperture was **19.0 px** where the stars wanted 5.3 px, and nothing reported a problem.
  Two compounding causes, both closed:
  - isolation selects *for* extended objects in a crowded field, because only something
    large has no close neighbour, and roundness does not exclude a planetary nebula. New
    `photometry.COG_MAX_SIZE_RATIO` (3.0) rejects candidates whose semi-major axis exceeds
    3× the median of the frame's bright round sources — a star sits at 1, M27 at 21;
  - a COG built from one object returns a *finite* radius, so the documented "falls back to
    `1.2 × FWHM`" never triggered. New `photometry.MIN_COG_STARS` (5) is an explicit floor.

  Only the aperture was affected: masking M27 moved the measured green FWHM by 0.01 px
  (4.41 → 4.40) while moving the 90% aperture from 19.03 to 5.29 px, because `measure_fwhm`
  medians per-source scalars while the COG medians whole curves.
- An empty curve-of-growth sample now returns an explicit all-nan table with
  `meta["n_stars"] = 0` instead of producing the same nans via a numpy "mean of empty slice"
  RuntimeWarning.

### Added

- **`mask=` on the photometry entry points** — `extract_sources`, `forced_photometry`,
  `curve_of_growth`, `measure_fwhm`, `aperture_correction` and `kron.extract_kron` — a
  boolean array, `True` where pixels should be ignored, following SEP's convention. Excludes
  a region from the background estimate, from detection, and from the aperture-sizing
  sample. Two deliberate limits: it is *not* passed to `sep.extract`, because that fragments
  a bright extended source into a ring of detections around the mask boundary whose
  centroids sit outside it (rejecting on the centroid of the un-masked segmentation removes
  the object in one piece); and it never alters a reported flux, so a star whose aperture
  overlaps the mask is still summed over all its pixels.
- **`photometry.sky_mask(shape, wcs, ra, dec, radius_arcsec)`** builds that array from
  circles specified on the sky, which is where the knowledge lives — the pixels move frame
  to frame under dithering and Alt-Az rotation.
- **`Project.mask`** — a `mask(frame, wcs) -> bool array` callable, mirroring the existing
  `provenance` hook, so the batch path can mask per frame; and **`Project.isolation`** to
  relax the curve-of-growth nearest-neighbour requirement. The 40 px default is unreachable
  in a rich field (median nearest-neighbour ~10 px on the M27 fields), which silently forces
  the FWHM fallback and makes `enclosed_lightcurve` inert — check `cog.meta["n_stars"]`.

- **A catalogue-anchored plate solver** (`solver="local"`). No external binary, no network
  and no index files: it pairs SEP detections against the reference catalogue the pipeline
  already needs. Not a blind solver, because it does not need to be — the header pointing
  says roughly where the telescope looked, so the job is to pin the field down rather than
  find it. It seeds from the header WCS where there is one and otherwise votes on
  detection-minus-catalogue offsets over a rotation grid, then fits least-squares over every
  matched pair. Validated against ASTAP on the MW Cam datasets: the two agree to a median
  0.47 arcsec on S50 raw subs, 1.12 arcsec on S30pro subs, and 0.30/2.05 arcsec on locally
  built 600 s stacks — all well under a pixel. `solver="astap"` remains the default: it is
  several times faster (0.2–0.4 s against 1–7 s) and needs no catalogue.
- **An offline Gaia catalogue** (`gaiadb`, needs the `catalog` extra): an opt-in download
  that removes the TAP query, the least reliable step in the pipeline. HEALPix level-5
  partitioned Parquet, so a region can be fetched on its own — three fields cost tens of MB
  rather than the whole multi-GB set. `Project(catalogue_backend="auto")` uses it when it
  covers the field and falls back to TAP when it does not, writing the same ECSV either way,
  so nothing downstream changes.
- **Proper motions and epoch propagation.** `Project(epoch=2026.4)` moves catalogue
  positions from Gaia's J2016.0 to the observing season. A decade of proper motion moves a
  100 mas/yr star by 1 arcsec — half the default match tolerance. The TAP path never fetched
  proper motions and so could not do this at all.
- The offline catalogue also carries columns nothing reads yet but that are cheap and hard
  to add later: `c_star` and `ipd_frac_multi_peak` (blend indicators), `ruwe` and
  `non_single_star` (unresolved binaries), `teff_gspphot`, and `v_jkc_flag`.
- `tools/build_gaia_catalogue.py` builds a conforming dataset for one region from TAP,
  which is enough to use the offline path on a field before any full-sky build exists.
- **ASTAP no longer needs configuring** (`astap`). It is located automatically —
  `$ASTAP_EXE`, then `astap_cli`/`astap` on `PATH`, then a fetched copy, then the stock
  Windows location — so `apt install astap-cli` or any manual install is picked up with no
  `astap_exe=`. `astap.download()` fetches one where there is none: a 1.4 MB binary and a
  100 MB `d05` star database, mirrored under MPL-2.0, unpacked into the cache, made
  executable, de-quarantined on macOS and run once to prove it works.
  `tools/build_astap_mirror.py` assembles the mirror.

### Changed

- `Project.astap_exe` now defaults to `None`, meaning "find it". Passing a path still
  overrides everything. `astrometry.ASTAP_EXE` remains the stock Windows location but is
  now only the last resort rather than the default.

### Fixed

- `docs/astrometry-and-gaia.md` claimed every Seestar frame arrives with a header WCS.
  Native stacks carry the pointing and the optics keywords but no `CRVAL` at all; only
  CrowdSky frames have a header solution.

## 0.2.0 — 2026-08-05

First release intended for publication.

### Added

- **Raw sub-exposure support.** `load_frame` now recognises the single-plane Bayer layout
  (`BAYERPAT`) and demosaics it on load, so a raw 20 s sub is interchangeable with an
  on-board stack everywhere downstream. The native mosaic is kept on `frame.bayer`.
  New `debayer` module.
- **Local stacking** (`stacking`, needs the `stack` extra): astroalign registration as a
  similarity transform — rotation included, which alt-az frames require — plus a
  footprint-weighted mean. `StackReport` records residual, field rotation, coverage and any
  rejected sub. A local stack writes native-dialect exposure keywords, so `frame_metadata`
  reads it exactly as it reads an on-board stack.
- **Bundled example data** (`examples`): 1000×1000 cutouts of real MW Cam observations —
  three on-board stacks, a CrowdSky multi-extension frame, five raw subs, solved `.wcs`
  sidecars and a trimmed Gaia DR3 table. Every documented example and every real-data test
  runs offline.
- **Documentation** for Read the Docs: install, quickstart, six use-case pages driven by the
  bundled data, an API reference, and the design-decision records.
- 40 real-data tests alongside the existing synthetic suite (162 total).

### Fixed

- `wcs_cache_path` now strips a compression suffix, so `frame.fits.gz` caches its WCS to
  `frame.wcs` rather than the unreachable `frame.fits.wcs`. Gzipped frames would otherwise
  have been re-solved on every run.
- An empty light curve keeps its full column schema, so a downstream call reports "no epochs"
  instead of raising a bare `KeyError: 'dmag'`.
- `pipeline` uses a thread pool when `workers == 1`; a single worker gained nothing from a
  separate process and paid the full spawn cost. A dead process pool now raises a message
  naming the usual Windows cause (a driver without an `if __name__ == "__main__"` guard)
  instead of an opaque `BrokenProcessPool`.
- `forced_photometry` no longer emits a divide warning for a fully off-frame aperture; the
  SNR is `nan`, which is the right answer.
- CrowdSky's `FWHM` header values are in **arcsec** while this package reports **pixels**.
  `quality.onboard_quality` renames them `onboard_fwhm_*_arcsec` so the two are not compared
  by accident — they looked 2.4× apart until the plate scale was applied, after which they
  agree to 2%.

## 0.1.0

Initial extraction of the photometry engine from the MW Cam analysis repo, where it had
existed as three diverging copies. See `docs/migration-from-mwcam.md`.

Verified against the frozen results it replaced: zero point bit-identical on 20 of 22 frames
(all 15 photometric-grade frames exactly 0.000 mmag apart), and forced photometry
bit-identical across a 52-frame CrowdSky set.
