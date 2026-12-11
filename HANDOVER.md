# Handover: state, history, open items (2026-12-11)

Read `README.md` first for installation and usage. This file records what
exists where, what has been run, the problems already solved, and what is
still open. Facts marked **(to confirm)** were not visible from the code
side and should be checked with the owner (Jonas Zbinden) or on the machines.

## Scientific context

ME inversions of SST/CRISP Fe I 6302 time series of forming sunspots,
first AR 13010 (2022-05-16; partial penumbra forming 08:30–13:00 UT in the
southern sector, filaments linked to MMFs; Zbinden et al. 2026, A&A 705,
A35), then 2–3 comparison datasets. Purpose: maps of B, inclination,
azimuth, v_los and intensity per scan, as the basis for tracking MMFs and
granules at SST resolution. **What exactly to track or measure has not
been decided yet** — the owner wants to see the overviews/movies first.

It complements the HMI study in
[moat-flow-onset](https://github.com/jonaszubindu/moat-flow-onset)
(results in its `VETTING.md`): at HMI resolution the moat outflow starts
~6 h and tracked MMFs ~9 h after the penumbra onset (sections J–R), and
for AR 13010 the HMI penumbra onset and first MMFs fall inside the SST
formation interval (sections M, R). Planned "test 3" there: correlation
tracking on the SST continuum, degraded to HMI resolution, to see whether
an outflow or edge inflow is visible at SST but lost at HMI.

## Where things are

| what | where |
|---|---|
| cluster | owner's SSH alias `fhnw_server` (login details in the owner's `~/.ssh/config`, not here), Slurm partition `aiub`, scratch `/unibe/scratch/zbindenj`; the login node has only ~15 GB RAM, run anything heavy as a job |
| this repo | GitHub `jonaszubindu/sst-milne` (**public**: no hosts, logins or other people's paths in here); Mac `~/Desktop/sst-milne`; sml server `/sml/zbindenj/sst-milne`; cluster `/unibe/scratch/zbindenj/sst-milne` |
| pyMilne (upstream, unmodified) | Mac `~/Documents/GitHub/pyMilne` (built: `pyMilne.cpython-311-darwin.so`, conda env `Milne`); server `/sml/zbindenj/pyMilne` (venv `~/venvs/milne`, Python 3.8); cluster `/unibe/scratch/zbindenj/pyMilne` (conda env `milne`) -- all built |
| AR 13010 cube | sml `/sml/zbindenj/idl/SST_data/4th_batch/2022-05-16/CRISP/nb_6302_2022-05-16T08:28:21_08:28:21=0-19_stokes_corrected_export2023-02-24T09:32:31_im.fits` — 20 scans, 13 tunings 6302.198–6302.758 Å, 1315×1313 px at 0.0592″/px, NaN padding |
| 2025-06-17 cube | cluster, `20250617/crisp/nb_6302_2025-06-17T16:00:07_16:00:07=0-50_stokes_corrected_im.fits` relative to the job's submit dir — 51 scans, 12 tunings 6302.202–6302.682 Å, 2943×2945 px at 0.0441″/px |
| other comparison cubes | **(to confirm)** list them in `cubes.txt` on the cluster |
| results | sml: `/sml/zbindenj/me_AR13010` (default two-pass run, possibly stopped/partial), `/sml/zbindenj/me_all` (single-pass batch, if started); cluster: `/unibe/scratch/zbindenj/me_out/<cube tag>/` (job 110587) and `/unibe/scratch/zbindenj/me_out_17/<cube tag>/` (job 110736) -- completeness: `tools/me_status.py` |
| prepared AR 13010 maps (test data only) | owner's Google Drive, `Prepared_map_SIR_AR13010_nb_6302_2022-05-16T08:28:21_frame_{0,11,19}.fits` — (4, 12, 550, 600); 13-point grid 6302.4931 + (−0.28…+0.20) Å in 40 mÅ steps, slot 1 a −1 placeholder |
| ME results used now | cluster `/unibe/scratch/zbindenj/me_out_17w/<cube tag>/` (2025-06-17, cmapcorr, `--drop-red 2`, `--weak-snr 5`) and `me_out_25w/` (2025-06-25); the older `me_out_17c`, `me_out_25d` are kept for comparison |
| HMI disambiguation | cluster `/unibe/scratch/zbindenj/dis_hmi/` (job files, `hmi_prep/`, `tasks.txt`, `out/<cube tag>/dis_scanNNNN.fits` + `mov_scanNNNN.npz`, 6.5 GB; `align_all.csv` one line per scan); Mac `~/Desktop/sst_hmi_disamb/` (HMI downloads `hmi/`, `hmi_prep/`, 22 key frames, key-frame results `out/`, blink checks `blink/`, movies `movies/` and `full/`, local scripts `align_disamb.py`, `movies.py`, `full_movies.py`) |
| penumbra sector analysis | cluster `/unibe/scratch/zbindenj/pen_sectors2/`; Mac `~/Desktop/pen_sectors2/` (sector npz, crops, sequence figures), `~/Desktop/quicklooks_new/` (quicklook movies, one joined movie per observation) |

## Run history

1. Mac: pyMilne built (see below), verified on pyMilne's `example_CRISP`
   and for 1- vs 8-thread identity; pipeline tested on SSTRED-layout test
   cubes from the prepared maps (`tools/make_test_cube.py`), including
   added NaN/zero padding and an empty tuning.
2. sml server, AR 13010: first run crashed after scan 0 (NaN in the
   quiet-Sun median from the NaN padding) → fixed (commit 9b1cf9e). A
   default run into `me_AR13010` and a `--single-pass` folder batch into
   `me_all` were started; the owner later stopped the server run to move
   to the cluster.
3. Cluster (Slurm array, job 110736, partition `aiub`, 384 threads/node):
   most cubes ran fine; the 2025-06-17 cube skipped every scan ("only 0
   valid pixels") because one tuning had no data → fixed (977c12c): such
   tunings are now left out per scan. The skipped tasks need to be
   resubmitted (`sbatch --array=<tasks> ...`, same `cubes.txt` and output
   folder) -- done (confirmed 2026-10-14). The pyMilne builds on the
   server and the cluster are in the listed places (confirmed).
4. Earlier cluster job 110587 (output `/unibe/scratch/zbindenj/me_out`,
   2026-10-13, before the empty-tuning fix) also skipped cubes with "only
   0 valid pixels", e.g. `20250625/crisp/nb_6302_2025-06-25T10:54:22...`
   (3 scans, 12 tunings, 2805x2821 px): rerun those tasks with that job's
   cube list and `me_out` (`tools/me_status.py` lists them).

5. 2026-10-15: four 2025-06-17 cubes have **no polarimetry** in the
   reduced data -- Q/U/V NaN everywhere, only Stokes I (and that in ~36 %
   of the field, the rest padding): `6302_2025-06-17T10-26-05` (27 scans),
   `...T12-38-46` (10), `...T14-53-01` (9), `...T16-00-07` (51). Not an
   inversion problem: they need a re-reduction / re-export with Stokes
   (SSTRED polcal) before ME can be run. `...T08-03-03` (8/9 scans) and
   `...T09-20-37` (19/31) are probably partly affected the same way.
   Skips are now recorded in `skipped_scans.json` per cube (see
   `tools/me_status.py`).

6. 2026-10-15, 2025-06-25 (`cubes_25.txt` -> `me_out_25` on the cluster,
   job 110918): all 6 cubes done. The split 06:55 observation is now two
   folders, `6302_2025-06-25T06-55-30` (135 scans) and `..._s135-267`
   (133); the CUBE headers showed that the old shared folder held only
   part 1's scans (part 2 had skipped everything as "exists"), so nothing
   was lost. `...T10-54-22` (3 scans) is Stokes-I-only like the 06-17
   cubes above and needs a re-reduction too. Build such lists with
   `find -L <day> -name '*6302*_im.fits'`: the folders also hold other
   `*6302*.fits` files that are not image cubes.

7. 2026-12-07: the 2025-06-17 cubes were re-reduced with Stokes (both
   `_stokes_corrected_im` and `_stokes_corrected_cmapcorr_im` exports in
   the group's reduced-data folder on the cluster, `.../20250617/crisp/`); the owner chose the
   `cmapcorr` versions (the plain 8542 07:35 export has its padding filled
   with a constant instead of NaN). Never list both versions: same cube tag.
   From now on the two reddest 6302 tunings (telluric O2 at 6302.76 A) are
   left out (`--drop-red 2`, default), so 06-17 goes to `me_out_17c` and
   06-25 needs a rerun for consistency (the `me_out_25` run used all 12
   tunings). Still broken in 06-25: `10:54:22` (Stokes I only, both lines),
   8542 `09:59:27` (file truncated to its header).

8. 2026-12-10: the reruns (`me_out_17c`, `me_out_25d`) showed a drift of
   the weak-field solution over long series, because every scan starts
   from the smoothed previous result: weak pixels (|B_los| < 50 G) with
   inclination > 150° grew from 1 % (scan 0) to 51 % (scan 134) in 06-25
   06:55 part 1, median B_trans 128 → 0 G; 18 % in 06-17 07:35, 8 % in
   16:00; B_los unaffected. Fixed with `--weak-snr` (see below); test job
   383112 (scans 0-67 of 06-25 part 1, `me_test_weak`) stays at 1 % and
   ~97 G with chi2 unchanged. Both days are rerun into new folders.

9. 2026-12-10: reruns with `--weak-snr 5` into `me_out_17w` / `me_out_25w`
   (12 cubes, all complete): weak-field pixels with inclination > 150° fell
   from 44-51 % to 1 % (06-25 part 1), 18 → 1 % (06-17 07:35), 8 → 1 %
   (16:00); chi2 unchanged. Unexplained: 06-17 14:53 scan 8 has strong-field
   B_trans median 0 in old and new runs.

10. 2026-12-10, penumbra formation (`tools/penumbra_sectors.py`, 12 sectors
   of 30° around the spot, sector 0 towards disc centre, counter-clockwise):
   06-25 (positive spot, mu 0.96): the disc-centre sectors 0/1 grow from
   1.0/2.8" to ~8", horizontal field > 850 G beforehand, Evershed blueshift
   to -1 km/s, 24-28 % opposite-polarity area with upflows (flux
   emergence). 06-17 (negative spot, mu 0.91): the limb-side sectors 6/7
   grow from 2.2/3.2" to ~6", no upflows; sector 10 stays bare. Chromospheric
   (8542 WFA) horizontal field > 500 G before formation in all forming
   sectors; it discriminates on 06-25 (bare sector at the 300 G floor) but
   not on 06-17.

11. 2026-12-11, azimuth disambiguation against HMI (`tools/get_hmi.py`,
   `tools/prep_hmi.py`, `tools/disambiguate_hmi.py`, job
   `slurm/disambiguate_hmi.sbatch`; HARP 13354 = NOAA 14114 on 06-17,
   HARP 13417 = NOAA 14120 on 06-25). Question: is the positive (opposite)
   B_los on the limb side of the 06-17 spot, where the new penumbra forms,
   projection or real?
   - Alignment, all 493 scans: SST B_los (1") vs HMI magnetogram median
     r = 0.95-0.99 per series, SST/HMI slope 1.0-1.35. The header pointing
     is off by up to ~16" and jumps by up to 10" between some consecutive
     scans (11:41-11:54, 15:13-15:24 on 06-17) -- the alignment follows,
     r stays 0.91-0.99. Weak: 06-17 16:12 (r 0.77) and 17:46-17:57
     (r 0.42-0.45, smeared, aligned on |B_los|); also 08:01 has positive
     B_los capped at ~270 G. Leave these out of numbers.
   - HMI decides 60-87 % of the strong-field (B_trans > 200 G) pixels;
     the potential-field choice agrees with HMI 87-97 % of the time.
   - 06-17, limb side, ring 5-16" from the spot centre: before 08:00 4-6 %
     of the ring has opposite B_los; ~3 % is opposite for only one of the
     two azimuths and HMI resolves 97-100 % of that as spot polarity
     (projection). 0.5-1 % stays opposite with |B_z| > 150 G. The pixels
     opposite for both azimuths are weak and nearly horizontal (|B_z|
     85-190 G, B_h 230-450 G, 15-35° above horizontal) and mostly
     redshifted (up to +0.8 km/s): returning ends of horizontal fields,
     not emerging flux. After 08:00 all three stay at a few % or less.
   - 06-25, disc-centre side: the opposite flux is opposite for both
     azimuths (robust), |B_z| 450-670 G, 45-50° above horizontal, upflows
     -0.2 to -0.6 km/s: emerging flux, as from the sector analysis.
   - Caveat: the sign of the weak B_z on the 06-17 limb side is safe from
     the azimuth ambiguity but relies on the ME inclination in weak,
     nearly horizontal field.

## Problems already solved (do not re-debug)

- **pyMilne on Apple silicon** (`pymilne_build/setup_macos_arm64.py`):
  upstream `setup.py` uses x86-only flags; Homebrew GCC 14.2 cannot compile
  on macOS 27 (its include-fixed headers clash with the SDK); with Apple
  clang: C++17 (Eigen 3.3.7 needs `std::result_of`), `std::abs<T>` → `std::abs`
  and `schedule(dynamic)` → `schedule(static)` in a build copy (the conda
  env's llvm-openmp 16 lacks `__kmpc_dispatch_deinit`), `-DEIGEN_DONT_PARALLELIZE`
  plus `-include omp.h`, `-include iostream`. Results identical across thread counts.
- **`crisp.py`** (CRISP transmission profile) ships only in pyMilne's
  `example_CRISP/`; `me_invert.py` searches there too.
- **SSTRED padding**: NaN/zero pixels around the rotated field → excluded
  from statistics, given a quiet-Sun profile during the fit, NaN in output.
- **Empty tunings**: left out per scan; the far-wing reference moves to the
  farthest tuning with data (header `WINGWAV`, `NTUNE`).
- **Split observations** (SSTRED splits a too-large series into cubes with
  the same start time, e.g. `...T06:55:31=0-39` and `=40-79`): cube_tag
  used to ignore the scan range, so both parts shared one folder and
  overwrote / skipped each other's `me_scanNNNN.fits` (2025-06-25 06:55 in
  `me_out_25`). Now parts not starting at scan 0 get `_s<a>-<b>`, a scan
  file whose `CUBE` header names another cube is redone, and me_status
  warns about shared folders. Merging the parts into one time series is
  not done (scan numbers restart at 0 in each part; the true numbers are
  in the cube's `VAR-EXT-SCANNUM`).
- **Scans without Q/U/V** (Stokes-I-only reductions): skipped with the
  reason "no Q/U/V (Stokes I only)", recorded in `skipped_scans.json`;
  `me_status.py` counts them as done-but-skipped, not as missing.
- **Weak-field drift over long series**: pixels whose largest |Q|,|U|,|V|
  is below `--weak-snr` σ (default 5, ~70 % of the field) start B,
  inclination and azimuth from the generic model `M0` every scan instead
  of the previous scan; the other parameters still carry over.
- **FITS headers reject NaN** → `fin()` writes 'NaN' strings.
- **Background runs**: `nohup sh -c "python ..."` picked a Python without
  the packages; use the full interpreter path or `python -u` directly;
  Python buffers redirected output (`python -u`, start-up lines flushed).
- **pyMilne's progress counter** (carriage returns) floods logs; the Slurm
  script filters it, otherwise `tr '\r' '\n' < log | grep '^scan'`.
- **ffmpeg**: `/usr/local/bin/ffmpeg` on the Mac is an x86 build that does
  not run; `me_quicklook.py` picks the first ffmpeg that actually runs.

- **Pulling quicklooks**: run `tools/pull_quicklooks.sh` on the Mac (rsync
  of `quicklook/` folders only). Do not use `scp -r` on the output folders:
  it copies the ~0.4-0.5 GB `me_scan*.fits` files, and with several remote
  arguments scp copies them INTO the last folder on the cluster.

- **HMI without a JSOC export**: `drms` exports need a registered e-mail;
  `tools/get_hmi.py` queries the record with all keywords, downloads the
  segment files directly and writes the keywords into their headers.
- **No sunpy on the cluster**: `tools/prep_hmi.py` (Mac) puts each HMI
  record on a north-up helioprojective grid with the CEA B_r/B_t/B_p
  sampled on it; sunpy's `Map.reproject_to` from CEA returns all NaN here,
  so the sampling is explicit (HP → Carrington → CEA pixel, bilinear).
- **Alignment locking on the wrong spot**: the SHARP patch can hold other
  spots; the search is restricted to ±60" around the header pointing.
  Poor-seeing scans align |B_los| on |HMI magnetogram| instead.
- **Rotated alignments**: the mapping SST pixel → rotated template pixel
  is measured by rotating coordinate images through `rotate_image` itself
  (no sign convention to get wrong); a hand-derived inverse was off by up
  to a few pixels.
- **astropy WCS units**: `pixel_to_world_values` on an arcsec HPLN/HPLT
  header returns degrees.

## Open items / decisions for the owner

1. **Keep the better of the two passes per pixel** on the first scan
   (pass 2 currently replaces pass 1 unconditionally; ~3 lines, like
   `repair_outliers`). Offered, not decided.
2. **Seeing quality per scan** (r0 from `VAR-EXT-ATMOS_R0`, quiet-Sun
   granulation contrast, median chi2 vs time) to flag bad scans before
   tracking. Offered, not decided.
3. **What to track in the ME maps** (MMFs in B_los, granules in I_wing):
   to be decided after looking at the overviews/movies.
4. Coherent longitudinal-solution patches where Q/U are weak: pyMilne's
   spatially regularised inversion if they matter.
5. v_los zero point (currently relative to the quiet-Sun median per scan);
   azimuth/axes in the image frame — SST images are not necessarily
   rotated to solar north.
6. No automated tests: check changes with `tools/make_test_cube.py` (+
   padding / empty tuning variants as in the history above) and a short
   `--scans 0-1 --crop ...` run.
7. Disambiguation follow-ups, offered, not decided: track the 06-17
   limb-side opposite patches in time (lifetime, motion relative to the
   new penumbra); feed the HMI-disambiguated azimuth into the sector
   analysis (local-frame inclination currently uses the radial choice);
   commit the local movie scripts if they are to be kept.
