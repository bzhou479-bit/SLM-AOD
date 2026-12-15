# SLM-AOD lensing correction: simulation and visualization code (updated 2026-12-15)

Cs tweezer transport: a static SLM hologram cancels the cylindrical lens an AOD makes when its RF is chirped.
Results are documented on the Notion pages "Cylindrical Lensing Correction".

## Setup

    python3 -m venv .venv && source .venv/bin/activate      # optional
    pip install -r requirements.txt

All paths are relative to this folder (each script finds it from its own location). To keep the code somewhere
else and run scripts from a copy, set `SLMAOD_ROOT=/path/to/SLM_AOD_code`.

## Quick start

    python run_example.py            # the 763 us test move of the 912 nm setup, ~20-60 s
    python run_example.py 694        # any move time in us

## Main tasks

Run these from inside the folder named (several scripts load prac.py from the current folder).

| Task | Command | Output |
| --- | --- | --- |
| Practical speed limits (bisection) | `cd audit && python prac.py GH_912_2.0_b20:full` (configs in `CFG`; `:200` for true 200 um moves; several args allowed) | printed + `prac_*.json`; minutes per design |
| Tolerance scans | `cd audit && python tol912.py GH20_full` (see the names at the bottom of tol912.py) | `tol912_*.json`; summarize with `python tolsum2.py` |
| First T2 lens (P*) tolerance | `cd audit && python tolS.py GH_912_2.0` | `tolS_*.json` |
| Efficiency limits vs flyback width | `cd tilt2 && python effT.py`; `cd audit && python etaGH.py` / `etaAA.py` | json tables |
| Hologram deflection, separation, pupil walk, P* | `cd sep912 && python sep912.py`; `cd sep && python pstar.py` | `sep912.json`, printed |
| AOD aperture clipping check | `cd audit && python clipchk3.py` | printed (~10 min) |
| G&H 4100 longitudinal AOD | `cd audit && K=GH4100 python gh4100.py` | printed + json |
| Pixelation | `cd pix && python pix.py && python pixlim.py` | `pix.json`, `pixlim.json` |
| LC angle-of-incidence model | `cd aoi && python lc.py` | printed |
| Monte Carlo survival | `cd mc && python cmp.py` | printed |
| Time-origin and axial-kick checks | `cd checks && python time_origin_check.py`, `python axial_kick_estimate.py` | printed |

## Using the simulator directly

    import sys; sys.path.insert(0, 'tilt2')
    import aodsim; from tiltsim import *          # System, Trajectory, Sim, holo_tilted, pupil_tilt, run_tilt
    aodsim.LAM = 912e-9                            # set the wavelength before building anything
    S = mk("GH", 912e-9, 2e-3)                     # G&H, 2 mm SLM beam (d chosen for a +-6.14 mm sweep)
    sim = Sim(S, N=4096, dx=4e-6, zspan=25, nz=201); sim.refine = True
    tr = Trajectory(S.B_eff(S.D_full()), 763e-6)  # min-jerk move over the full band
    B = np.deg2rad(20); x = np.arange(-9e-3, 9e-3, 2e-6)
    ph, sl = holo_tilted(S, tr, B, x)              # tilt-corrected hologram (rad) and slope (rad/m)
    r = run_tilt(sim, tr, holo_fn(x, ph), B, np.linspace(0, 1, 41))   # columns: tau, z/zR, I/I0, x_peak
    r0 = run_tilt(sim, tr, lambda q: 0*q, B, np.linspace(0, 1, 41))   # plain AOD

`run_tilt` has no objective aperture and no P* re-imaging; `prac.met()` adds both and is what the speed limits use.

## Visualizations

| Folder | Rebuild |
| --- | --- |
| viz (hologram widget) | `python vizdata.py` (data), page = body.html + vd.js |
| video2 (beam sweep animation) | open `AOD_beam_sweep_on_SLM_912nm.html`; `python render.py` films it (needs playwright + ffmpeg) |
| aodphase (AOD chirp phase) | edit `body.js`, then `python build.py` |
| pstar2 (P* vs move time) | `python pdata.py` (~3 min), then rebuild the page from body.html + pd.js |
| seq (strobe timing diagram) | `npm install`, then `node r.mjs` |
| layout912 (setup layout deck) | `python views.py` then `node deck.js` (needs shapely, pptxgenjs) |

## Folders

tilt2 = simulator (aodsim.py), tilted SLM model (tiltsim.py), fringing efficiency (effT.py) ·
audit = speed limits, tolerances, 912 nm checks, G&H 4100 · sep / sep912 = deflection, separation, walk, P* ·
pix = pixelation · aoi = LC angle model · mc = Monte Carlo · checks = 2026-12-14 checks · viz, video2, aodphase,
pstar2 = visualizations · seq = timing diagram · layout912 = setup layout.
Bundles named `*_2026-12-1x.py` in audit are concatenated copies kept in the Claude project; run the single files.

## Known model limits

1D scan-axis model; paraxial objective; flyback width assumed (10 um); no AOD-aperture clip except in clipchk*.py
(a hard 15 mm clip moves the setup limit from 694 to 786 us); axial atom dynamics not yet in the speed criterion
(checks/axial_kick_estimate.py is a coarse first estimate).

## Plan B: hologram correction for the waiting-trap focus (endfix/, 2026-12-15)

The current hologram leaves the moving trap +1.52 / +1.22 zR from the nominal focal plane while it waits at the start / end
of the 763 us move (the 2 mm SLM beam overlaps hologram regions written for the start of the acceleration).
endfix/ adds a zero-net-curvature correction within about +-3 mm of each waiting position on the SLM.
Run everything from inside endfix/.

| Task | Command | Output |
| --- | --- | --- |
| Focus vs time before / during / after the move | `python focus_vs_time.py` | printed |
| Uniform L4 trim (common defocus) | `python l4_trim.py` | printed |
| Fit the correction, first pass | `END=0 python opt.py` and `END=1 python opt.py` (about 5-10 min each; run both in parallel) | `results/p_end*.npy` |
| Second pass (tighter weights, warm start) | `END=1 WARM=1 python opt2.py` | `results/p2_end1.npy` |
| Final start-end nudge scan | `python nudge.py` | printed |
| Build the corrected hologram | `python mkfinal.py` | `results/ph_final.npy` (phase on the SLM grid x = -9..9 mm, 2 um step) |
| Full-move validation, exact focus finder, dtau = 0.01 | `TAG=final python validate.py` | printed + `results/val_final.npz` |

Result (763 us, 912 nm setup): waiting focus +0.02 / +0.02 zR, worst |z| during the move 1.98 zR (base 1.85),
largest focus change from the waiting position 2.00 zR (base 3.36), waiting depth 0.57 / 0.59 (base 0.68 / 0.67),
efficiency and phase slope unchanged, waiting positions shift +0.47 / -0.88 um. Valid for the 763 us move only.
