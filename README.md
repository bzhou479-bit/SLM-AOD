# SLM-AOD lensing correction: simulation and visualization code (updated 2026-12-16)

Cs tweezer transport: a static SLM hologram cancels the cylindrical lens an AOD makes when its RF is chirped.
Results are documented on the Notion pages "Cylindrical Lensing Correction".

> **Speed criterion (2026-12-16): the 3D trap criterion, in `simulations/lim3d/`.** The 3D trap must stay single at every instant (Caltech's
> no-split test on the real trap) and keep a peak of at least 0.2 of ideal. On top of that, the SLM endpoint efficiency must be at
> least 0.2 and the hologram slope must stay within the pixel Nyquist limit. Both SLMs (PLUTO-2.1 and GAEA-2.1) are evaluated, and
> the plain AOD is judged by the same test. Results and tolerances: `simulations/lim3d/README.md`.
> The 2 zR line-focus rule in `core/audit/prac.py`, `tol*.py`, `tolS.py`, the 4100 comparison and `simulations/endfix/` is **retired**. The
> "focus shift" z there is the brightest point of the 1D scan-axis intensity. For the corrected beam that is a flat plateau near
> the move ends and does not tell whether the trap splits. Those scripts remain as the simulator core (`prac.met`, `build`, `CFG`)
> that `simulations/lim3d/` builds on. Heating (atom dynamics, `simulations/atomdyn/`) is a separate check and is not part of the criterion.

## Repository layout

| Folder | What is in it |
| --- | --- |
| `core/tilt2/` | Simulator core: AOD phase, propagation to the tilted SLM, hologram, focusing (`aodsim.py`, `tiltsim.py`, `effT.py`) |
| `core/audit/` | Design table `CFG` and `build` (`prac.py`) used by everything; older line-focus scripts (retired 2 zR rule) |
| `simulations/lim3d/` | Speed limits on the 3D trap criterion, tolerances, RF shaped for the atom, L3/L4 stage, static Y line, real T2 lenses |
| `simulations/atomdyn/` | Trap-splitting calibration and classical Cs atom dynamics (heating, loss) |
| `simulations/sep/`, `sep3d/`, `sep912/` | Hologram deflection, beam separation, minimum SLM tilt, P\* and pupil walk |
| `simulations/pix/`, `aoi/` | SLM pixelation; LC response vs angle of incidence |
| `simulations/mc/` | Monte Carlo of the Caltech plain-AOD experiment (cross-check) |
| `simulations/endfix/` | Plan-B endpoint focus correction (retired) |
| `checks/review/` | Design review: real-lens ray trace, paraxial and aperture-shape checks |
| `checks/vendor/` | Fit of the Holoeye binary-grating data (flyback width) |
| `checks/misc/` | Time-origin and axial-kick checks |
| `figures/docfix/` | Figures and Notion page tables (`tables/`) |
| `figures/anim3d/`, `aodphase/`, `pstar2/`, `viz/`, `video2/` | Interactive HTML animations and videos |
| `figures/layout912/`, `seq/` | Setup layout and schematic (PowerPoint), timing diagram |
| `tools/align/` | Alignment helpers for the bench (Notion: Alignment guide) |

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
| Practical speed limits, 3D criterion (current) | `python simulations/lim3d/summary.py` (inputs from `simulations/lim3d/slmlim.py`, `worker.py`, `job3.py`; see `simulations/lim3d/README.md`) | `simulations/lim3d/results/summary.txt` |
| Old line-focus limits (retired 2 zR rule) | `cd core/audit && python prac.py GH_912_2.0_b20:full` (configs in `CFG`; `:200` for true 200 um moves; several args allowed) | printed + `prac_*.json`; minutes per design |
| L3 motorized stage (L4 following) | `python simulations/lim3d/stage.py gaea,test` | `simulations/lim3d/results/stage_*.json` |
| Tolerance scans | `cd core/audit && python tol912.py GH20_full` (see the names at the bottom of tol912.py) | `tol912_*.json`; summarize with `python tolsum2.py` |
| First T2 lens (P*) tolerance | `cd core/audit && python tolS.py GH_912_2.0` | `tolS_*.json` |
| Efficiency limits vs flyback width | `cd core/tilt2 && python effT.py`; `cd core/audit && python etaGH.py` / `etaAA.py` | json tables |
| Hologram deflection, separation, pupil walk, P* | `cd simulations/sep912 && python sep912.py`; `cd simulations/sep && python pstar.py` | `sep912.json`, printed |
| AOD aperture clipping check | `cd core/audit && python clipchk3.py` | printed (~10 min) |
| G&H 4100 longitudinal AOD | `cd core/audit && K=GH4100 python gh4100.py` | printed + json |
| Pixelation | `cd simulations/pix && python pix.py && python pixlim.py` | `pix.json`, `pixlim.json` |
| LC angle-of-incidence model | `cd simulations/aoi && python lc.py` | printed |
| Monte Carlo survival | `cd simulations/mc && python cmp.py` | printed |
| Time-origin and axial-kick checks | `cd checks/misc && python time_origin_check.py`, `python axial_kick_estimate.py` | printed |

## Using the simulator directly

    import sys; sys.path.insert(0, 'core/tilt2')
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
| anim3d (current, 3D trap): hologram widget + beam sweep animation | `python animdata.py 763,596,387` (data, ~3 min per move), then `python build.py 387` → `hologram_3d_trap_912nm.html`, `AOD_beam_sweep_on_SLM_912nm.html` (loop) and `stage.html` (for filming with `figures/video2/render.py`) |
| viz, video2 (old, line-focus metric) | superseded by anim3d (2026-12-16) |
| aodphase (AOD chirp phase) | edit `body.js`, then `python build.py` |
| pstar2 (P* vs move time) | `python pdata.py` (~6 min, 352–3000 µs), then `python build.py` |
| seq (strobe timing diagram) | `npm install`, then `node r.mjs` |
| layout912 (setup layout deck) | `python views.py` then `node deck.js` (needs shapely, pptxgenjs) |

## Folders

tilt2 = simulator (aodsim.py), tilted SLM model (tiltsim.py), fringing efficiency (effT.py) ·
audit = speed limits, tolerances, 912 nm checks, G&H 4100 · sep / sep912 = deflection, separation, walk, P* ·
pix = pixelation · aoi = LC angle model · mc = Monte Carlo · checks = 2026-12-14 checks · viz, video2, aodphase,
pstar2 = visualizations · seq = timing diagram · layout912 = setup layout · atomdyn = trap-limited speed (trapsplit.py) + atom dynamics · endfix = plan B (superseded).
Bundles named `*_2026-12-1x.py` in audit are concatenated copies kept in the Claude project; run the single files.

## Known model limits

1D scan-axis model (simulations/atomdyn/ multiplies it by an ideal Gaussian for the static-tone axis, separable pupil); paraxial
objective; flyback width assumed (10 um); no AOD-aperture clip except in clipchk*.py and atomdyn (CLIP=1);
checks/axial_kick_estimate.py is superseded by simulations/atomdyn/.

## Plan B: hologram correction for the waiting-trap focus (simulations/endfix/, 2026-12-15) - SUPERSEDED

Superseded by simulations/atomdyn/: its premise (+1.52 / +1.22 zR waiting offset) is the line-focus metric. The real trap bottom of the
waiting trap is only +0.14-0.20 zR from the static-trap plane (static tone on the other axis), so no hologram change is
needed. Kept for reference only.

The current hologram leaves the moving trap +1.52 / +1.22 zR from the nominal focal plane while it waits at the start / end
of the 763 us move (the 2 mm SLM beam overlaps hologram regions written for the start of the acceleration).
simulations/endfix/ adds a zero-net-curvature correction within about +-3 mm of each waiting position on the SLM.
Run everything from inside simulations/endfix/.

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

## Trap-limited speed (simulations/atomdyn/trapsplit.py, 2026-12-15)

Criterion (Caltech's, applied to the trap the atom sees): at every instant of the move the 3D trap intensity
- scan-axis x-z intensity from the full model (AOD, tilted-SLM hologram, T2 imaging P*, 20 mm objective aperture)
  times the static-tone axis factor 1/sqrt(1+(z/zR)^2) -
must have a single maximum: no second local maximum >= 50% of the main peak behind a dip >= 1% of the peak.
Grid 0.05 zR x 0.05 w0 over +-6 zR, +-6 w0; saddle (dip) found by 8-neighbour connectivity; 200 instants per move.
1% of a 1 mK trap is ~10 uK (~10 axial quanta); shallower dips are aperture ripple on a flat-topped spot, not a double
well. The verdicts do not change between 0.5% and 2% (the secondary maximum never exceeds 42% before the SLM limit).
Hologram slopes above ~700 rad/mm alias on the 4 um pupil grid (a comb of spots ~0.9 w0 apart): use FINE=1 below ~340 us.
Fix 2026-12-16: the focusing integral now uses the lab pupil coordinate M_post*(xi + s*vx); before, the sheared coordinate
put the beam up to ~18-24 mm off-axis and tilted every x-z map by up to ~1.3-1.7 rad. The split verdicts are unchanged (a
shear keeps the maxima and saddles; rerun: results/scan4*.json, identical ratios); prof3.py (atom dynamics) has the same fix and its
results were rerun (results/dynL.json, 0.02 mK depth grid).
Worst instant of the 310 us move: figures/trap3d_worst_310us.png.

    cd simulations/atomdyn
    MODE=holo TS=350,400,450 python trapsplit.py            # CLIP=1 for the hard 15 mm AOD aperture
    FINE=1 SUF=_310 MODE=holo TS=310 python trapsplit.py    # near the SLM Nyquist limit
    MODE=plain TS=4500,5000 python trapsplit.py             # calibration: plain AOD
    python split_summary.py

Results, 912 nm setup (G&H 4085, 2 mm SLM beam, 20 deg), full band:

| Move | Verdict | Largest secondary max | True distance, avg speed | Hologram slope |
| --- | --- | --- | --- | --- |
| Plain AOD 4.0 / 4.5 ms (line focus 3.2 / 2.8 zR) | split | 1.00 | 557 um | - |
| Plain AOD 5.0-7.0 ms (line focus 2.6-1.8 zR) | single | 0 | 557 um, <= 0.11 m/s | - |
| Hologram 450 / 400 / 350 us (also with the 15 mm clip at 350, 400) | single | 0.35 / 0.38-0.40 / 0.41-0.42 | 842 / 904 / 1002 um; 1.9 / 2.3 / 2.9 m/s | 401 / 490 / 629 rad/mm |
| Hologram 335 / 320 / 310 us (2 um grid) | single | 0.42 / 0.42 / 0.41 | 1048 / 1093 / 1133 um; up to 3.7 m/s | 689 / 761 / 818 rad/mm |
| Hologram < ~310 us | not displayable: slope > GAEA pixel Nyquist pi/3.74 um = 840 rad/mm | | | |

- Plain AOD: the real 3D trap splits between 4.5 and 5.0 ms (line focus 2.6-2.8 zR); Caltech's line-focus 2 zR (6.4 ms,
  0.087 m/s) is a conservative proxy for it.
- Hologram: the trap never splits down to the SLM's own limit, so the trap-limited speed is set by the SLM pixel Nyquist:
  ~310 us, ~1.1 mm, ~3.7 m/s (true distance from the analytic endpoint shift, which saturates at the Nyquist cap
  lambda f_obj/(2 p M_post) ~ 290 um per end). The secondary maximum is a side lobe 2-3 w0 to the side, <= 42% of the main.
- Not part of this criterion but binding in practice: the SLM first-order efficiency at the move ends (Efron fringing,
  footprint averaged, worse end) is 0.28 / 0.08 / 0.00 at 310 us and 0.41 / 0.20 / 0.06 at 350 us for flyback widths
  dX = 2 / 4 / 6 um (0.52 / 0.32 / 0.17 at 400 us). And a trap that does not split can still move faster than the atom
  can follow (see the atom-dynamics section).

## Atom dynamics (separate heating check, not the speed criterion; simulations/atomdyn/, 2026-12-15)

`prof3.py` computes the 2D (x, z) focal intensity of the moving trap for the hologram designed for each move time T
(P* re-optimized per T), every ~1.5 us, in a frame that follows the spot centroid. `dyn3.py` / `dyn4.py` multiply it by
an ideal Gaussian for the static-tone axis, scale the RF power so the waiting trap has depth Uw, and integrate a
classical Cs atom in x and z (RK4, 20 ns), starting at rest at the trap bottom, including the RF-sweep and centroid
accelerations. Output: energy above the final trap bottom 150 us after the move. Checks: a static potential gives 0.0 uK;
halving the time sampling changes nothing. `glitch.py` shows the two hot spots (about 1.3 um apart, offset in z) whose
brightness swaps near tau = 0.16 and 0.85 - the reason a 1D "max over x" profile is unusable.

    cd simulations/atomdyn
    TS=694,763,900 python prof3.py          # ~3 min per T (CLIP=1 for the hard 15 mm AOD aperture: ~10 min per T)
    python dyn4.py "q_T*.npz"               # or "c_T*.npz" for the clipped runs; writes dyn4.json

Results (rerun 2026-12-16 with the lab pupil coordinate, `python dynL.py Lq_T*.npz`), 912 nm setup, full band; energy in uK
after the move at Uw = 0.5 / 1 / 2 mK and the worst over 0.5-2 mK on a 0.02 mK grid (resonant in Uw: design against the worst):

| T (us) | no AOD clip | worst | 15 mm AOD clip | worst |
| --- | --- | --- | --- | --- |
| 500 | lost / 6.5 / 26 | 43 (lost <= 0.5 mK) | - | - |
| 694 | 6.1 / 7.2 / 6.9 | 14 | 1.5 / 0.1 / 0.0 | 3.3 |
| 763 | 4.3 / 1.0 / 1.5 | 8.8 | 0.1 / 0.0 / 0.0 | 0.5 |
| 800 | - | - | 0.1 / 0.0 / 0.0 | 0.4 |
| 900 | 2.9 / 0.3 / 0.1 | 2.9 | 0.1 / 0.0 / 0.0 | 0.1 |
| 1000 | 0.2 / 0.1 / 0.0 | 0.8 | 0.0 | 0.0 |
| 1200 | 0.0 | 0.1 | - | - |

Waiting trap: bottom +0.12-0.23 zR (0.2-0.4 um) from the static-trap focal plane and 0.1-0.6 um sideways from the spot
centroid (smaller for slower moves); normal-mode frequencies 0.66-0.71 (soft, mostly axial) and 0.64-0.74 (stiff, mostly
radial) of an ideal Gaussian trap of the same depth. Peak intensity during the move 0.89-1.25 of the waiting trap
(0.81-1.19 at 500 us).
Caveat: the atom starts at rest; an atom with a finite starting temperature gains more on average and can be lost in shallow
traps (estimated before the coordinate fix, not rerun). Not included: thermal initial motion (adds the same energy
on average), circular objective aperture (separable model), RF-power ramps.
