# lim3d: practical speed limits on the 3D trap criterion (2026-12-16)

Every 912 nm design, true 200 um and full-band moves, for two SLMs (PLUTO-2.1 and GAEA-2.1).
This folder replaces the 2 zR line-focus rule in `core/audit/prac.py` as the speed criterion.

## Criterion

A move of duration T passes if all of these hold:

1. **Trap single.** At every instant (160 per move), the 3D trap has no second local maximum >= 50% of the main peak behind a dip >= 1% of the peak. This is Caltech's no-split criterion applied to the real trap.
   - The trap is I(x,y,z) = Ix(x,z) x Iy(z). Ix comes from the full model (AOD, tilted-SLM hologram, T2 imaging P*, 20 mm objective aperture). Iy = 1/sqrt(1+(z/zR)^2) is the static tone.
   - Grid: 0.05 zR x 0.05 w0 over +-6. Saddles are found with 8-connectivity.
   - Focusing uses the lab pupil coordinate M_post*(xi + s*vx).
   - The 2 um pupil grid (N = 8192) is used when the hologram slope exceeds 550 rad/mm.
2. **Trap present.** The peak is >= 0.2 of an ideal trap, i.e. <= 5x power.
3. **SLM efficiency.** The footprint-averaged first-order efficiency is >= 0.2 at the move ends. Flyback dX is 10 um for PLUTO and 4 um for GAEA; the LC walk-off is included.
4. **Nyquist.** The hologram slope is <= pi/p: 393 rad/mm (PLUTO, 8 um) or 840 rad/mm (GAEA, 3.74 um).

Rules 3–4 come from a slow-to-fast scan in T (`slmlim.py`). Rule 1 is tested at the GAEA limit and bisected if it fails (`worker.py`). True 200 um moves scan downward from the old limit and are then bisected.

The plain AOD is judged by the same test (`job3.py`). Its trap splits at a line-focus offset of 2.59 zR, so v_plain = v(2 zR) x 1.295:

| Design | v_plain |
| --- | --- |
| G&H 12 mm | 0.113 m/s |
| G&H 9 mm | 0.151 m/s |
| G&H 6 mm | 0.226 m/s |
| AA | 0.208 m/s |
| 4100 (1064 nm) | 1.18 m/s |

## Files

| File | What it does |
| --- | --- |
| `common.py` | Loads `core/audit/prac.py` (configs, simulator) and defines the SLMs, the 18 rows, `D_for`, `slope`, `eta_min` and `build4100`. All JSON goes to `results/`. |
| `slmlim.py` | Efficiency and Nyquist limits per row and SLM → `slmlim.json` |
| `split3d.py` | `split_test(key, mode, T)`: the 3D test (verdict, side-lobe ratio, min peak, P* offset s) |
| `worker.py` | `python worker.py resA.json AA_912_1.5:full AA_912_1.5:200 ...` (trap limits) |
| `job3.py` | Plain-AOD calibration (G&H bisected; AA and 4100 predicted, then verified) and the 4100 hologram limit → `res3.json` |
| `pluto_chk.py` | 3D test at the PLUTO full-band limits → `pluto_*.json` |
| `summary.py` | Practical limit per SLM: max(T_trap, T_eff, T_nyq), with v, true distance, depth, gain → `summary.json`, `summary.txt` |
| `slopes_at_lim.py` | AOD sweep, endpoint shift and hologram slope at each limit → `slopes_at_lim.json` |
| `tol3d.py`, `tolpeak.py` | Setup tolerances (first T2 lens Δs, registration, drift) at 1.1x the GAEA limit → `tol3d.json`, logs |

Run from anywhere: `python simulations/lim3d/summary.py`. Full reruns of `worker.py` take hours per row group on 2 cores.

## Results (912 nm; speeds are true atom distance / T)

| Design | Move | PLUTO-2.1 | GAEA-2.1 |
| --- | --- | --- | --- |
| AA, 1.5 mm SLM beam | 200 um | 4.75 m/s (42 us, depth) | same |
| AA, 1.5 mm SLM beam | full band | 1.51 m/s, 474 um (eff.) | 3.05 m/s, 659 um (trap lost, pupil walk) |
| AA, 2 mm | 200 um | 5.13 m/s (39 us, depth) | same |
| AA, 2 mm | full band | 2.67 m/s, 533 um (eff.) | 4.12 m/s, 665 um (trap lost) |
| G&H, 1.5 mm | 200 um | 2.51 m/s (80 us, depth) | same |
| G&H, 1.5 mm | full band | 0.80 m/s, 720 um (eff.) | 1.64 m/s, 898 um (eff.) |
| G&H, 2 mm | 200 um | 1.87 m/s (107 us, split) | same |
| G&H, 2 mm | full band | 1.44 m/s, 778 um (eff.) | 2.96 m/s, 1024 um (eff.) |
| G&H setup, 2 mm at 20° | 200 um | 1.85 m/s (108 us, split) | same |
| G&H setup, 2 mm at 20° | full band | 1.42 m/s, 772 um (eff.) | 2.84 m/s, 998 um (eff.) |

Options and minimum depths are in `results/summary.txt`.

Setup tolerances at 1.1x the GAEA limit:

| Move | First T2 lens | Registration | Drift |
| --- | --- | --- | --- |
| Full band | -4 / +2 mm (fails by depth) | +-200 um | +-2 mm |
| 200 um | -16 / +8 mm | -100 / +50 um | +-4 mm |

Trap-limited is not atom-limited. The 200 um moves need a peak acceleration of 1–7.6e5 m/s², while a trap holds about 1.1e5 m/s² per mK of depth.

## RF trajectory for a min-jerk atom (2026-12-17)

The hologram deflection depends only on the beam position on the SLM, i.e. on the RF frequency, so the true atom position is a static map
x = G(f). G itself depends on the chirp profile (the hologram cancels the AOD lens for the chirp rate at each position), so RF and hologram
are solved together: f_k(t) -> hologram -> G_k(f) (simulated, atom x = f_obj (V + <angle>) / M_post) -> f_{k+1} = G_k^-1(min-jerk). Converges in ~6 iterations.

| Setup, full band | min-jerk RF (before) | RF designed for a min-jerk atom |
| --- | --- | --- |
| 596 us: true distance, peak speed/avg, peak accel, max slope, lowest eta | 752 um, 2.06, 1.38e4 m/s^2, 263 rad/mm, 0.27 | 738 um, 1.875, 1.20e4, 243, 0.31 |
| 387 us: same | 939 um, 2.24, 4.69e4, 520, 0.29 | 883 um, 1.876, 3.40e4, 441, 0.375 |
| PLUTO-2.1 limit (eta >= 0.2) | 542 us, 772 um, 1.42 m/s | 505 us, 781 um, 1.55 m/s; trap single (side lobe 0.34, peak 0.42) |
| GAEA-2.1 limit (eta >= 0.2) | 352 us, 998 um, 2.84 m/s | 309 us, 1022 um, 3.30 m/s; trap single but close (side lobe 0.48, peak 0.28) |

Why: v_atom ~ A alpha + C alpha^2 (the hologram deflection changes at curvature x beam speed on the SLM, both ~ alpha), so a min-jerk RF gives a
peaky atom speed. The designed RF chirps ~10% slower mid-move and faster near the ends; the hologram's end slope ~ integral alpha^2 dt drops.
Files: `truemj.py` (design at 596/387 us), `tmj_limit.py`, `tmj_eval.py` (limits and trap checks), `tmj_fig.py` -> `figures/true_minjerk_387us.png`.

### Tolerances and heating with the designed RF (2026-12-17)

`tmj_save.py` stores the designed f(t) (smoothed: min-jerk + sin^2(pi tau) sum_k a_k sin(k pi tau), k = 1..10; residual <= 0.1 um at the atoms),
`tmj_tol.py` scans the first T2 lens (ds), registration and drift at the 10%-margin operating points (pass: side lobe < 0.5 and peak >= 0.2),
`simulations/atomdyn/profD.py` (DESIGN=1) and `simulations/atomdyn/dynD.py` run the classical-atom heating check; `simulations/atomdyn/dyn4.py` now takes the AOD-sweep acceleration
from the designed f(t) for `d*` files (it was hard-wired to min-jerk).

| Operating point | T2 lens ds | Registration | Drift | Heating, atom from rest (no clip / 15 mm AOD clip) |
| --- | --- | --- | --- | --- |
| PLUTO, 556 us | -8 / +4 mm | +-200 um | +-4 mm | <= 27 / <= 84 uK over 0.5-3 mK, lost <= 0.34 mK (min-jerk RF: <= 25 / <= 24 uK) |
| GAEA, 340 us | -4 / +2 mm | +-200 um | +-2 mm | lost <= 1.64 / <= 2.34 mK (min-jerk RF: <= 2.74 / <= 2.34 mK) |

## Static Y line moved in parallel by the X AOD (rows.py, rows_lens.py)
Y AOD drives a static comb (10 µm pitch at the atoms = 0.539 MHz; 30 MHz band ≈ 55 rows); the X AOD moves every row together.
The 1D hologram gives every row the same X correction. The only row-dependent effect is a static pupil offset
Dy = 36 (s − 1.67 mm) y0 / f_obj on the objective aperture (T2 images P*, not the Y pivot), which clips the beam and tilts the trap
axis by asin(Dy/f_obj). x-path spread between rows ≤ 0.5 µm, bottom y offset ≤ 0.6 µm, side lobe slightly lower at the edges.

| operating point | rows (depth ≥ 0.2, single, on panel) | rows, ≥ 90 % depth of row 0 | rows, tilt ≤ 10° |
|---|---|---|---|
| GAEA 340 µs, s = 23.2 mm | 25 (depth-limited) | 13 | 9 |
| PLUTO 556 µs, s = 14.5 mm | 31 (panel) | 21 | 15 |
| 763 µs min-jerk, s = 11.2 mm | 31 (panel) | 29 | 21 |

Fix: a Y-only cylindrical field lens at an intermediate focus moves the Y pivot image to s_d without changing focus or
magnification; residual Dy = 36 (s − s_d) y0 / f_obj. T2 (L3–L4 focus, on the L3/L4 stage): F = 1e4 mm²/(s_d − 1.67 mm).
T1 (L1–L2 focus, f2 = 50 mm): F = f2²/(s_d − 1.67 mm); also shrinks the row footprint on the SLM to (52.5 mm − s_d)·4.18 mrad per row.
rows_lens.py interpolates the rows.py results in Dy (the trap depends on the row only through Dy). Results: results/rows_lens.json,
figures/yline_rows_912nm.png.

## Tolerances on the 3D criterion (tolall.py, tolsum3d.py, clock.py), 2026-12-17
`python tolall.py CASE [ERR ...]` scans one error at a time (L3 position ds, registration reg, drift as placed dd and
re-mapped ddm, phase scale ps, x-scale xs, move time dT, SLM tilt db) for the cases in `CASES` (each design at 1.1 x its
GAEA-2.1 limit, plus the checklist test moves 763 us and 449 us). Pass = 3D trap single and peak >= 0.2 at every instant.
Results: results/tolall_CASE.json; table: `python tolsum3d.py`. `clock.py CASE` adds SLM clocking: each horizontal slice of
the beam sees the hologram shifted by gamma*eta, slices are recombined into a 2D pupil and focused in 3D.
These replace the retired line-focus tolerance scripts (core/audit/tol912.py, core/audit/tolS.py).
