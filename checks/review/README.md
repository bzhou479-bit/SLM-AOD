# review (2026-12-17)

Checks of things the paraxial model leaves out.
- `rt.py`, `rt2.py`, `rt3.py`, `rt4.py`: real 3D ray trace of T2's L3 (Thorlabs AC508-100-B,
  R = 65.8 / -56.0 / -280.6 mm, 13 mm N-LAK22, flint thickness assumed 2 mm, EFL 100.2 mm at 912 nm)
  with the stop at P*: tangential/sagittal focus vs field angle (field curvature, astigmatism)
  and chief-ray exit angle (pupil aberration -> beam walk on the objective BFP), both orientations.
- `power.py`: Cs trap depth per power at 912 nm (D1+D2, counter-rotating terms), scattering, SLM load.
- `t2lens.py` -> `t2lens.npz`: per chief-ray angle at P*: BFP landing shift and x/y focus shifts for L3 as built
  (curved side toward the SLM) and flipped, L4 = same form scaled to f = 600 mm.
- `simulations/lim3d/realt2.py`: 3D trap test with these tables (L3 position re-optimized), configs ideal / built / flipped /
  fixed (flipped + hologram x-curvature that removes the x-y astigmatism). Results: `simulations/lim3d/results/realt2_*.json`,
  summary `python simulations/lim3d/realt2_sum.py` (run from simulations/lim3d/results).
