# review (2026-12-17)

Checks of things the paraxial model leaves out.
- `rt.py`, `rt2.py`, `rt3.py`, `rt4.py`: real 3D ray trace of T2's L3 (Thorlabs AC508-100-B,
  R = 65.8 / -56.0 / -280.6 mm, 13 mm N-LAK22, flint thickness assumed 2 mm, EFL 100.2 mm at 912 nm)
  with the stop at P*: tangential/sagittal focus vs field angle (field curvature, astigmatism)
  and chief-ray exit angle (pupil aberration -> beam walk on the objective BFP), both orientations.
- `power.py`: Cs trap depth per power at 912 nm (D1+D2, counter-rotating terms), scattering, SLM load.
