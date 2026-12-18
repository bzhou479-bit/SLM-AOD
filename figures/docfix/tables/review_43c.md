### 4.3c Real T2 lenses (review, 2026-12-17)

All other results on these pages treat L3 and L4 as ideal thin lenses. With the hologram deflection, the beams cross L3 up to ≈20 mm off axis (±12° at P\*), so the real lenses matter. L3 was ray-traced (AC508-100-B, Thorlabs catalog radii 65.8 / −56.0 / −280.6 mm, 13 mm N-LAK22; flint thickness assumed 2 mm, EFL 100.2 mm at 912 nm), L4 modeled as the same doublet form at f = 600 mm. Per instant, the 3D trap test then adds the lens pupil aberration (beam landing shift on the back aperture) and the field curvature + astigmatism (x and y focus shifts at the atoms), with the L3 position re-optimized. Code: GitHub <code>checks/review/t2lens.py</code>, <code>simulations/lim3d/realt2.py</code>.

<b>Key point: no move fails the 3D criterion with the real lenses (side lobe and peak change by ≤ 0.02), so the speed limits stand. Two things change at the handoff: (1) with L3 in its catalog orientation the trap at the start of the move tilts up to 22° and the best L3 position for full-band moves moves 5–9 mm away from the model's; flipping L3 removes both. (2) Field curvature puts the trap at the move ends 0.8–1.6 z_R off the static plane whichever way L3 faces.</b>

<table header-row="true">
<tr>
<td>Move</td>
<td>L3</td>
<td>Best L3 offset s (mm)</td>
<td>Largest side lobe (fraction of main)</td>
<td>Lowest peak (fraction of ideal)</td>
<td>Beam walk on the objective at start / end (mm)</td>
<td>Trap-axis tilt at start / end (°)</td>
<td>Trap bottom at start / end vs the static plane (z_R)</td>
</tr>
<tr>
<td>Full band, 387 µs (GAEA-2.1 point)</td>
<td>ideal (paraxial, as published)</td>
<td>22.8</td>
<td>0.39</td>
<td>0.35</td>
<td>3.0 / 1.4</td>
<td color="red_bg">12 / 5</td>
<td>+0.10 / +0.15</td>
</tr>
<tr>
<td>Full band, 387 µs (GAEA-2.1 point)</td>
<td>AC508-100-B curved side to SLM</td>
<td>14.2</td>
<td>0.40</td>
<td>0.33</td>
<td>5.9 / 3.5</td>
<td color="red_bg">22 / 14</td>
<td color="red_bg">-1.30 / -1.50</td>
</tr>
<tr color="blue_bg">
<td>Full band, 387 µs (GAEA-2.1 point)</td>
<td>AC508-100-B flat side to SLM</td>
<td>22.3</td>
<td>0.41</td>
<td>0.34</td>
<td>3.0 / 1.4</td>
<td color="red_bg">12 / 6</td>
<td color="red_bg">-1.30 / -1.55</td>
</tr>
<tr>
<td>Full band, 596 µs (PLUTO-2.1 point)</td>
<td>ideal (paraxial, as published)</td>
<td>14.4</td>
<td>0.28</td>
<td>0.47</td>
<td>1.6 / 0.6</td>
<td>6 / 2</td>
<td>+0.15 / +0.15</td>
</tr>
<tr>
<td>Full band, 596 µs (PLUTO-2.1 point)</td>
<td>AC508-100-B curved side to SLM</td>
<td>8.9</td>
<td>0.30</td>
<td>0.45</td>
<td>3.1 / 1.4</td>
<td color="red_bg">12 / 5</td>
<td color="red_bg">-0.85 / -0.90</td>
</tr>
<tr color="blue_bg">
<td>Full band, 596 µs (PLUTO-2.1 point)</td>
<td>AC508-100-B flat side to SLM</td>
<td>14.0</td>
<td>0.30</td>
<td>0.46</td>
<td>1.6 / 0.6</td>
<td>6 / 2</td>
<td color="red_bg">-0.85 / -0.95</td>
</tr>
<tr>
<td>Full band, 763 µs (test move)</td>
<td>ideal (paraxial, as published)</td>
<td>11.2</td>
<td>0.22</td>
<td>0.54</td>
<td>1.2 / 0.4</td>
<td>5 / 1</td>
<td>+0.15 / +0.20</td>
</tr>
<tr>
<td>Full band, 763 µs (test move)</td>
<td>AC508-100-B curved side to SLM</td>
<td>6.5</td>
<td>0.23</td>
<td>0.53</td>
<td>2.4 / 1.1</td>
<td>10 / 4</td>
<td color="red_bg">-0.70 / -0.80</td>
</tr>
<tr color="blue_bg">
<td>Full band, 763 µs (test move)</td>
<td>AC508-100-B flat side to SLM</td>
<td>10.8</td>
<td>0.23</td>
<td>0.52</td>
<td>1.2 / 0.4</td>
<td>5 / 1</td>
<td color="red_bg">-0.75 / -0.80</td>
</tr>
<tr>
<td>True 200 µm, 119 µs</td>
<td>ideal (paraxial, as published)</td>
<td>17.1</td>
<td>0.48</td>
<td>0.24</td>
<td>0.4 / 0.2</td>
<td>1 / 1</td>
<td>+0.05 / +0.05</td>
</tr>
<tr>
<td>True 200 µm, 119 µs</td>
<td>AC508-100-B curved side to SLM</td>
<td>16.8</td>
<td>0.48</td>
<td>0.24</td>
<td>0.4 / 0.2</td>
<td>2 / 1</td>
<td>-0.05 / -0.05</td>
</tr>
<tr color="blue_bg">
<td>True 200 µm, 119 µs</td>
<td>AC508-100-B flat side to SLM</td>
<td>17.1</td>
<td>0.48</td>
<td>0.24</td>
<td>0.4 / 0.2</td>
<td>1 / 1</td>
<td>-0.05 / -0.05</td>
</tr>
</table>

Red: tilt above 10° (the placeholder used for the Y line) or trap bottom more than 0.5 z_R off the static plane. The sign of the focus shift is the model's (negative = toward the objective); confirm on the bench (checklist 5.5). Designed-RF operating points behave the same (340 µs: tilt 22° / 10° at the start with L3 as built / flipped, bottom −1.4 to −1.6 z_R).

What the numbers mean:

- <b>L3 orientation.</b> L3's real job here is imaging P\* onto the back aperture with chief rays up to ≈20 mm off axis. In the catalog orientation (curved side toward the SLM) that imaging runs through the lens backwards: chief rays at 200 mrad come out 25 mrad off telecentric, which moves the beam on the back aperture by up to 15 mm before L3 is re-positioned and still ±2.4–5.9 mm after (test move to GAEA-2.1). Flat side (R = −280.6 mm) toward the SLM: ≤ 0.6 mm. The 2 mm beam itself is too small to care about the orientation.
- <b>Flipping L3 moves it.</b> Its front focal distance drops from 99.4 to 91.6 mm, so its front vertex sits 7.8 mm closer to the SLM for the same s (vertex at 39.1 mm + s from the SLM). The mount then clears the incident beam by 5.9 / 7.8 / 9.6 / 14.2 mm at s = 8 / 11.2 / 14.5 / 22.8 mm (layout ray trace). The planned stage travel (47.5–72.5 mm from the SLM) then covers s ≈ 8–33 mm: all operating points and the GAEA-2.1 limit (25.4 mm), but not s = 0 (plain-AOD baseline with T2 at P).
- <b>Field curvature.</b> The relay's image surface curves toward L3: at the move ends the trap focus moves ≈1.4–1.7 z_R (GAEA-2.1 points), 1.0 z_R (PLUTO-2.1), 0.9 z_R (test move), 0.1 z_R (true 200 µm). This only matters at the handoff (both ends see nearly the same shift, within 0.25 z_R). Cheapest fix: shorten the L3–L4 spacing by ≈4.1 / 2.6 / 2.3 mm for those moves (0.345 z_R per mm), which puts both ends on the static plane and moves the mid-move trap by the same amount instead. Proper fix: a field-flattening negative lens near the L3–L4 focus, or a scan lens + tube lens pair designed for ±12°. Longer relay focal lengths reduce it as 1/f₃.
- <b>Astigmatism.</b> The x (scan) focus moves about twice as far as the y focus (x−y ≈1.5 z_R at the GAEA ends). It does not change the 3D verdicts here; removing it with extra hologram x curvature (≈0.5 D at the ends) changes the side lobe and peak by ≤ 0.02. Optional.
- <b>Handoff tilt remains with ideal lenses too:</b> 12° / 6° (GAEA-2.1 start / end), 6° / 2° (PLUTO-2.1), 5° / 1.5° (test move). The Y-line study counts tilts above 10° against rows; the same tolerance has to be applied here, and at the GAEA-2.1 point it is exceeded at the start of the move for every row.

Other checks from the same review:

- <b>Apertures after the SLM.</b> The beam reaches 20.2–21.7 mm off axis at L3 and L4 at the GAEA-2.1 ends (14.6 mm at the test move). L3 (Ø2\", ≈22.9 mm clear radius) fits; L4 needs the 6 mm beam radius on top, 26–28 mm, so L4 must be Ø75 mm (3\") for GAEA-2.1 moves (Ø2\" is enough up to the test move, 20.6 mm). A Y field lens at the L3–L4 focus must be clear over ≈ ±22 mm in x (≥ 45 mm long); place it 5–10 mm off the focus so dust on it is not imaged onto the atoms (5 mm costs 0.03 µm of Y focus).
- <b>Objective field.</b> GAEA-2.1 moves reach ±0.51 mm from the axis at the atoms (±0.35 mm for the test move), plus ±0.16 mm for the Y line: the objective must be diffraction-limited and flat over ≈ Ø1.1 mm. Confirm with its spec.
- <b>SLM panel margin.</b> With the 2 mm beam at 20°, the 1/e² footprint spans −7.27 to +7.92 mm along the surface (15.19 mm, the extra on the + side comes from the larger angle of incidence). Centered 0.3 mm off, its edges sit 0.07 mm inside the PLUTO-2.1 panel (0.17 mm on the GAEA-2.1): ≈2% of the parked beam falls on the inactive border, a non-2π phase step at the handoff (checklist 4.8). Accept it, or reduce d to ≈49 mm (≈7% shorter hologram).
- <b>Y AOD distance.</b> At 60 mm the X scan (±19.4 mrad) moves the beam ±1.2 mm inside AOD Y: with a 15 mm aperture along x the 1/e² edge comes within 0.3 mm of the aperture edge at the band ends. 30 mm halves the walk and the Y pivot offset (0.83 mm from P).
- <b>Switching move types.</b> A different move type needs a new hologram (≥ 1 SLM frame plus LC settling, tens of ms) and a different L3/L4 position (seconds). Moves mixed within one sequence must share P\*, i.e. the same AOD sweep / move time.
- <b>Power.</b> At 912 nm a w₀ = 0.70 µm Cs trap needs 0.62 mW per mK at the atoms (scattering ≈ 66 photons/s per mK). A 33-row line at 1.7 mK with 0.3 depth at the weakest instant and endpoint efficiency 0.2 needs ≈0.8 W on the SLM (≈0.3 W absorbed on the GAEA-2.1): ask Holoeye for the rating.
- <b>Lens coatings.</b> Use -B (650–1050 nm) for T1 and T2; -C is coated for 1050–1700 nm.
