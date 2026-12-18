<callout icon="🧭" color="gray_bg">
Part of <i>Cylindrical Lensing Correction</i>. For the student building the 912 nm G&H setup (2 mm SLM beam, SLM at 20°, T2 ×6, L3 flat side toward the SLM). Goes with the <b>Test setup checklist</b> (step numbers in brackets) and the tolerances on the SLM page (8.5). Fitting code with a self-test: GitHub <code>align/tools.py</code>; precision estimates: <code>align/precision.py</code>.
</callout>

# 0 · The idea: calibrate, don't align

<b>Key point: most tolerances look tight only if you try to meet them with mechanical knobs. The SLM is a programmable optic and the AOD a fast scanner, so together they can measure their own geometry to ≈3 µm and ≈0.01°, and the hologram is then rebuilt from the measured geometry. Only six things have to be set mechanically.</b>

<table header-row="true">
<tr>
<td>Absorbed in software (rebuild the hologram from measurements)</td>
<td>Must be set mechanically</td>
</tr>
<tr>
<td>Registration and x-scale (RF → column map)</td>
<td>Pivot plane P (T1 spacing, AOD position)</td>
</tr>
<tr>
<td>SLM drift d and tilt β (the map includes them)</td>
<td>L3 position s (stage)</td>
</tr>
<tr>
<td>SLM clocking γ (write the 1D hologram rotated by −γ on the 2D panel)</td>
<td>L3–L4 spacing and L4 tracking L3 (stages)</td>
</tr>
<tr>
<td>Phase scale per position (LUT from D)</td>
<td>Back-aperture centering (L4 / fold mirror)</td>
</tr>
<tr>
<td>x–y astigmatism of T2 (optional extra x curvature at the ends)</td>
<td>Polarization (λ/2 plate, clean-up polarizer)</td>
</tr>
<tr>
<td>Move end positions (place the static sites where the parked trap is)</td>
<td>Input pointing stability (mounts, fiber collimator)</td>
</tr>
</table>

Rule: never chase a software-absorbable error with a mechanical knob. Measure it, put it in the map, rebuild the hologram (under a minute with the scripts).

# 1 · Tolerance budget

<b>Key point: with these techniques every tolerance has at least 5× margin except two (red): SLM clocking, if the end positions must agree in y to 0.1 µm, and the handoff focus, if it must sit within 0.1 z_R of the static plane. Both are measured at the atom plane and corrected (software rotation; L3–L4 spacing).</b> † = the model still passes at the largest error scanned. Precision numbers come from <code>align/precision.py</code> and the synthetic self-test of <code>align/tools.py</code>.

<table header-row="true" header-column="true">
<tr>
<td>Parameter (unit)</td>
<td>Tolerance, GAEA-2.1 point (387 µs full band / 119 µs true 200 µm)</td>
<td>Tolerance, test move (763 µs)</td>
<td>Technique (section 3)</td>
<td>Expected precision (same unit)</td>
<td>Margin at the GAEA-2.1 point</td>
</tr>
<tr>
<td>Pivot plane P position (mm)</td>
<td>±0.2 (lab choice, checklist 3.2)</td>
<td>±0.2</td>
<td>A: walk-versus-plane fit</td>
<td>±0.01</td>
<td>20×</td>
</tr>
<tr>
<td>Hologram registration (µm)</td>
<td>−100 to +50 (true 200 µm); ±200† (full band)</td>
<td>±400†</td>
<td>B: SLM knife edge</td>
<td>±3</td>
<td>17×</td>
</tr>
<tr>
<td>Hologram x-scale (%)</td>
<td>−2 to +4†</td>
<td>±4†</td>
<td>B</td>
<td>±0.05</td>
<td>40×</td>
</tr>
<tr>
<td>SLM drift d (mm)</td>
<td>±2</td>
<td>±4</td>
<td>B (hologram rebuilt from the measured map)</td>
<td>absorbed by the map</td>
<td>≥10×</td>
</tr>
<tr>
<td>SLM tilt β (°)</td>
<td>±4† (re-mapped)</td>
<td>±4†</td>
<td>B (+ protractor for the coarse setting)</td>
<td>absorbed by the map</td>
<td>≥6×</td>
</tr>
<tr>
<td>SLM clocking, for the trap (°)</td>
<td>±2</td>
<td>±4</td>
<td>C: two-row knife edge, software rotation</td>
<td>±0.01</td>
<td>200×</td>
</tr>
<tr>
<td>SLM clocking, end positions within 0.1 µm in y (°)</td>
<td>0.03 (lab choice)</td>
<td>0.09</td>
<td>C, verified at the atom plane</td>
<td>±0.006–0.01</td>
<td color="red_bg">3×</td>
</tr>
<tr>
<td>Phase scale (%)</td>
<td>±10</td>
<td>±20†</td>
<td>D: zeroth-order null per position</td>
<td>±2</td>
<td>5×</td>
</tr>
<tr>
<td>Polarization vs LC director (°)</td>
<td>≤ 5 (≤ 0.8% leak)</td>
<td>≤ 5</td>
<td>E: unmodulated-light floor</td>
<td>±1</td>
<td>5×</td>
</tr>
<tr>
<td>L3 position s (mm)</td>
<td>−4 to +2</td>
<td>±8</td>
<td>F: zeroth-order walk, then first-order walk</td>
<td>±0.1</td>
<td>20×</td>
</tr>
<tr>
<td>Handoff focus vs static plane, via L3–L4 spacing (z_R)</td>
<td>≤ 0.1 (lab choice; 0.29 mm of spacing)</td>
<td>≤ 0.1</td>
<td>G: differential z stacks on the bench</td>
<td>±0.03</td>
<td color="red_bg">3×</td>
</tr>
<tr>
<td>Back-aperture centering (mm)</td>
<td>±0.5 (3.0 mm walk + 0.5 < 4 mm margin)</td>
<td>±2</td>
<td>H: pupil camera + Ø20 mm iris</td>
<td>±0.05</td>
<td>10×</td>
</tr>
<tr>
<td>Input pointing drift (mrad)</td>
<td>0.15 (= 50 µm on the SLM)</td>
<td>1.2</td>
<td>I: pointing monitor</td>
<td>±0.01</td>
<td>15×</td>
</tr>
<tr>
<td>Move time (%)</td>
<td>±5</td>
<td>±10</td>
<td>AWG clock</td>
<td>10⁻⁶</td>
<td>≫</td>
</tr>
</table>

# 2 · Order of work

1. Prep (checklist 0): motorized stages, scripts (<code>align/tools.py</code>), bench lens with a Ø20 mm iris at the back-aperture plane, focal-plane camera.
2. AODs (2): Bragg, η(f); mount AOD Y as close to AOD X as the housings allow.
3. T1 and the pivot plane (3): technique A.
4. SLM bench tests (1): flyback width, flicker.
5. Place the SLM (4.1), then polarization (E) and the phase scale at 7 positions (D).
6. RF → column map (B) and clocking (C); build the hologram from them.
7. T2: L3 flat side toward the SLM, positioned by F; L4 tracking and back-aperture centering (H).
8. Bench focus (G): L4 follows L3; trim the L3–L4 spacing so the parked ends sit on the static plane.
9. Dynamic tests (8) with the strobe; center the software windows (J).
10. Every day: the 2-minute check (I).

# 3 · Techniques

## A · Pivot plane P from a walk-versus-plane fit (3.2)

- <b>Measures:</b> where the scanned beams cross (P). Expected ±0.01 mm; tolerance ±0.2 mm.
- <b>Setup:</b> bare camera on a rail stage near P; AOD X stepped through 7 tones across 55–85 MHz.
- <b>Procedure:</b> at 5 planes over ±20 mm, record the centroid for each tone. Per plane, fit the walk per MHz; then fit walk-per-MHz against plane position: its zero crossing is P (<code>tools.pivot_plane</code>). First make T1 afocal (shear plate on the 2 mm output), then move the AOD–L1 distance to put P where the drift d needs it.
- <b>Why it works better than eyeballing:</b> the fit uses every plane, so 2 µm centroids give P to ±3 µm (self-test), instead of hunting for the plane "where the spot doesn't move".
- <b>Pitfalls:</b> camera square to the beam; equal tone powers (a saturated tone biases its centroid).

## B · SLM knife edge: registration, scale, drift and tilt in one scan (4.2–4.3)

- <b>Display:</b> a blazed grating with its grating vector along y (period 6–8 pixels) on columns beyond S₀, flat phase before it. The deflected spot (offset in y, so separate from the scan) carries the fraction of the beam beyond the edge.
- <b>Procedure:</b> for 15 edge positions S₀ across the panel, sweep the RF in 0.1 MHz steps and record the deflected-spot power (photodiode behind an iris, or a camera region). Fit an error function per edge: f₅₀ is the RF at which the beam center sits on the edge (<code>tools.knife</code>). Fit the map S(f) through the 15 points (<code>tools.rf_to_column</code>) and build the hologram from that map, not from nominal d and β.
- <b>Precision:</b> the signal changes 0.7% per µm of edge offset at the 1.1 mm footprint, so 10⁻³ power noise gives ≈1 µm per edge; the fitted map is good to ≈3 µm (self-test). d and β come out only to ±0.2 mm and ±0.7° separately (they are correlated), but the hologram needs the map, not d and β.
- <b>Why it beats a narrow stripe:</b> the whole beam contributes, the signal normalizes itself, and the erf fit gives sub-pixel positions.
- <b>Pitfalls:</b> do E and D first (light off the director and a wrong phase scale lower the contrast, not the edge position); redo after any mechanical change near the SLM.

## C · Clocking from two rows, fixed in software (new step, after 4.3)

- <b>Measures:</b> the SLM rotation γ about its normal.
- <b>Procedure:</b> during B, also drive two Y tones that put two rows ≈6.8 mm apart on the panel (±16 rows). The same edge then gives two f₅₀ values; γ = atan(Δf₅₀ · dS/df / Δy) (<code>tools.clocking</code>), ±0.01° with 1 µm per row.
- <b>Fix:</b> write the 1D hologram rotated by −γ on the 2D panel. No sub-0.1° rotation mount is needed.
- <b>Verify at the atom plane:</b> park the RF at each end and image the trap with the move hologram and with a flat one. The y difference is γ × the endpoint shift (3.15 µm per degree at 387 µs, 1.15 µm per degree at 763 µs), so 0.02 µm centroids resolve 0.006–0.02°. Iterate once.

## D · Phase scale by nulling the zeroth order, at the real angles (1.2–1.3)

- <b>Display:</b> a 0/g binary grating (period 4 pixels, vector along y) in a stripe around the beam, with the RF parked there.
- <b>Procedure:</b> step the gray level g and record the zeroth-order power; the null is π (<code>tools.pi_gray</code>). Repeat at 7 RF values across the band → the π gray level per position → per-position LUT scale. A 0/2π grating must show no first order (stroke ≥ 2π).
- <b>Precision:</b> a 10⁻³ null floor fixes π to ±2%; tolerance ±10%.
- <b>Pitfall:</b> do E first; light off the director raises the floor.

## E · Polarization onto the LC director by the unmodulated-light floor (1.1, 4.7)

- Display a full-panel π binary grating and rotate the λ/2 plate before the SLM to minimize the zeroth order. What remains is light off the director (sin²ψ: 0.03% at 1°, 0.8% at 5°) plus the fill-factor part.
- Repeat at both band ends: the slow-shear AOD and the 13–27° incidence can rotate the polarization across the scan. Then set the clean-up polarizer for maximum first order.

## F · L3 position: absolute from the zeroth order, fine from the first order (5.3)

- <b>Absolute:</b> hologram off (flat), camera at the back-aperture plane (bench: L4 back focal plane). The beam walks by M_post · s · θ, so the slope of walk against RF gives s directly (<code>tools.s_from_zeroth</code>): ±0.01 mm with 5 µm centroids.
- <b>Fine:</b> hologram on, step a constant tone across the band, and move the stage to minimize the first-order walk. With L3 flat side toward the SLM the minimum should lie within 0.5 mm of the model's s. If it is 5–9 mm away, L3 is mounted the other way round (Optical design 4.3c).

## G · L3–L4 spacing and the handoff focus on the bench, where axial errors are 48× larger (5.2, 5.5)

- <b>Why the bench:</b> with the 100 mm bench lens in place of the objective, axial lengths scale by (100 / 14.36)² = 48.5. The 0.1 z_R target becomes 8 µm instead of 0.17 µm, and the L3–L4 spacing moves the focus by 28 µm per mm, which the stage (1.6 µm repeatability) resolves easily.
- <b>Differential z stacks:</b> inside one z scan, alternate between the parked moving trap (RF at a move end, move hologram on) and an on-axis reference (RF at band center, flat hologram). Fit w²(z) for each axis (<code>tools.focus</code>): the reference removes stage drift; the fit gives each focus to ±0.4 µm at the bench (±0.005 z_R).
- <b>Set:</b> (1) L4 follows L3: move both stages by 5 mm; the reference focus must not move by more than 8 µm at the bench. (2) Change the L3–L4 spacing until the parked ends sit on the reference plane (model: ≈2.3 mm for the test move, ≈4.1 mm at the GAEA-2.1 point; Optical design 4.3c). The stage readings carry over to the real objective, whose own field curvature is shared with the static traps.

## H · Back-aperture centering and the 20 mm stop (0.5, 5.2)

- Put a Ø20 mm iris at the back-aperture plane on the bench and center the on-axis beam (band center, flat hologram) on it with the pupil camera, ±0.05 mm. The bench then clips the walking beam exactly as the objective will; at the GAEA-2.1 point this clipping is the first thing to fail.

## I · Stability: a 2-minute daily check

- <b>Pointing monitor:</b> a 1% pickoff after the fiber collimator, focused by a 500 mm lens onto a quadrant photodiode or small camera (0.15 mrad → 75 µm). Log continuously.
- <b>Three-edge knife-edge check</b> (B at 3 columns): if the map moved more than 20 µm (40% of the tightest window), redo B and rebuild the hologram.
- <b>Log</b> SLM and AOD temperatures and the RF duty cycle; keep the duty constant (AOD thermal lens).

## J · Final alignment on the trap itself: center the windows (8.6–8.8, 9)

- Registration offset, x-scale, phase scale and hologram rotation are free knobs: each new value is just a rebuilt hologram. For each, step until the trap fails on both sides (strobed z stacks, 3D criterion; later, atom survival after N round trips) and set the middle of the window (<code>tools.window_centre</code>). Centering a window is more robust than chasing an optimum, and it checks the model's tolerance table (section 9 of the checklist) at the same time.
- With atoms: scan the L3–L4 spacing for handoff survival and heating after round trips (10a.1) and set the middle of the plateau.

# 4 · Extra items to buy or borrow

- Ø20 mm iris for the bench back-aperture plane.
- Quadrant photodiode (or small camera) and a 500 mm lens for the pointing monitor.
- Photodiode with an iris for the knife-edge spot (or use a camera region).
- Rail stage for the pivot camera (the MTS25 can be reused).
