<callout icon="💡" color="blue_bg">
<b>In one paragraph.</b> An AOD that is chirped to move a tweezer also acts as a cylindrical lens whose power follows the speed. In our 912 nm setup (0.70 µm waist) this splits the trap above ≈0.11 m/s, so a full-band move takes about 5 ms. We put a <b>static hologram</b> on an SLM a few centimeters after the AOD's image. During the move the beam sweeps across the SLM, so each SLM column is lit at exactly one moment and can carry the opposite lens for that moment. A full simulation of the real optics says the setup can then make the same full-band move in <b>0.35 ms instead of 4.9 ms</b>, over a longer distance, with the trap intact. The cost: one hologram per move type, some light lost at the move ends, and careful calibration. A bench test is being built.
</callout>

# 1 · The problem: AOD moves are slow

A tweezer moved by an AOD is moved by sweeping the RF frequency. The sound wave in the crystal then carries a frequency gradient across the beam, which is exactly a cylindrical lens along the move direction. Its power is proportional to the chirp rate, i.e. to the trap speed: the trap defocuses in x but not in y, and the faster it moves, the worse. For a minimum-jerk move the peak focus shift is

$$
\Delta z_{peak} = 1.875\,\frac{f_{obj}}{M_{pre}M_{post}}\,\frac{v_{avg}}{v_a}
$$

In our setup that is ≈23 z_R per m/s of average speed. Our 3D trap test (below) says the trap splits at 2.6 z_R, i.e. above 0.11 m/s: a full-band (557 µm) move then takes 4.9 ms. Published groups see atom loss at the same point (Caltech: 7–8 w₀ per acoustic transit time, close to our 2.6 z_R). Every rearrangement or inter-zone move pays this.

# 2 · The idea: a static hologram that cancels the lens at every instant

<image source="file-upload://43a66e0c-fd48-81d5-892a-00b2504ffba5">How it works, for the setup's test move (full band in 763 µs). The AOD lens is strongest at mid-move and zero at the ends (1). The beam pivots at P, the image of the AOD, and walks across an SLM placed a drift d = 52.5 mm away, so where it hits the SLM tells you when in the move it is (2). The hologram therefore only has to carry, at each column, the opposite lens for "its" moment (3).</image>

- <b>Position encodes time.</b> For a fixed, monotonic move, each SLM column is visited exactly once, so one fixed pattern corrects the whole move. The SLM is never updated during the move; its frame rate does not matter.
- <b>One hologram per move type.</b> A different move time or distance needs a different pattern (loaded between moves). This suits repeated, fixed moves: inter-zone transport and standard rearrangement steps.
- <b>Side effect: the atom ends farther out.</b> At the ends the hologram acts as a prism and shifts each end outward (70 µm per end for the test move, up to ≈220 µm at the fastest settings). This is deterministic; the static array sites go where the moving trap parks.

<embed source="notion-file-block://43866e0c-fd48-8151-a023-de4bba433e49/9d8854d0-d0db-4637-811f-14aeb23822d5?space_id=c2021dde-3fb2-4e58-a17b-782650cff4a2&name=AOD_beam_sweep_on_SLM_912nm_3d.html" />

Animation: the beam sweeping across the SLM during a full-band setup move at the GAEA-2.1 operating point (937 µm in 387 µs), with the simulated 3D trap the atom sees.

# 3 · Does it work? What the simulation shows

<b>What we simulated.</b> The full optical path of the setup, not a toy model: the exact AOD phase (including the acoustic delay across the beam), propagation to the tilted SLM and back, the relay, the objective's 20 mm aperture, and the 3D trap at the atoms. A move passes only if, at every instant, the trap stays <b>single</b> (no second maximum of 50% or more) and keeps at least <b>20% of its ideal depth</b>, and the SLM still sends ≥ 20% of the light into the trap at the move ends. The plain AOD is judged by exactly the same test.

<image source="file-upload://43a66e0c-fd48-8146-b26a-00b267f67c3f">Same move, same laser power. Without the hologram the x focus is ≈25 z_R away mid-move and there is no trap left. With it the trap stays single, at 0.35–0.5 of the ideal depth.</image>

<image source="file-upload://43a66e0c-fd48-81fd-9f16-00b258ad93d8">How fast the setup can move the atom, at the speed limit. Gray: the plain AOD. Blue: with the SLM.</image>

<table header-row="true" header-column="true">
<tr>
<td>Move (setup: G&H AODF 4085, 2 mm SLM beam, SLM at 20°)</td>
<td>Plain AOD</td>
<td>With SLM, PLUTO-2.1</td>
<td>With SLM, GAEA-2.1</td>
<td>What stops it going faster</td>
</tr>
<tr>
<td>Full RF band, min-jerk RF</td>
<td>4.9 ms for 557 µm (0.11 m/s)</td>
<td>542 µs for 772 µm (1.42 m/s)</td>
<td>352 µs for 998 µm (2.84 m/s)</td>
<td>SLM efficiency at the move ends</td>
</tr>
<tr>
<td>Full RF band, RF shaped so the atom moves min-jerk</td>
<td>—</td>
<td>505 µs for 781 µm (1.55 m/s)</td>
<td>309 µs for 1022 µm (3.30 m/s)</td>
<td>SLM efficiency at the move ends</td>
</tr>
<tr>
<td>Exactly 200 µm</td>
<td>1.8 ms (0.11 m/s)</td>
<td>108 µs (1.85 m/s)</td>
<td>108 µs (1.85 m/s)</td>
<td>the trap (coma side lobe reaches 50%)</td>
</tr>
</table>

- <b>16–29× faster with the GAEA-2.1, 13–16× with the PLUTO-2.1</b>, and full-band moves cover 1.4–1.8× the plain AOD's distance.
- <b>The atom is fine at the slower operating point:</b> with the PLUTO-2.1 (556 µs) it heats by ≤ 27 µK in 0.5–3 mK traps. At the GAEA-2.1 operating point (340 µs) a cold atom needs a trap of ≥ 1.7 mK; there the atom, not the optics, sets the speed.
- <b>Lines of atoms move together:</b> a static Y line at 10 µm pitch can be moved in parallel, 31–33 rows with a small Y field lens (Optical design 4.3b).

# 4 · Why we trust the numbers

- <b>Calibrated on the plain AOD.</b> The same model and criterion put the plain-AOD failure at 2.6 z_R of focus shift, where Caltech and Harvard see their loss onset (Literature comparison).
- <b>Physics checks pass.</b> The plain AOD matches the closed-form focus shift; the trap depth matches the analytic drift limit (0.53 vs 0.532); results scale exactly with wavelength; numerical grids converge (Simulation code).
- <b>Real lenses checked.</b> With ray-traced relay lenses instead of ideal ones the trap still passes at every operating point (Optical design 4.3c).
- <b>The SLM's main unknown is better than assumed.</b> The vendor's data for the GAEA-2.1 give a flyback width of 3.1–3.6 µm, against the 4 µm used in all tables (SLM page 8.6a).
- <b>Tolerances are achievable.</b> Most alignment errors can be measured by the SLM and AOD themselves and absorbed into the hologram, leaving ≥ 5× margin on all but two (Alignment guide).

# 5 · What it costs, and what could go wrong

- <b>Fixed moves only.</b> One hologram and one relay-lens position per move type. Changing type takes tens of ms (new pattern) and seconds (lens stage), so a sequence should use moves of one type.
- <b>Light.</b> At the speed limit only ≈20% of the light reaches the trap at the move ends. RF amplitude feedforward keeps the depth constant, at up to 5× laser power. The unused light forms a weak stray spot near the move ends; a carrier and slit remove it if atoms sit there.
- <b>Handoff to the static traps.</b> The moving trap's ends must sit where the static traps are: in position (the end shift above), in focus (the real relay puts them 0.8–1.6 z_R off, which a lens-spacing trim fixes) and in tilt (up to 12° at the fastest setting; tolerance not decided yet).
- <b>Calibration.</b> Hologram registration within −100 to +50 µm for short moves, relay lens within −4 to +2 mm, phase scale within ±10% at the fastest setting; all have a measured-in-place procedure (Alignment guide).
- <b>Biggest open risk:</b> the SLM's flyback width along the scan direction at 912 nm (vendor data are for the other direction). It sets the efficiency limit; the bench test measures it first.

# 6 · Status and next steps

- <b>Now:</b> bench test of the setup (Test setup checklist): AODs, relay, SLM, focal-plane imaging, first the slow test move (763 µs), then the speed scan.
- <b>First measurements:</b> SLM flyback width along the scan and unmodulated light; P\* imaging; the end positions and handoff focus.
- <b>Then:</b> RF feedforward, the RF shaped for the atom, atom tests (round trips, coherence after a move).

<toggle heading="h3">
Detailed open items

- SLM: GAEA-2.1. Still needed from Holoeye: the power rating. Their binary-grating data give 3.1–3.6 µm flyback width but were taken with horizontal grating lines at an unstated wavelength, with 11.7% unmodulated light (likely their polarization).
- Measure the stroke at 912 nm across the sweep, the flyback width along the scan, and the LC director orientation (SLM page 8.6–8.7).
- Implement RF feedforward A(f); decide on the carrier + slit (SLM page 8.7).
- Real relay lenses: L3 (AC508-100-B) flat side toward the SLM; L4 Ø75 mm; -B coatings; trim the L3–L4 spacing for the handoff focus; decide the tilt tolerance for both axes; pick-off near P (Optical design 4.3c).
- On the setup, verify P\* imaging and the end shift (image both parked ends, place the static sites there).
- Modeling: true 200 µm moves with the RF shaped for the atom; atom-limited speed vs depth; atom dynamics for short moves; heating from a handoff focus trim; diagonal and 2D moves; objective field aberrations; per-tone RF calibration for the Y line.
- Waiting trap: softer than ideal (0.64–0.74 of the trap frequencies) and 0.1–0.6 µm sideways from the spot centroid, which matters for split/merge ramps.
</toggle>

# 7 · Where to read more

<table header-row="true">
<tr>
<td>Page</td>
<td>What it answers</td>
<td>Read it if you want to…</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43266e0cfd48816d963de84a323ae528" /></td>
<td>Why the AOD chirp is a lens, and how the hologram is computed</td>
<td>understand the physics from scratch</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43266e0cfd48811fa017c17773247a5c" /></td>
<td>The optical layout: lenses, drift, SLM tilt, why the relay images P*, the parallel Y line, real-lens effects</td>
<td>build or check the optics</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43266e0cfd4881dc9608c7247d0b58b1" /></td>
<td>Every speed limit in one place, and exactly how a limit is defined</td>
<td>see all the numbers and the criterion</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43066e0cfd48817babffc107048208af" /></td>
<td>The setup's AOD in detail: trap shapes, the RF shaped for the atom, heating, tolerances</td>
<td>dig into the design we are building</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43066e0cfd4881b0a056cb7882d4243f" /> · <mention url="https://app.notion.com/p/43566e0cfd4881f5b56ad6da1f820fd0" /></td>
<td>The alternative AODs (AA DTSX-400; the fast longitudinal 4100)</td>
<td>compare other AOD choices</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43266e0cfd48814eb63bec32e146c8f0" /></td>
<td>Which SLM, its pixel and fringing limits, all tolerances, stray light</td>
<td>judge the SLM risk</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43266e0cfd4881f9ac43cb4b3dc8bc7e" /></td>
<td>How these speeds compare with published transport</td>
<td>put the numbers in context</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43466e0cfd48819f9678f3220a5365ad" /> · <mention url="https://app.notion.com/p/43966e0cfd48815090e0d32771d3c256" /></td>
<td>The bench test plan and how to align it within tolerance</td>
<td>run the experiment</td>
</tr>
<tr>
<td><mention url="https://app.notion.com/p/43066e0cfd488167b175f10c608997ee" /></td>
<td>The simulator, its assumptions and validation</td>
<td>check or reuse the code</td>
</tr>
</table>

<toggle heading="h3">
How to read the numbers

- <b>True distance:</b> how far the atom actually moves (the AOD sweep plus the two end shifts). All distances and speeds use it.
- <b>Speed limit:</b> the fastest move time at which the trap stays single and ≥ 0.2 of its ideal depth at every instant, the SLM sends ≥ 20% of the light into the trap at the ends, and the hologram stays within the SLM's pixel resolution. Operating points run 10% slower.
- <b>Plain AOD:</b> the same optics and test without the hologram. Its limit does not depend on distance; its range is the AOD sweep.
- <b>Gain:</b> ratio of average speeds, SLM over plain AOD.
- <b>Design values:</b> 912 nm; AOD beam fills 80% of the aperture; 12 mm beam at the objective (w₀ = 0.70 µm, z_R = 1.66 µm); SLM flyback width 10 µm (PLUTO-2.1, assumed) and 4 µm (GAEA-2.1, design value).
- <b>Accuracy:</b> read the limits as ±10%.
</toggle>

# All pages
