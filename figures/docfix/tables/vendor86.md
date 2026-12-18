### 8.6a Vendor data for the GAEA-2.1 (2026-12-18)

Holoeye has no flyback-width data. They supplied the zeroth-order efficiency of 0/g binary gratings with periods 4, 6, 8, 16 and 32 pixels (horizontal grating lines) vs gray level g. Fitted with the pixel model of 8.6: the binary pixel pattern's phase smoothed by a Gaussian LC kernel, plus light the SLM does not modulate, plus a cubic gray-to-phase curve, all five curves at once. The flyback width follows from the same kernel applied to a blazed grating. Code: GitHub <code>vendor/digitize.py</code>, <code>fitbin.py</code>, <code>dx.py</code>, <code>lim3d/vendor_rows.py</code>.

<b>Key point: the GAEA-2.1's flyback width is 3.1–3.6 µm (0.83–0.96 pixels), slightly below the 4 µm design value. The design tables keep 4 µm (conservative); with the vendor value the efficiency-limited GAEA-2.1 moves get 7–19% faster. AA and 6 mm-beam G&H rows do not change: with the GAEA-2.1 they are limited by the trap (pupil walk), not the efficiency.</b>

<image source="file-upload://43966e0c-fd48-8195-8f6d-00b2c0152931">Left: vendor curves (dots) and the fit (lines). Right: first-order efficiency of a blazed grating implied by the fit, against the 4 µm design value (and the PLUTO-2.1 curves for reference; this data is for the GAEA-2.1).</image>

<table header-row="true" header-column="true">
<tr>
<td>Fit quantity (unit)</td>
<td>Value</td>
</tr>
<tr>
<td>LC crosstalk kernel σ (pixels)</td>
<td>0.297 ± 0.001</td>
</tr>
<tr>
<td>Same in µm on the GAEA-2.1</td>
<td>1.11</td>
</tr>
<tr>
<td>Flyback width ΔX, equivalent at large periods (µm)</td>
<td>3.1</td>
</tr>
<tr>
<td>Flyback width ΔX, matched at 2–4 px periods (µm)</td>
<td>3.4–3.6</td>
</tr>
<tr>
<td>Unmodulated light (fraction of power)</td>
<td>0.117 ± 0.001</td>
</tr>
<tr>
<td>Gray level for π / 2π</td>
<td>107 / 216</td>
</tr>
<tr>
<td>Phase at gray 255 (π)</td>
<td>2.28</td>
</tr>
<tr>
<td>Fit residual, all five curves (% rms)</td>
<td>1.3</td>
</tr>
</table>

GAEA-2.1 full-band limits (min-jerk RF, footprint-averaged endpoint efficiency ≥ 0.2 with the LC walk-off; true atom distance). The 3D trap stays single down to the pixel Nyquist limit on all these designs (Model 2), so the efficiency sets the limit:

<table header-row="true" header-column="true">
<tr>
<td>Full-band move</td>
<td>Limit at ΔX = 4 µm, design value (µs)</td>
<td>Speed at 4 µm (m/s)</td>
<td>Limit at ΔX = 3.6 µm (µs)</td>
<td>True distance at 3.6 µm (µm)</td>
<td>Speed at 3.6 µm (m/s)</td>
<td>Limit at ΔX = 3.1 µm (µs)</td>
<td>Speed at 3.1 µm (m/s)</td>
<td>Pixel Nyquist limit (µs)</td>
</tr>
<tr color="blue_bg">
<td>Setup: G&H, 2 mm, 20°</td>
<td>352</td>
<td>2.84</td>
<td>339</td>
<td>1031</td>
<td>3.04</td>
<td>324</td>
<td>3.34</td>
<td>307</td>
</tr>
<tr>
<td>G&H, 2 mm, 15°</td>
<td>346</td>
<td>2.96</td>
<td>333</td>
<td>1062</td>
<td>3.19</td>
<td>317</td>
<td>3.52</td>
<td>310</td>
</tr>
<tr>
<td>G&H, 1.5 mm, 15°</td>
<td>546</td>
<td>1.64</td>
<td>523</td>
<td>925</td>
<td>1.77</td>
<td>494</td>
<td>1.95</td>
<td>472</td>
</tr>
<tr>
<td>G&H 9 mm AOD beam, 1.5 mm</td>
<td>347</td>
<td>2.21</td>
<td>334</td>
<td>796</td>
<td>2.38</td>
<td>318</td>
<td>2.64</td>
<td>310</td>
</tr>
</table>

With the RF designed for a min-jerk atom the setup's GAEA-2.1 limit was 309 µs at 4 µm, with the side lobe already at 0.48. With a smaller flyback width the trap, not the efficiency, is expected to set that limit just below 309 µs; not recomputed. At the GAEA-2.1 operating point the atom (≈1.7 mK needed at 340 µs), not the SLM, is the limit anyway.

Caveats:

- <b>Grating orientation.</b> Horizontal lines mean the phase steps run along y. The transport hologram's resets run across the scan (steps along x), and LC crosstalk is anisotropic. Ask for, or measure, vertical lines (checklist 1.5).
- <b>Wavelength.</b> Not stated. 2.28π at gray 255 is consistent with the 2.4π datasheet stroke at 1064 nm. At 912 nm the 2π swing needs less voltage, so the crosstalk should be the same or slightly smaller.
- <b>Unmodulated light 11.7%.</b> The floor is the same at every period and fits better as light adding in power than in amplitude (1.29% vs 1.40% rms), which points to polarization about 20° off the LC director in the vendor's setup, not to crosstalk. If our panel showed it too, the zeroth-order ghost would be 6× over the 2% no-carrier rule (8.3, checklist 1.1). Set the polarization by the unmodulated-light null (Alignment guide, technique E) and expect the 1% level.
- <b>Phase response.</b> 2π at gray 216, and not linear (cubic fit): calibrate the phase scale per position in place (Alignment guide, technique D).
