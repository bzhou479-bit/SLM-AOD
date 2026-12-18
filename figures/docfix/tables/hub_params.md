# 3 · The setup: design parameters

<i>The setup being built: G&H AODF 4085, 2 mm beam on the SLM, SLM at 20°, 912 nm. The alternatives (AA DTSX-400, 1.5 mm SLM beam, AODF 4100) are on the model pages.</i>

### Trap and objective

- Wavelength: 912 nm
- Objective: f = 14.36 mm, 20 mm entrance pupil
- Beam at the objective: 12 mm (1/e² diameter), NA\_eff = 0.418
- Trap: w₀ = 0.70 µm, z\_R = 1.66 µm
- Field needed at the atoms: ≈ Ø1.1 mm (±0.51 mm along the move, ±0.16 mm for the Y line)
- Power: 0.62 mW per mK per trap at the atoms

### AODs

- AOD X (moving): G&H AODF 4085, TeO₂ shear mode, 15 mm aperture, v\_a = 705 m/s (confirm on the datasheet)
- Beam in AOD X: 12 mm (80% fill); acoustic transit across the beam 17.0 µs
- RF band used: 55–85 MHz (30 MHz); scan 38.8 mrad; AOD sweep at the atoms 557 µm
- AOD Y (static tones): 60 mm after AOD X (30 mm recommended); line pitch 10 µm at the atoms (0.539 MHz)

### T1 and drift

- T1: AC508-300-B + AC254-050-B, M\_pre = 1/6 (2 mm beam on the SLM)
- Full-band scan at the pivot P: ±116 mrad
- Drift P → SLM: d = 52.5 mm

### SLM

- Panel: GAEA-2.1 (3.74 µm pixels, 15.56 × 9.22 mm); fallback PLUTO-2.1 (8 µm, 15.36 × 8.64 mm)
- Tilt: 20° in the scan plane; angle of incidence 13.3–26.7° across the band
- Beam footprint along the scan: 15.19 mm (margin to the panel edge 0.17 mm GAEA / 0.07 mm PLUTO); chirp region 13.1 mm
- Flyback width ΔX: 4 µm GAEA (design value; vendor data 3.1–3.6 µm), 10 µm PLUTO (assumed)
- Pixel Nyquist slope: 840 rad/mm (GAEA), 393 rad/mm (PLUTO)

### T2 relay (×6)

- Images the virtual pivot P\* (a distance s from P toward the SLM) onto the objective back aperture
- L3: AC508-100-B, flat side (R = −280.6 mm) toward the SLM, on a 25 mm motorized stage; front vertex at 39.1 mm + s from the SLM; covers s ≈ 8–33 mm
- L4: f = 600 mm, Ø75 mm, moved with L3 by the same amount to keep T2 afocal (≈0.3 mm accuracy)
- Handoff focus trim: shorten the L3–L4 spacing by 2.3 / 2.6 / 4.1 mm (test move / PLUTO / GAEA point), 0.345 z\_R per mm
- Y field lens (optional): Y-only cylinder, F ≈ 580 mm (stock 600 mm), ≥ 45 mm clear in x, 5–10 mm off the L3–L4 focus; 31–33 rows usable
- Coatings: -B (650–1050 nm) on T1 and T2

### Moves (full band)

- Test move: 763 µs, 696 µm true distance, s = 11.2 mm
- PLUTO-2.1 operating point: 596 µs, 750 µm, s = 14.4 mm (RF shaped for the atom: 556 µs, 755 µm, s = 14.5 mm)
- GAEA-2.1 operating point: 387 µs, 937 µm, s = 22.8 mm (RF shaped for the atom: 340 µs, 955 µm, s = 23.2 mm)
- Operating points run 10% slower than the speed limit (section 4)

### Pass/fail test, at every instant of the move

- Trap single: no second maximum ≥ 50% of the main behind a ≥ 1% dip
- Trap depth ≥ 0.2 of ideal (made up with ≤ 5× laser power)
- SLM first-order efficiency at the move ends ≥ 0.2 (RF amplitude feedforward)
- Hologram slope ≤ π/p (pixel Nyquist)
- Plain AOD on the same test: splits at a 2.59 z\_R line-focus offset
