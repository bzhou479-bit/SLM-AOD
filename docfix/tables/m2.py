from mk import table
out={}
R=[("True 200 µm","1.5","either","2.51","80","200","22","0.20","trap depth"),
("True 200 µm","2","either","1.87","107","200","17","0.23","trap splits"),
("Full band","1.5","PLUTO-2.1","0.80","896","720","7.1","0.61","SLM efficiency"),
("Full band","1.5","GAEA-2.1","1.64","546","898","15","0.46","SLM efficiency"),
("Full band","2","PLUTO-2.1","1.44","542","778","13","0.45","SLM efficiency"),
("Full band","2","GAEA-2.1","2.96","346","1024","26","0.32","SLM efficiency"),
("Setup (20°), full band","2","PLUTO-2.1","1.42","542","772","13","0.44","SLM efficiency"),
("Setup (20°), full band","2","GAEA-2.1","2.84","352","998","25","0.32","SLM efficiency"),
("Setup (20°), full band, designed RF (below)","2","PLUTO-2.1","1.55","505","781","14","0.42","SLM efficiency"),
("Setup (20°), full band, designed RF (below)","2","GAEA-2.1","3.30","309","1022","29","0.28","SLM efficiency"),
("Setup (20°), true 200 µm","2","either","1.85","108","200","16","0.23","trap splits")]
out['res']=("<b>Key point: full-band moves are limited by the SLM efficiency at the move ends (the trap stays single); true 200 µm moves by the trap. The setup reaches 2.84 m/s (3.30 m/s with the designed RF) on the GAEA-2.1.</b> Practical limits, 3D criterion, SLM at 15° unless noted. Lowest trap depth: its inverse is the extra power needed to keep the full depth.\n\n"+
 table(["Move","SLM beam (mm)","SLM","Average speed (m/s)","Move time (µs)","True distance (µm)","Gain over plain AOD (×)","Lowest trap depth (fraction of ideal)","Limited by"],R,hcol=False,rowcolors={i:"blue_bg" for i in range(6,11)})+
 "\n\nSetup L3 offset s: 15.9 mm (PLUTO-2.1 full band), 25.2 mm (GAEA-2.1 full band), ≈18 mm (true 200 µm).")
S=[("Plain AOD, 4000 / 4500","splits","1.00","557","—","—"),
("Plain AOD, 4930–7000","single","0","557","≤ 0.113","—"),
("450","single","0.35","842","1.9","401"),
("400 (also with the 15 mm AOD clip)","single","0.38–0.40","904","2.3","490"),
("350 (also with the clip)","single","0.41–0.42","1002","2.9","629"),
("335 (2 µm pupil grid)","single","0.42","1048","3.1","689"),
("320 (2 µm pupil grid)","single","0.42","1093","3.4","761"),
("310 (2 µm pupil grid)","single","0.41","1133","3.7","818"),
("below ≈310","beyond GAEA-2.1 Nyquist (840 rad/mm)","—","—","—","—")]
out['split']=("<b>Key point: with the hologram the setup trap never splits before the SLM's own pixel limit (≈310 µs, 3.7 m/s); the efficiency rule stops it earlier (352 µs GAEA-2.1, 542 µs PLUTO-2.1).</b> Setup move (20°, 2 mm, full band):\n\n"+
 table(["Move time (µs)","Trap","Largest secondary maximum (fraction of main)","True distance (µm)","Average speed (m/s)","Largest hologram slope (rad/mm)"],S))
M=[("Deviation of the atom path from min-jerk (µm)","18","0.01","41","0.04"),
("Peak speed / average speed (ratio)","2.06","1.875","2.24","1.876"),
("Peak atom acceleration (10⁴ m/s²)","1.38","1.20","4.69","3.40"),
("Largest hologram slope (rad/mm)","263","243","520","441"),
("Lowest SLM efficiency (fraction)","0.27","0.31","0.29","0.375"),
("True distance (µm)","752","738","939","883")]
out['mj']=("<b>Key point: the designed RF makes the atom path min-jerk to 0.01–0.04 µm and raises the lowest SLM efficiency, so the move can be faster.</b>\n\n"+
 table(["Setup, full band","596 µs (PLUTO-2.1 + 10%), min-jerk RF","596 µs, designed RF","387 µs (GAEA-2.1 + 10%), min-jerk RF","387 µs, designed RF"],M))
L=[("PLUTO-2.1 (ΔX = 10 µm)","Min-jerk","542","772","1.42","—","—"),
("PLUTO-2.1 (ΔX = 10 µm)","Designed (+9%)","505","781","1.55","0.34","0.42"),
("GAEA-2.1 (ΔX = 4 µm)","Min-jerk","352","998","2.84","—","—"),
("GAEA-2.1 (ΔX = 4 µm)","Designed (+16%)","309","1022","3.30","0.48 (close to split)","0.28")]
out['dlim']=("<b>Key point: the designed RF is 9% (PLUTO-2.1) to 16% (GAEA-2.1) faster.</b> Speed limits, hologram rebuilt per move time:\n\n"+
 table(["SLM","RF","Move time at the limit (µs)","True distance (µm)","Average speed (m/s)","Largest side lobe at the limit (fraction of main)","Lowest peak at the limit (fraction of ideal)"],L,rowcolors={1:"blue_bg",3:"blue_bg"})+
 "\n\nOperating points (1.1 × the limit, designed RF):\n\n"+
 table(["SLM","Move time (µs)","True distance (µm)","Average speed (m/s)","L3 offset s (mm)","Largest side lobe (fraction of main)","Lowest peak (fraction of ideal)"],
 [("PLUTO-2.1","556","755","1.36","14.5","0.31","0.45"),("GAEA-2.1","340","955","2.81","23.2","0.44","0.30")]))
T=[("L3 position Δs (mm)","−8 to +4","−4 to +2"),("Hologram registration (µm)","±200†","±200†"),("SLM drift d (mm)","±4†","±2")]
out['tol']=("<b>Key point: same windows as with the min-jerk RF, although the move is 12% faster.</b> 8.5 method: one error at a time; pass = side lobe below 0.5 and peak ≥ 0.2 of ideal. † = still passes at the largest error scanned.\n\n"+
 table(["Error (unit)","PLUTO-2.1, 556 µs (s₀ = 14.5 mm)","GAEA-2.1, 340 µs (s₀ = 23.2 mm)"],T,cellcolors={(0,2):"red_bg",(2,2):"red_bg"})+
 "\n\nAt the edges: PLUTO-2.1 L3 depth 0.23 / 0.39 at −8 / +4 mm (fails at −16 / +8); GAEA-2.1 fails at −8 / +4 mm by depth (0.05 / 0.18). Registration ±200 µm: side lobe ≤ 0.34, depth ≥ 0.41 (PLUTO-2.1); ≤ 0.47, ≥ 0.28 (GAEA-2.1). Drift: PLUTO-2.1 side lobe 0.49 at +4 mm; GAEA-2.1 splits at −4 / +4 mm (0.87 / 0.62).")
H=[("556","designed","≤ 27","0.32","≤ 84 at 0.5–1 mK (resonant near 0.5 mK), ≤ 13 above 1 mK","0.34"),
("556","min-jerk","≤ 25","0.34","≤ 24","0.34"),
("340","designed","105 / 59 / 87 at 2 / 2.5 / 3 mK","1.64","—","2.34"),
("340","min-jerk","—","2.74","—","2.34")]
out['heat']=("<b>Key point: at the PLUTO-2.1 point the atom heats by at most 27 µK; at the GAEA-2.1 point a cold atom is lost in traps up to 1.64 mK, so the atom, not the trap, limits the speed.</b> Classical Cs from rest; AOD acceleration from the designed f(t); worst over depth on a 0.02 mK grid.\n\n"+
 table(["Move time (µs)","RF","No AOD clip: heating at 0.5–3 mK (µK)","No AOD clip: atom lost in traps up to (mK)","Hard 15 mm AOD aperture: heating (µK)","Hard 15 mm AOD aperture: atom lost in traps up to (mK)"],H,hcol=False,cellcolors={(2,3):"red_bg",(3,3):"red_bg",(2,5):"red_bg",(3,5):"red_bg"}))
Y=[("500","lost","6.5","26","43 (lost ≤ 0.5 mK)","—","—","—","—"),
("694","6.1","7.2","6.9","14","1.5","0.1","0.0","3.3"),
("763","4.3","1.0","1.5","8.8","0.1","0.0","0.0","0.5"),
("800","—","—","—","—","0.1","0.0","0.0","0.4"),
("900","2.9","0.3","0.1","2.9","0.1","0.0","0.0","0.1"),
("1000","0.2","0.1","0.0","0.8","0.0","0.0","0.0","0.0"),
("1200","0.0","0.0","0.0","0.1","—","—","—","—")]
out['dyn']=("<b>Key point: from 763 µs up the atom picks up less than 9 µK (less than 1 µK with the AOD clip); at 500 µs it is lost in traps of 0.5 mK or less.</b> Energy left after the move, in µK, at waiting depth $U_w$ = 0.5 / 1 / 2 mK, and the worst over 0.5–2 mK (it is resonant in $U_w$, so design against the worst):\n\n"+
 table(["Move time (µs)","No clip, 0.5 mK (µK)","No clip, 1 mK (µK)","No clip, 2 mK (µK)","No clip, worst (µK)","15 mm AOD clip, 0.5 mK (µK)","Clip, 1 mK (µK)","Clip, 2 mK (µK)","Clip, worst (µK)"],Y))
O=[("12 mm AOD beam, 1.5 mm on SLM (baseline)","2.51","0.80","720","1.64","898","0.113","511","depth / efficiency"),
("12 mm AOD beam, 2 mm on SLM (setup)","1.87","1.44","778","2.96","1024","0.113","511","split / efficiency"),
("12 mm AOD beam, 1.0 mm on SLM (×12)","2.52 (PLUTO-2.1), 2.70 (GAEA-2.1)","0.35","663","0.71","774","0.113","511","efficiency or depth / efficiency"),
("9 mm AOD beam (60% fill)","3.64","1.07","583","2.21","767","0.151","383","depth / efficiency"),
("6 mm AOD beam (40% fill)","4.70","1.61","445","2.98","598","0.226","255","depth / efficiency (PLUTO-2.1), trap lost to pupil walk (GAEA-2.1, 201 µs)")]
out['opt']=("<b>Key point: a smaller AOD beam is the only big lever for short moves (up to 4.70 m/s), at the cost of spots and range.</b>\n\n"+
 table(["Option","True 200 µm (m/s)","Full band, PLUTO-2.1 (m/s)","Full band, PLUTO-2.1 true distance (µm)","Full band, GAEA-2.1 (m/s)","Full band, GAEA-2.1 true distance (µm)","Plain AOD (m/s)","Spots (count)","Limited by (200 µm / full band)"],O,rowcolors={1:"blue_bg"}))
P=[("Beam at the AOD, 80% fill (mm)","12","12"),("$M_{pre}$","0.125 (8:1)","0.167 (6:1)"),("$M_{post}$","8","6"),
("NA_eff","0.418","0.418"),("Waist $w_0$ (µm)","0.70","0.70"),("Rayleigh range $z_R$ (µm)","1.66","1.66"),
("Full-band scan half angle at P (°)","±8.9","±6.7"),("Drift d (mm)","39.2","52.5"),("SLM tilt (°)","15","15 (20 in the setup)"),
("Angle of incidence across the band (°)","6.1–23.9","8.3–21.7 (13.3–26.7 at 20°)"),("Full-band AOD sweep (µm)","557","557"),
("End deflection, full band at PLUTO-2.1 limit (°)","±2.5 (896 µs)","±2.5 (setup, 542 µs)"),("End deflection, full band at GAEA-2.1 limit (°)","±5.3 (546 µs)","±5.2 (setup, 352 µs)"),
("Separation at P at the sweep start, PLUTO-2.1 / GAEA-2.1 limit (mm)","6.6 / 4.8","22.1 / 19.7 at 20°"),("Minimum SLM tilt, PLUTO-2.1 / GAEA-2.1 limit (°)","12.0 / 13.25","9.75 / 11.0"),
("L3 offset s, PLUTO-2.1 / GAEA-2.1 limit (mm)","9.6 / 16.3","15.9 / 25.3"),("Walk on the objective, T2 at P* / at P, PLUTO-2.1 limit (± mm)","1.8 / 17","1.9 / 17"),("Walk on the objective, T2 at P* / at P, GAEA-2.1 limit (± mm)","3.5 / 36","3.5 / 35")]
out['par']=table(["Quantity (unit)","1.5 mm SLM beam","2 mm SLM beam (setup)"],P)
import json
for k,v in out.items():
    open('m2_%s.md'%k,'w').write(v)
    print(k,len(v))
