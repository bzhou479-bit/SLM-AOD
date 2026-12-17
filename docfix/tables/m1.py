from mk import table
D=[("$M_{pre}$","0.25 (4:1)","0.333 (3:1)"),
("$M_{post}$ (to a 12 mm beam at the objective)","8","6"),
("NA_eff","0.418","0.418"),
("Waist $w_0$ (µm)","0.70","0.70"),
("Rayleigh range $z_R$ (µm)","1.66","1.66"),
("Full-band scan half angle at P (°)","±4.8","±3.6"),
("Drift d (mm)","72.8","97.1"),
("SLM tilt (°)","10","10"),
("Angle of incidence across the full band (°)","5.2–14.8","6.4–13.6"),
("Hologram deflection at the move ends, full band at PLUTO-2.1 limit (°)","±2.7","±2.7"),
("Hologram deflection at the move ends, full band at GAEA-2.1 limit (°)","±5.6","±4.3"),
("Chief-ray separation at P, sweep start, PLUTO-2.1 limit (mm)","9.8","17.1"),
("Chief-ray separation at P, sweep start, GAEA-2.1 limit (mm)","6.1","14.5"),
("Minimum SLM tilt, PLUTO-2.1 / GAEA-2.1 limit (°)","7.25 / 8.5","6.0 / 6.75"),
("L3 offset s, full band, PLUTO-2.1 limit (mm)","28.0","44.5"),
("L3 offset s, full band, GAEA-2.1 limit (mm)","40.6","51.1"),
("L3 offset s, true 200 µm at its limit (mm)","49.5","≈60"),
("Beam walk on the objective, full band, T2 images P* / P, PLUTO-2.1 limit (± mm)","2.4 / 29","2.2 / 29"),
("Beam walk on the objective, full band, T2 images P* / P, GAEA-2.1 limit (± mm)","5.6 / 60","5.9 / 44"),
("Full-band AOD sweep (µm)","302","302"),
("Objective focal length $f_{obj}$ (mm)","14.36","14.36")]
t1=table(["Quantity (unit)","1.5 mm beam on the SLM","2 mm beam on the SLM"],D,cellcolors={(18,1):"red_bg",(18,2):"red_bg"})
R=[("True 200 µm","1.5","either","4.75","42","200","23","0.20","trap depth"),
("True 200 µm","2","either","5.13","39","200","25","0.20","trap depth"),
("Full band","1.5","PLUTO-2.1","1.51","314","474","7.2","0.55","SLM efficiency"),
("Full band","1.5","GAEA-2.1","3.05","216","659","15","0.35","trap lost to pupil walk (splits and disappears at 211 µs)"),
("Full band","2","PLUTO-2.1","2.67","199","533","13","0.46","SLM efficiency"),
("Full band","2","GAEA-2.1","4.12","161","665","20","0.27","trap lost to pupil walk (below 160 µs)")]
t2=table(["Move","SLM beam (mm)","SLM","Average speed (m/s)","Move time (µs)","True distance (µm)","Gain over plain AOD (×)","Lowest trap depth (fraction of ideal)","Limited by"],R,hcol=False)
O=[("1.5 mm on the SLM (×8)","4.75","4.75","1.51","474","3.05","659"),
("2 mm on the SLM (×6)","5.13","5.13","2.67","533","4.12","665"),
("1.0 mm on the SLM (×12, d = 48.4 mm)","2.42","3.46","0.67","415","1.42","548")]
t3=table(["SLM beam (T2 magnification)","True 200 µm, PLUTO-2.1 (m/s)","True 200 µm, GAEA-2.1 (m/s)","Full band, PLUTO-2.1 (m/s)","Full band, PLUTO-2.1 true distance (µm)","Full band, GAEA-2.1 (m/s)","Full band, GAEA-2.1 true distance (µm)"],O,rowcolors={1:"blue_bg"})
open('m1_design.md','w').write(t1)
open('m1_res.md','w').write("<b>Key point: the AA does a true 200 µm move in about 40 µs (4.75–5.13 m/s), limited by trap depth; full-band moves reach 1.5–4.1 m/s over 474–665 µm.</b> Practical limits on the 3D criterion (2026-12-16):\n\n"+t2)
open('m1_opt.md','w').write("<b>Key point: the 2 mm SLM beam is the best option for every move.</b>\n\n"+t3+"\n\nLimited by: 1.5 and 2 mm, trap depth (200 µm) and SLM efficiency (PLUTO-2.1) or trap (GAEA-2.1) on the full band; 1.0 mm, efficiency (PLUTO-2.1) or trap depth (GAEA-2.1) for 200 µm and efficiency on the full band.")
