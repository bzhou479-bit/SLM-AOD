from mk import table
import json
sep=[("AA, 1.5 mm, 10°","PLUTO-2.1","±2.7","7.25","5.75","9.8","13.1"),
("AA, 1.5 mm, 10°","GAEA-2.1","±5.6","8.5","5.75","6.1","13.1"),
("AA, 2 mm, 10°","PLUTO-2.1","±2.7","6.0","4.75","17.1","21.6"),
("AA, 2 mm, 10°","GAEA-2.1","±4.3","6.75","4.75","14.5","21.6"),
("G&H, 1.5 mm, 15°","PLUTO-2.1","±2.5","12.0","10.75","6.6","8.4"),
("G&H, 1.5 mm, 15°","GAEA-2.1","±5.3","13.25","10.75","4.8","8.4"),
("G&H, 2 mm, 15°","PLUTO-2.1","±2.6","9.75","8.5","12.9","15.3"),
("G&H, 2 mm, 15°","GAEA-2.1","±5.5","11.25","8.5","10.3","15.3"),
("Setup: G&H, 2 mm, 20°","PLUTO-2.1","±2.5","9.75","8.5","22.1","24.4"),
("Setup: G&H, 2 mm, 20°","GAEA-2.1","±5.2","11.0","8.5","19.7","24.4")]
t1=table(["Design (SLM beam, tilt used)","SLM limit","Deflection at the move ends (°)","Minimum tilt for 3w separation, with deflection (°)","Minimum tilt, without deflection (°)","Separation at P at the tilt used, with deflection (mm)","Separation, without deflection (mm)"],sep,rowcolors={8:"blue_bg",9:"blue_bg"})
walk=[("AA, 1.5 mm, 10°","PLUTO-2.1","314","29","2.4","28.0"),
("AA, 1.5 mm, 10°","GAEA-2.1","216","60","5.6","40.6"),
("AA, 2 mm, 10°","PLUTO-2.1","199","29","2.2","44.5"),
("AA, 2 mm, 10°","GAEA-2.1","161","44","5.9","51.1"),
("G&H, 1.5 mm, 15°","PLUTO-2.1","896","17","1.8","9.6"),
("G&H, 1.5 mm, 15°","GAEA-2.1","546","36","3.5","16.3"),
("G&H, 2 mm, 15°","PLUTO-2.1","542","16","1.6","16.0"),
("G&H, 2 mm, 15°","GAEA-2.1","346","35","3.1","25.8"),
("Setup: G&H, 2 mm, 20°","PLUTO-2.1","542","17","1.9","15.9"),
("Setup: G&H, 2 mm, 20°","GAEA-2.1","352","35","3.5","25.3")]
t2=table(["Design (SLM beam, tilt used)","SLM limit","Move time (µs)","Walk on back aperture, T2 images P (± mm)","Walk, T2 images P* (± mm)","L3 offset s for P* (mm)"],walk,rowcolors={8:"blue_bg",9:"blue_bg"},cellcolors={(1,4):"red_bg",(3,4):"red_bg"})
new43a=("<b>Key point: every tilt in use (10°, 15°, 20°) still separates the incident and reflected beams by 3w, even at the GAEA-2.1 limits.</b> Full-band moves at the practical limits (3D criterion):\n\n"+t1+
"\n\n<b>Key point: imaging P* instead of P cuts the pupil walk about 10×. Only the AA designs at the GAEA-2.1 limit still walk past the 4 mm pupil margin (red); that is what sets their limit.</b>\n\n"+t2)
rows=[("340 µs, GAEA-2.1","0","0","0.33","0.43","0"),("340 µs, GAEA-2.1","60","3.2","0.30","0.37","13"),("340 µs, GAEA-2.1","100","5.4","0.24","0.28","22"),("340 µs, GAEA-2.1","140","7.6","0.17","0.17","32"),("340 µs, GAEA-2.1","200","10.8","0.05","0.05","49"),
("556 µs, PLUTO-2.1","0","0","0.48","0.55","0"),("556 µs, PLUTO-2.1","60","1.9","0.47","0.53","8"),("556 µs, PLUTO-2.1","100","3.2","0.44","0.49","13"),("556 µs, PLUTO-2.1","140","4.5","0.40","0.43","18"),("556 µs, PLUTO-2.1","200","6.4","0.31","0.32","27"),
("763 µs, test move","0","0","0.58","0.62","0"),("763 µs, test move","60","1.4","0.57","0.61","6"),("763 µs, test move","100","2.4","0.56","0.59","10"),("763 µs, test move","140","3.3","0.53","0.55","13"),("763 µs, test move","200","4.8","0.47","0.48","19")]
cc={}
for i,r in enumerate(rows):
    if float(r[3])<0.2: cc[(i,3)]="red_bg"
    if float(r[5])>10: cc[(i,5)]="red_bg"
t3=table(["Operating point","Row position y₀ (µm)","Offset Dy on the back aperture (mm)","Lowest depth during the move (fraction of ideal)","Depth while waiting (fraction of ideal)","Trap-axis tilt (°)"],rows,cellcolors=cc)
new43b1=("<b>Key point: rows far from the center lose depth and tilt; at 340 µs a row 140 µm off-center keeps only 0.17 of the ideal depth and is tilted 32°.</b> No field lens; red = fails the 3D criterion (depth) or tilt above 10°.\n\n"+t3)
cnt=[("None","—","340 µs, GAEA-2.1","25 (depth, ±120 µm)","9"),("None","—","556 µs, PLUTO-2.1","31 (panel)","15"),("None","—","763 µs, test move","31 (panel)","21"),
("T2, s_d = 18.85 mm (recommended)","582","340 µs, GAEA-2.1","33 (panel)","33 (all ≤ 7.4°)"),("T2, s_d = 18.85 mm (recommended)","582","556 µs, PLUTO-2.1","31 (panel)","31 (all ≤ 6.8°)"),("T2, s_d = 18.85 mm (recommended)","582","763 µs, test move","31 (panel)","27"),
("T1, s_d = 18.85 mm","146","340 µs, GAEA-2.1","51","45"),("T1, s_d = 18.85 mm","146","556 µs, PLUTO-2.1","47","45"),("T1, s_d = 18.85 mm","146","763 µs, test move","47","27"),
("T2, matched to this point (s_d = s)","464","340 µs, GAEA-2.1","33","—"),("T2, matched to this point (s_d = s)","779","556 µs, PLUTO-2.1","31","—"),("T2, matched to this point (s_d = s)","1049","763 µs, test move","31","—"),
("T1, matched to this point (s_d = s)","116","340 µs, GAEA-2.1","55 (AOD band)","—"),("T1, matched to this point (s_d = s)","195","556 µs, PLUTO-2.1","41","—"),("T1, matched to this point (s_d = s)","262","763 µs, test move","39","—")]
t4=table(["Field lens","Focal length F (mm)","Operating point","Rows that pass the 3D criterion (count; limit)","Rows with tilt ≤ 10° (count)"],cnt,rowcolors={3:"blue_bg",4:"blue_bg",5:"blue_bg"})
new43b2=("<b>Key point: a T2 field lens of ≈580 mm makes the line panel-limited (31–33 rows) at every operating point; the T1 version gives 47–51 rows.</b> Symmetric rows at 10 µm pitch. Without a lens, rows at ≥ 90% of the center depth: 13 / 21 / 29 at 340 / 556 / 763 µs.\n\n"+t4)
json.dump({"a":new43a,"b1":new43b1,"b2":new43b2},open("opt.json","w"),ensure_ascii=False)
print(len(new43a),len(new43b1),len(new43b2))
