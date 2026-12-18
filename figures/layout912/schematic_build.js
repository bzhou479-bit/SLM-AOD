// Minimal schematic of the 912 nm SLM-AOD tweezer beam path, reflective SLM (folded), not to scale.
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.env.SK + "/scripts/apply_theme.js");

const THEME = {
  name: "SLM-AOD schematic", headFontFace: "Calibri", bodyFontFace: "Calibri",
  colors: { dk1: "1F2937", lt1: "FFFFFF", dk2: "6B7280", lt2: "F3F4F6",
    accent1: "EE9A94", accent2: "D9534F", accent3: "D6E6F6", accent4: "4F6FA8", accent5: "F6CBA6", accent6: "B9772F",
    hlink: "2563EB", folHlink: "7C3AED" },
};
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.theme = { headFontFace: "Calibri", bodyFontFace: "Calibri" };
pres.title = "Tweezer beam path, schematic";
const C = pres.SchemeColor;
pres.defineSlideMaster({ title: "FIGURE", background: { color: C.background1 }, objects: [
  { placeholder: { options: { name: "title", type: "title", x: 0.5, y: 0.35, w: 12.3, h: 0.6, fontSize: 30, bold: true,
      color: C.text1, margin: 0, valign: "top", align: "left" }, text: "" } },
  { placeholder: { options: { name: "body", type: "body", x: 0.5, y: 0.98, w: 12.3, h: 0.4, fontSize: 15,
      color: C.text2, margin: 0, valign: "top", align: "left" }, text: "" } } ] });
const s = pres.addSlide({ masterName: "FIGURE" });
s.addText("Tweezer beam path, 912 nm", { placeholder: "title" });
s.addText("Schematic, not to scale.", { placeholder: "body" });

// ---------- geometry ----------
const YB = 5.5, YT = 2.75, A = 40 * Math.PI / 180;        // bottom row, top row, reflection angle 2β
const SLM = [10.2, YB];
const diag = t => [SLM[0] - t * Math.cos(A), SLM[1] - t * Math.sin(A)]; // along the reflected beam
const LD = (YB - YT) / Math.sin(A);                        // SLM -> fold mirror
const M1 = diag(LD), L3 = diag(0.95), F2 = diag(1.75);
const X = { inp: 0.75, aodx: 1.85, aody: 2.55, L1: 3.75, F1: 4.95, L2: 5.75, P: 8.55, Ps: 8.95, L4: 4.4, OBJ: 1.75, AT: 0.95 };

// ---------- beam: quads along the path, half-widths at the nodes ----------
const HW = 0.3, hw = 0.06;
const lenF2M1 = LD - 1.75, lenM1L4 = M1[0] - X.L4, wM1 = HW * lenF2M1 / (lenF2M1 + lenM1L4);
const path = [[[X.inp + 0.14, YB], HW], [[X.L1, YB], HW], [[X.F1, YB], 0.012], [[X.L2, YB], hw], [SLM, hw],
              [L3, hw], [F2, 0.012], [M1, wM1], [[X.L4, YT], HW], [[X.OBJ, YT], HW], [[X.AT, YT], 0.01]];
// surfaces where the beam folds: the beam ends exactly on them (no corner wedges)
const surf = new Map([[SLM, [Math.sin(20 * Math.PI / 180), -Math.cos(20 * Math.PI / 180)]],
                      [M1, [Math.cos(20 * Math.PI / 180), Math.sin(20 * Math.PI / 180)]]]);
const cr = (a, b) => a[0] * b[1] - a[1] * b[0];
function ends(p, w, d, n, sg) {      // corner on the +n (sg=1) or -n side at node p
  const m = surf.get(p);
  if (!m) return [p[0] + sg * n[0] * w, p[1] + sg * n[1] * w];
  const t = sg * w * cr(n, d) / cr(m, d);
  return [p[0] + t * m[0], p[1] + t * m[1]];
}
function quad(p1, w1, p2, w2) {
  const dx = p2[0] - p1[0], dy = p2[1] - p1[1], L = Math.hypot(dx, dy), d = [dx / L, dy / L], n = [-d[1], d[0]];
  const pts = [ends(p1, w1, d, n, 1), ends(p2, w2, d, n, 1), ends(p2, w2, d, n, -1), ends(p1, w1, d, n, -1)];
  const x0 = Math.min(...pts.map(p => p[0])), y0 = Math.min(...pts.map(p => p[1]));
  const W = Math.max(...pts.map(p => p[0])) - x0, H = Math.max(...pts.map(p => p[1])) - y0;
  const points = pts.map(p => ({ x: p[0] - x0, y: p[1] - y0 })); points.push({ close: true });
  s.addShape(pres.shapes.CUSTOM_GEOMETRY, { x: x0, y: y0, w: Math.max(W, 0.01), h: Math.max(H, 0.01), points,
    fill: { color: C.accent1 }, line: { type: "none" }, objectName: "beam" });
}
for (let i = 0; i < path.length - 1; i++) quad(path[i][0], path[i][1], path[i + 1][0], path[i + 1][1]);

// ---------- helpers ----------
function line(x1, y1, x2, y2, o) {
  s.addShape(pres.shapes.LINE, Object.assign({ x: Math.min(x1, x2), y: Math.min(y1, y2), w: Math.abs(x2 - x1),
    h: Math.abs(y2 - y1), flipV: (x2 - x1) * (y2 - y1) < 0 }, o));
}
function text(runs, o) {
  s.addText(runs, Object.assign({ margin: 0, isTextBox: true, fontSize: 13, color: C.text1 }, o));
}
const name = (n, d) => [{ text: n, options: { bold: true, breakLine: !!d } }].concat(d ? [{ text: d, options: { color: C.text2 } }] : []);
const lens = (c, hh, rot, nm) => s.addShape(pres.shapes.OVAL, { x: c[0] - 0.07, y: c[1] - hh, w: 0.14, h: 2 * hh,
  rotate: rot, fill: { color: C.accent3 }, line: { color: C.accent4, width: 1 }, objectName: nm });

// ---------- components ----------
s.addShape(pres.shapes.RECTANGLE, { x: X.inp - 0.14, y: YB - 0.18, w: 0.28, h: 0.36, fill: { color: C.text2 },
  line: { type: "none" }, objectName: "input" });
for (const [k, n] of [["aodx", "X"], ["aody", "Y"]]) {
  s.addShape(pres.shapes.RECTANGLE, { x: X[k] - 0.2, y: YB - 0.45, w: 0.4, h: 0.9, fill: { color: C.accent5 },
    line: { color: C.accent6, width: 1 }, objectName: "AOD " + n });
  text(n, { x: X[k] - 0.2, y: YB - 0.45, w: 0.4, h: 0.9, align: "center", valign: "middle", bold: true, color: C.accent6 });
}
lens([X.L1, YB], 0.42, 0, "L1"); lens([X.L2, YB], 0.2, 0, "L2");
lens(L3, 0.28, 40, "L3"); lens([X.L4, YT], 0.42, 0, "L4");
// SLM: surface normal bisects the incoming and reflected beams (tilt 20°)
s.addShape(pres.shapes.RECTANGLE, { x: SLM[0] + 0.066 - 0.07, y: SLM[1] + 0.024 - 0.55, w: 0.14, h: 1.1, rotate: 20,
  fill: { color: C.accent4 }, line: { type: "none" }, objectName: "SLM" });
// fold mirror
s.addShape(pres.shapes.RECTANGLE, { x: M1[0] + 0.017 - 0.4, y: M1[1] - 0.047 - 0.05, w: 0.8, h: 0.1, rotate: 20,
  fill: { color: C.text2 }, line: { type: "none" }, objectName: "fold mirror" });
s.addShape(pres.shapes.RECTANGLE, { x: X.OBJ - 0.14, y: YT - 0.5, w: 0.28, h: 1.0, fill: { color: C.text1 },
  line: { type: "none" }, objectName: "objective" });
line(X.AT, YT - 0.3, X.AT, YT + 0.3, { line: { color: C.text1, width: 1, dashType: "sysDot" } });
for (const [x, n] of [[X.P, "P"], [X.Ps, "P*"]]) {
  line(x, YB - 0.3, x, YB + 0.3, { line: { color: C.text2, width: 0.75, dashType: "dash" } });
  text(n, { x: x - 0.25, y: YB + 0.32, w: 0.5, h: 0.26, align: "center", bold: true });
}

// ---------- labels ----------
text(name("Input", "912 nm"), { x: X.inp - 0.6, y: YB + 0.55, w: 1.2, h: 0.55, align: "center" });
text(name("AODs", "12 mm beam"), { x: 1.45, y: YB + 0.55, w: 1.5, h: 0.55, align: "center" });
text(name("T1  ×1/6", "f = 300 → 50 mm"), { x: X.L1 - 0.2, y: YB + 0.55, w: X.L2 - X.L1 + 0.4, h: 0.55, align: "center" });
// d
const yd = YB + 0.75;
line(X.P, yd, SLM[0], yd, { line: { color: C.text1, width: 1, beginArrowType: "triangle", endArrowType: "triangle" } });
text("d = 52.5 mm", { x: X.P, y: yd + 0.05, w: SLM[0] - X.P, h: 0.28, align: "center" });
text(name("SLM", "tilt 20°, 2 mm beam"), { x: SLM[0] + 0.4, y: YB - 0.3, w: 1.9, h: 0.55 });
text(name("L3", "f = 100 mm"), { x: L3[0] + 0.35, y: L3[1] - 0.55, w: 1.3, h: 0.55 });
text(name("L4", "f = 600 mm"), { x: X.L4 - 0.65, y: YT - 1.05, w: 1.3, h: 0.55, align: "center" });
text(name("T2 = L3 + L4,  ×6", "images P* onto the objective pupil; on one stage"), { x: 8.3, y: 2.55, w: 4.0, h: 0.55 });
text(name("Objective", "f = 14.36 mm"), { x: X.OBJ - 0.75, y: YT - 1.05, w: 1.5, h: 0.55, align: "center" });
text(name("Atoms"), { x: X.AT - 0.5, y: YT + 0.4, w: 1.0, h: 0.3, align: "center" });
text([{ text: "P", options: { bold: true } }, { text: "  image of the AODs (scan pivot)      ", options: { color: C.text2 } },
      { text: "P*", options: { bold: true } }, { text: "  virtual pivot after the hologram, set per move", options: { color: C.text2 } }],
     { x: 0.5, y: 6.75, w: 12.3, h: 0.3, fontSize: 12 });

(async () => {
  await pres.writeFile({ fileName: "SLM_AOD_setup_schematic_912nm.pptx" });
  await applyTheme("SLM_AOD_setup_schematic_912nm.pptx", THEME);
  console.log("ok");
})();
