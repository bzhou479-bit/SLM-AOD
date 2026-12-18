// Simplified schematic of the 912 nm SLM-AOD tweezer beam path (unfolded, not to scale).
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.env.SK + "/scripts/apply_theme.js");

const THEME = {
  name: "SLM-AOD schematic", headFontFace: "Calibri", bodyFontFace: "Calibri",
  colors: {
    dk1: "1F2937", lt1: "FFFFFF", dk2: "6B7280", lt2: "F3F4F6",
    accent1: "D9534F", // beam
    accent2: "EE9A94", // edge chief rays
    accent3: "D6E6F6", // lens fill
    accent4: "4F6FA8", // lens / SLM outline
    accent5: "F6CBA6", // AOD fill
    accent6: "B9772F", // AOD outline
    hlink: "2563EB", folHlink: "7C3AED",
  },
};

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.33 x 7.5 in, same as the original deck
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Tweezer beam path, schematic";
const C = pres.SchemeColor;

pres.defineSlideMaster({
  title: "FIGURE",
  background: { color: C.background1 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.5, y: 0.35, w: 12.3, h: 0.6,
        fontSize: 30, bold: true, color: C.text1, margin: 0, valign: "top", align: "left" }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.5, y: 0.98, w: 12.3, h: 0.4,
        fontSize: 15, color: C.text2, margin: 0, valign: "top", align: "left" }, text: "" } },
  ],
});

const s = pres.addSlide({ masterName: "FIGURE" });
s.addText("Tweezer beam path, 912 nm", { placeholder: "title" });
s.addText("Schematic, unfolded (the reflective SLM is drawn in transmission), not to scale.", { placeholder: "body" });

const AX = 3.95; // optical axis
const X = { inp: 0.6, aodx: 1.55, aody: 2.2, L1: 3.25, F1: 4.05, L2: 4.6, P: 5.35, Ps: 5.8, SLM: 6.55,
            L3: 7.5, F2: 8.3, L4: 10.0, OBJ: 11.35, AT: 12.0 };

function line(x1, y1, x2, y2, o) {
  const opt = Object.assign({}, o);
  const flip = (x2 - x1) * (y2 - y1) < 0;
  s.addShape(pres.shapes.LINE, Object.assign({ x: Math.min(x1, x2), y: Math.min(y1, y2),
    w: Math.abs(x2 - x1), h: Math.abs(y2 - y1), flipV: flip }, opt));
}
function poly(pts, o) {
  const xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
  const x0 = Math.min(...xs), y0 = Math.min(...ys);
  const points = pts.map(p => ({ x: p[0] - x0, y: p[1] - y0 }));
  points.push({ close: true });
  s.addShape(pres.shapes.CUSTOM_GEOMETRY, Object.assign({ x: x0, y: y0,
    w: Math.max(...xs) - x0, h: Math.max(...ys) - y0, points }, o));
}
// label: bold name + gray detail lines, centered on cx
function label(cx, y, w, h, name, lines, valign) {
  const runs = [{ text: name, options: { bold: true, fontSize: 14, color: C.text1, breakLine: lines.length > 0 } }];
  lines.forEach((l, i) => {
    const parts = Array.isArray(l) ? l : [[l, {}]];
    parts.forEach(([t, extra], j) => runs.push({ text: t, options: Object.assign({ fontSize: 12, color: C.text2,
      breakLine: j === parts.length - 1 && i < lines.length - 1 }, extra) }));
  });
  s.addText(runs, { x: cx - w / 2, y, w, h, align: "center", valign: valign || "bottom", margin: 0,
    isTextBox: true, paraSpaceAfter: 1 });
}

// ---------- beam envelope (beam at the RF band center) ----------
const env = [[X.inp + 0.13, 0.36], [X.L1, 0.36], [X.F1, 0.012], [X.L2, 0.07], [X.L3, 0.07], [X.F2, 0.01],
             [X.L4, 0.40], [X.OBJ, 0.40], [X.AT, 0.008]];
poly([...env.map(([x, h]) => [x, AX - h]), ...env.slice().reverse().map(([x, h]) => [x, AX + h])],
     { fill: { color: C.accent1, transparency: 35 }, line: { type: "none" }, objectName: "beam envelope" });

// ---------- chief rays at the band edges ----------
for (const sg of [1, -1]) {
  const r = [[X.aodx, 0], [X.L1, -0.25], [X.L2, -0.25], [X.P, 0], [X.SLM, 0.4], [X.L3, 0.91], [X.L4, 0.91],
             [X.OBJ, 0], [X.AT, -0.14]];
  for (let i = 0; i < r.length - 1; i++)
    line(r[i][0], AX + sg * r[i][1], r[i + 1][0], AX + sg * r[i + 1][1], { line: { color: C.accent2, width: 1.25 } });
  // back-extension of the corrected chief rays to the virtual pivot P*
  line(X.Ps, AX, X.SLM, AX + sg * 0.4, { line: { color: C.text2, width: 0.75, dashType: "dash" } });
}

// ---------- components ----------
s.addShape(pres.shapes.RECTANGLE, { x: X.inp - 0.15, y: AX - 0.2, w: 0.28, h: 0.4, fill: { color: C.text2 },
  line: { type: "none" }, objectName: "fiber collimator" });
for (const [k, nm] of [["aodx", "AOD X"], ["aody", "AOD Y"]]) {
  s.addShape(pres.shapes.RECTANGLE, { x: X[k] - 0.2, y: AX - 0.52, w: 0.4, h: 1.04, fill: { color: C.accent5 },
    line: { color: C.accent6, width: 1 }, objectName: nm });
  s.addText(nm.slice(-1), { x: X[k] - 0.2, y: AX - 0.52, w: 0.4, h: 0.3, fontSize: 11, bold: true, color: C.accent6,
    align: "center", valign: "middle", margin: 0, isTextBox: true });
}
const lens = (x, hh, nm) => s.addShape(pres.shapes.OVAL, { x: x - 0.07, y: AX - hh, w: 0.14, h: 2 * hh,
  fill: { color: C.accent3 }, line: { color: C.accent4, width: 1 }, objectName: nm });
lens(X.L1, 0.55, "L1"); lens(X.L2, 0.42, "L2"); lens(X.L3, 1.02, "L3"); lens(X.L4, 1.02, "L4");
s.addShape(pres.shapes.RECTANGLE, { x: X.SLM - 0.06, y: AX - 0.68, w: 0.12, h: 1.36, rotate: -20,
  fill: { color: C.accent4 }, line: { type: "none" }, objectName: "SLM" });
s.addShape(pres.shapes.RECTANGLE, { x: X.OBJ - 0.16, y: AX - 0.62, w: 0.32, h: 1.24, fill: { color: C.text1 },
  line: { type: "none" }, objectName: "objective" });
// atom plane
line(X.AT, AX - 0.35, X.AT, AX + 0.35, { line: { color: C.text1, width: 1, dashType: "sysDot" } });
// pivot planes
for (const [x, nm] of [[X.P, "P"], [X.Ps, "P*"]]) {
  line(x, AX - 0.42, x, AX + 0.42, { line: { color: C.text2, width: 0.75, dashType: "dash" } });
  s.addText(nm, { x: x - 0.25, y: AX - 0.72, w: 0.5, h: 0.28, fontSize: 13, bold: true, color: C.text1,
    align: "center", valign: "bottom", margin: 0, isTextBox: true });
}

// ---------- labels above ----------
const TOP = 1.75, TH = 0.95;
label(1.88, TOP, 2.1, TH, "AODs", ["X: moving tone, 55–85 MHz", "Y: static tones (trap line)"]);
label((X.L1 + X.L2) / 2, TOP, 1.9, TH, "T1  ×1/6", ["f = 300 → 50 mm"]);
label(X.SLM, TOP, 1.85, TH, "SLM", ["static hologram", "2 mm beam, tilt 20°"]);
label((X.L3 + X.L4) / 2, TOP, 2.9, TH, "T2  ×6", ["f = 100 → 600 mm", "images P* onto the objective pupil"]);
label(X.OBJ, TOP, 1.9, TH, "Objective", ["f = 14.36 mm", "Ø20 mm pupil", "12 mm beam"]);
// telescope brackets
for (const [a, b] of [[X.L1, X.L2], [X.L3, X.L4]]) {
  const y = AX - 1.17;
  line(a, y, b, y, { line: { color: C.text2, width: 1 } });
  line(a, y, a, y + 0.1, { line: { color: C.text2, width: 1 } });
  line(b, y, b, y + 0.1, { line: { color: C.text2, width: 1 } });
}

// ---------- labels below ----------
label(X.inp + 0.17, AX + 0.62, 1.2, 0.62, "Input", ["912 nm", "12 mm beam"], "top");
// d dimension
const yd = AX + 1.0;
line(X.P, yd, X.SLM, yd, { line: { color: C.text1, width: 1, beginArrowType: "triangle", endArrowType: "triangle" } });
s.addText("d = 52.5 mm", { x: X.P - 0.1, y: yd + 0.05, w: 1.4, h: 0.28, fontSize: 12, color: C.text1,
  align: "center", margin: 0, isTextBox: true });
// s dimension
const ys = AX + 0.62;
line(X.P, ys, X.Ps, ys, { line: { color: C.text1, width: 1, beginArrowType: "triangle", endArrowType: "triangle" } });
s.addText("s", { x: X.P, y: ys + 0.02, w: X.Ps - X.P, h: 0.26, fontSize: 12, italic: true, color: C.text1,
  align: "center", margin: 0, isTextBox: true });
// pivot legend
s.addText([
  { text: "P", options: { bold: true, color: C.text1 } },
  { text: "  image of AOD X, the scan pivot (±6.7°)", options: { color: C.text2, breakLine: true } },
  { text: "P*", options: { bold: true, color: C.text1 } },
  { text: "  virtual pivot after the hologram; s = 8–33 mm, set per move", options: { color: C.text2 } },
], { x: 4.1, y: AX + 1.45, w: 4.6, h: 0.6, fontSize: 12, margin: 0, isTextBox: true, valign: "top" });
label((X.L3 + X.L4) / 2 + 0.35, AX + 1.12, 3.2, 0.62, "L3 + L4", ["on one motorized stage, follow P*"], "top");
label(12.3, AX + 0.62, 1.3, 0.9, "Atoms", [
  [["w", {}], ["0", { subscript: true }], [" = 0.70 µm", {}]],
  [["z", {}], ["R", { subscript: true }], [" = 1.66 µm", {}]],
], "top");

// ---------- legend ----------
const LY = 6.45;
s.addShape(pres.shapes.RECTANGLE, { x: 0.5, y: LY + 0.06, w: 0.4, h: 0.14, fill: { color: C.accent1, transparency: 35 },
  line: { type: "none" }, objectName: "legend beam" });
s.addText("beam at the RF band center", { x: 1.0, y: LY, w: 2.6, h: 0.26, fontSize: 11, color: C.text2, margin: 0, isTextBox: true });
line(3.6, LY + 0.13, 4.0, LY + 0.13, { line: { color: C.accent2, width: 1.25 } });
s.addText("chief rays at the band edges", { x: 4.1, y: LY, w: 2.6, h: 0.26, fontSize: 11, color: C.text2, margin: 0, isTextBox: true });
line(6.7, LY + 0.13, 7.1, LY + 0.13, { line: { color: C.text2, width: 0.75, dashType: "dash" } });
s.addText("traced back to P*", { x: 7.2, y: LY, w: 2.2, h: 0.26, fontSize: 11, color: C.text2, margin: 0, isTextBox: true });

(async () => {
  await pres.writeFile({ fileName: "SLM_AOD_setup_schematic_912nm.pptx" });
  await applyTheme("SLM_AOD_setup_schematic_912nm.pptx", THEME);
  console.log("ok");
})();
