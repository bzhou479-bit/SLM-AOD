const pptxgen = require('pptxgenjs');
const fs = require('fs');
const V = JSON.parse(fs.readFileSync('views.json'));
const pres = new pptxgen();
pres.layout = 'LAYOUT_WIDE';
pres.theme = { headFontFace: 'Calibri', bodyFontFace: 'Calibri' };
const INK='1F2A36', MUTE='5B6670';
function drawShapes(slide, sh) {
  for (const s of sh) {
    const xs=s.pts.map(p=>p[0]), ys=s.pts.map(p=>p[1]);
    const x0=Math.min(...xs), y0=Math.min(...ys);
    const w=Math.max(Math.max(...xs)-x0,0.001), h=Math.max(Math.max(...ys)-y0,0.001);
    const pts=s.pts.map(p=>({x:p[0]-x0,y:p[1]-y0}));
    if (s.closed && s.t==='poly') pts.push({close:true});
    const o={x:x0,y:y0,w,h,points:pts,objectName:(s.name||'shape').slice(0,60)};
    if (s.fill && s.closed) o.fill={color:s.fill,transparency:s.tr||0}; else o.fill={type:'none'};
    if (s.line && s.lw>0) o.line={color:s.line,width:s.lw,dashType:s.dash||'solid'}; else o.line={type:'none'};
    if (!s.closed && !s.line) continue;
    slide.addShape(pres.shapes.CUSTOM_GEOMETRY,o);
  }
}
function drawGrid(slide, v, color) {
  for (const [a,b] of v.grid) {
    slide.addShape(pres.shapes.LINE,{x:Math.min(a[0],b[0]),y:Math.min(a[1],b[1]),w:Math.abs(b[0]-a[0])||0.0001,h:Math.abs(b[1]-a[1])||0.0001,line:{color,width:0.5},objectName:'grid'});
  }
}
function drawLabels(slide, L, size, ovr) {
  for (let i=0;i<L.length;i++) {
    const l=L[i];
    const n=l.lines.length, maxc=Math.max(...l.lines.map(s=>s.length));
    const w=maxc*size*0.0078+0.1, h=n*size*1.22/72+0.06;
    let x = l.right ? l.b[0]-w : l.b[0];
    let y = l.up ? l.b[1]-h : l.b[1];
    if (ovr && ovr[i]) { const [ox,oy,al]=ovr[i]; l.right=(al==='r'); x= al==='r'? ox-w : ox; y=oy;
      // leader goes to the nearest point of the box edge (top or bottom middle-ish)
      const by = (l.a[1] < y) ? y : y+h; const bx = Math.min(Math.max(l.a[0], x+0.05), x+w-0.05);
      l.b=[bx,by]; l.up=false; }
    slide.addShape(pres.shapes.LINE,{x:Math.min(l.a[0],l.b[0]),y:Math.min(l.a[1],l.b[1]),w:Math.abs(l.b[0]-l.a[0])||0.0001,h:Math.abs(l.b[1]-l.a[1])||0.0001,
      flipH:(l.b[0]<l.a[0])!==(l.b[1]<l.a[1]),line:{color:'8A949C',width:0.5},objectName:'leader'});
    slide.addText(l.lines.map((s,i)=>({text:s,options:{breakLine:i<n-1,bold:i===0,color:i===0?INK:MUTE}})),
      {x,y,w,h,fontSize:size,margin:0.02,align:l.right?'right':'left',valign:l.up?'bottom':'top',isTextBox:true,objectName:'label'});
  }
}
// ---------- slide 1: full layout ----------
let s=pres.addSlide();
s.addText('Tweezer beam path, plan view, to scale',{x:0.5,y:0.25,w:9,h:0.5,fontSize:26,bold:true,color:INK,isTextBox:true,margin:0});
s.addText('G&H AODF 4085 X/Y (12 mm) → T1 6:1 → SLM (2 mm, tilted 20° in the scan plane) → T2 ×6, imaging P* → objective (12 mm). 912 nm.',{x:0.5,y:0.72,w:12.3,h:0.3,fontSize:13,color:MUTE,isTextBox:true,margin:0});
drawGrid(s,V.full,'EEF1F4');
drawShapes(s,V.full.shapes);
const OVR={0:[0.55,2.75,'l'],1:[1.15,2.15,'l'],3:[2.05,1.55,'l'],6:[3.55,2.75,'l'],
 2:[1.75,4.75,'l'],4:[2.45,5.3,'l'],5:[3.55,4.75,'l'],7:[4.45,5.95,'l'],8:[5.45,4.75,'l'],9:[5.9,5.5,'l'],10:[7.0,5.95,'l'],11:[7.75,4.75,'l'],
 12:[7.3,2.2,'l'],14:[6.6,2.65,'r'],13:[9.0,2.45,'l'],15:[11.0,4.05,'l'],16:[12.25,1.45,'r']};
drawLabels(s,V.full.labels,10,Object.fromEntries(V.full.labels.map((l,i)=>[i,l.ovr]).filter(e=>e[1])));
// scale bar 100 mm
const sb=100/V.full.S; const sbx=0.6, sby=6.95;
s.addShape(pres.shapes.RECTANGLE,{x:sbx,y:sby,w:sb,h:0.06,fill:{color:INK},line:{type:'none'},objectName:'scale bar'});
s.addText('100 mm',{x:sbx,y:sby+0.08,w:1.2,h:0.22,fontSize:10,color:INK,isTextBox:true,margin:0});
s.addText(`Scale 1 : ${(V.full.S/25.4).toFixed(1)} on a 13.33 in slide (1 in = ${V.full.S} mm). Grid 100 mm. Dashed outlines: lens/mirror mount envelopes. Red: beam at the RF band center; pink: full-band edges (±19.4 mrad at the AOD, ±116 mrad at P); after the SLM the edge rays include the hologram deflection of the full-band move at 694 µs. Envelopes marked "approx." are not from vendor drawings.`,
  {x:1.9,y:6.82,w:10.9,h:0.5,fontSize:10,color:MUTE,isTextBox:true,margin:0});
// ---------- slide 2: zoom ----------
s=pres.addSlide();
s.addText('SLM region: beam separation and clearances',{x:0.5,y:0.25,w:12,h:0.5,fontSize:26,bold:true,color:INK,isTextBox:true,margin:0});
drawGrid(s,V.zoom,'EEF1F4');
drawShapes(s,V.zoom.shapes);
const gp=V.zoom.gap;
s.addShape(pres.shapes.LINE,{x:Math.min(gp[0][0],gp[1][0]),y:Math.min(gp[0][1],gp[1][1]),w:Math.abs(gp[1][0]-gp[0][0])||0.0001,h:Math.abs(gp[1][1]-gp[0][1])||0.0001,
  flipH:(gp[1][0]<gp[0][0])!==(gp[1][1]<gp[0][1]),line:{color:'C00000',width:1.5,beginArrowType:'triangle',endArrowType:'triangle'},objectName:'clearance'});
drawLabels(s,V.zoom.labels,10,{0:[0.75,6.3,'l'],1:[2.55,6.3,'l'],2:[4.35,6.3,'l'],3:[6.15,3.55,'l'],4:[5.45,2.35,'l'],5:[0.75,4.3,'l'],6:[2.6,1.32,'l']});
const zb=10/V.zoom.S;
s.addShape(pres.shapes.RECTANGLE,{x:5.3,y:7.0,w:zb,h:0.06,fill:{color:INK},line:{type:'none'},objectName:'scale bar'});
s.addText('10 mm  (grid 10 mm)',{x:5.3+zb+0.1,y:6.92,w:2,h:0.22,fontSize:10,color:INK,isTextBox:true,margin:0});
const notes=[
 ['Why 20° and not 15°',''],
 ['At 15° the L3 mount (Ø55.9 mm) cuts the incident beams even with P* imaging. At 20° it clears them by 9.1 mm (0.9 mm if T2 imaged P, with L3 at 47.5 mm).',''],
 ['Speed cost of the tilt: within 4%',''],
 ['Practical limits (912 nm, 20 mm aperture, P* imaging): 1.03 m/s over 717 µm (full band) and 0.49 m/s (200 µm) at 20°; 0.99 and 0.48 m/s at 15°.',''],
 ['Geometry',''],
 ['L3 sits f₃ − (d − s) = 59.9 mm from the SLM: T2 images the virtual pivot P*, s = 12.4 mm from P toward the SLM. s is set per hologram (stage); tolerance −5 / +2 mm. AOI 13.3–26.7°: calibrate the phase per column.',''],
 ['Y axis',''],
 ['Y fan ±6.1 mm on the SLM vs ±4.32 mm panel height: Y moves limited to ≈55% of the band. The 1D hologram does not deflect Y, so with T2 at P* a Y-offset beam walks (s − 1.7 mm)·θ·6 on the objective: ±4.1 mm at 55% of the band (pupil margin 4 mm).',''],
];
let ty=1.25;
for (let i=0;i<notes.length;i++){
  const hdr=i%2===0; const h=hdr?0.3:0.95;
  s.addText(notes[i][0],{x:8.1,y:ty,w:4.8,h,fontSize:hdr?14:11.5,bold:hdr,color:hdr?INK:MUTE,isTextBox:true,margin:0,valign:'top'});
  ty+=hdr?0.32:1.0;
}
// ---------- slide 3: parameters ----------
s=pres.addSlide();
s.addText('Design values and parts',{x:0.5,y:0.25,w:12,h:0.5,fontSize:26,bold:true,color:INK,isTextBox:true,margin:0});
const hdr=(t)=>({text:t,options:{bold:true,color:'FFFFFF',fill:{color:'2F3E4E'}}});
const rows1=[[hdr('Quantity'),hdr('Value')],
 ['Wavelength','912 nm'],['Beam at AOD (1/e²)','12 mm (80% of 15 mm)'],['AOD band / scan','55–85 MHz, ±19.4 mrad'],
 ['0 → 1st order angle (70 MHz)','90.6 mrad (5.2°)'],['T1 (M_pre)','300 / 50 mm (1/6)'],['Beam on SLM','2.0 mm'],['Scan at P','±116 mrad (±6.7°)'],
 ['Drift d (P → SLM)','52.5 mm'],['SLM tilt β / AOI','20° / 13.3–26.7°'],['SLM footprint (full band)','15.16 of 15.36 mm'],
 ['T2 (M_post), imaged plane','100 / 600 mm (×6), P* at s = 12.4 mm'],['Beam at objective','12 mm, NA_eff 0.42'],['Full-band move','557 µm AOD sweep (717 µm true)'],
 ['Path AOD → objective','≈ 2.2 m unfolded; footprint ≈ 1.43 × 0.56 m']];
s.addTable(rows1,{x:0.5,y:1.0,w:5.6,colW:[2.9,2.7],fontSize:10.5,color:INK,border:{type:'solid',pt:0.5,color:'C9D1D9'},rowH:0.3,margin:0.05});
const rows2=[[hdr('Item'),hdr('Part'),hdr('Note')],
 ['Fiber collimator','PM780-HP + AC254-060-B','≈12 mm beam at 912 nm'],['λ/2 (×2)','achromatic, e.g. AHWP10M-980','set PBS / AOD pol.'],['PBS','25 mm, 620–1000 nm (PBS252)','reject → dump'],
 ['AOD X, Y','G&H AODF 4085 X/Y, 912 nm','housing envelope approx.'],['L1','AC508-300-B (Ø2")','|h| ≤ 11.8 mm'],['L2','AC254-050-B (Ø1")','|h| ≤ 6.8 mm'],
 ['SLM','HOLOEYE PLUTO-2.1 NIR-118','8 µm, 1920 × 1080, 730–950 nm'],['L3','AC508-100-B (Ø2")','|h| ≤ 16.1 mm; translation stage'],['Ma, Mb, M1, M2','Ø2" BB2-E03 (750–1100 nm)','Ma/Mb fold T1; focus 40 mm after M1'],
 ['L4','Ø2" achromat, f = 600','|h| ≤ 21.1 mm incl. hologram deflection'],['Objective','f = 14.36 mm, BA Ø20','envelope approx.']];
s.addTable(rows2,{x:6.5,y:1.0,w:6.3,colW:[1.4,2.6,2.3],fontSize:10.5,color:INK,border:{type:'solid',pt:0.5,color:'C9D1D9'},rowH:0.3,margin:0.05});
s.addText([
 {text:'Open items: ',options:{bold:true,color:INK}},
 {text:'AOD, SLM head and objective outlines are placeholders until the vendor drawings are in; the f = 600 mm lens needs a vendor (or AC508-500-B for ×5, 10 mm at the objective); lens coatings changed from -C (1050–1700 nm) to -B (650–1050 nm) for 912 nm. Y offsets walk the beam on the objective because T2 images P*, not P (slide 2).',options:{color:MUTE}}],
 {x:0.5,y:5.95,w:12.3,h:0.8,fontSize:11.5,isTextBox:true,margin:0,valign:'top'});
pres.writeFile({fileName:'SLM_AOD_setup_layout.pptx'}).then(()=>console.log('written'));
