import React from 'react'; import {renderToStaticMarkup} from 'react-dom/server';
globalThis.React=React;
const m=await import('./dia.js');
let s=renderToStaticMarkup(React.createElement(m.default));
const col={'var(--cds-chart-axis)':'#6b6b6b','var(--cds-chart-grid)':'#e2e2e2','var(--cds-chart-categorical-1)':'#257de0','var(--cds-text-primary)':'#1a1a1a','var(--cds-text-secondary)':'#666666','var(--cds-chart-reference-tint)':'#f1f1ef'};
for(const [k,v] of Object.entries(col)) s=s.split(k).join(v);
s=s.replace('<svg ','<svg xmlns="http://www.w3.org/2000/svg" style="background:#ffffff;font-family:Helvetica,Arial,sans-serif" ');
(await import('fs')).writeFileSync('timing_sequence.svg',s); console.log(s.length);
