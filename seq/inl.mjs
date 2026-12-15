import React from 'react'; import {renderToStaticMarkup} from 'react-dom/server';
globalThis.React=React; const m=await import('./dia.js');
let s=renderToStaticMarkup(React.createElement(m.default));
const col={'var(--cds-chart-axis)':'#878787','var(--cds-chart-grid)':'var(--border)','var(--cds-chart-categorical-1)':'#378ADD','var(--cds-text-primary)':'var(--text-primary)','var(--cds-text-secondary)':'var(--text-secondary)','var(--cds-chart-reference-tint)':'var(--bg-neutral)'};
for(const [k,v] of Object.entries(col)) s=s.split(k).join(v);
s=s.replace(/ data-claude-[a-z-]+="[^"]*"/g,'');
s=s.replace(/(<svg[^>]*>)/,'$1<title>Strobed imaging timing</title><desc>One 2 ms shot with RF gate, chirp, strobe pulse; and a 20-shot image block with camera exposure.</desc>');
s=s.replace('<svg ','<svg width="100%" ');
(await import('fs')).writeFileSync('inline.svg',s); console.log(s.length);
