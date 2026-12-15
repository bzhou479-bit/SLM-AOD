import {build} from 'esbuild';
await build({entryPoints:['dia.jsx'],bundle:false,outfile:'dia.js',jsx:'transform',format:'esm',loader:{'.jsx':'jsx'}});
