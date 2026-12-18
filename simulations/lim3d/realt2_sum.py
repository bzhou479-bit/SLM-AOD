import json,glob
for f in sorted(glob.glob('realt2_*.json')):
    r=json.load(open(f)); print('%-10s %-8s s=%.1f walk_max=%.2f ends=%s tilt=%s rmax=%.2f peak=%.2f split=%s bottom=%s dzl=%s'%(r['case'],r['cfg'],r['s']*1e3,r['walk_max']*1e3,[round(w*1e3,2) for w in r['walk_ends']],[round(t,1) for t in r['tilt_ends_deg']],r['rmax'],r['peak_min'],r['split'],r['bottom_z_ends_zR'],[[round(a,2) for a in b] for b in r['dz_lens_ends_zR']]))
