#!/usr/bin/env python3
"""Compare inherited V2 index bounds with V4 pair bounds; no new validation of V2."""
import csv,ast,json
from pathlib import Path
v2={}
for r in csv.DictReader(open('v2_crt_plan.csv')):
    s='-'.join(r[k] for k in ['c','a','b'])
    for i,(t,H,old,new) in enumerate(ast.literal_eval(r['orientations_(rhs,H,old,new)'])):v2[s,str(i)]=old,new
rows=list(csv.DictReader(open('projected_plan.csv')))
assert len(rows)==1311 and all((r['signature'],r['rhs_slot']) in v2 for r in rows)
for r in rows:
    old,new=v2[r['signature'],r['rhs_slot']];v=int(r['pair_index_bits'])
    r.update(v2_raw_bits=old,v2_crt_bits=new,best_bits=min(new,v))
with open('combined_plan.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
summary={'orientations':len(rows),'v4_beats_v2_raw':sum(int(r['pair_index_bits'])<r['v2_raw_bits'] for r in rows),'v4_beats_v2_crt':sum(int(r['pair_index_bits'])<r['v2_crt_bits'] for r in rows),'max_combined_index_bits':max(r['best_bits'] for r in rows),'orientations_combined_index_le_400':sum(r['best_bits']<=400 for r in rows)}
print(json.dumps(summary,indent=2));Path('combined_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
