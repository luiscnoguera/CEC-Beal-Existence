#!/usr/bin/env python3
"""Regenerate the largest-width discrete example and its gzip archive."""
from global_cec import *
from qasm_exact_test import simulate
import gzip, shutil
b=branch((3,4,11),1);k=exact_widths(b.B);idx=tile_count(b.B,k)-1;s=tile_starts(b.B,k,idx)
p=Path('beal_large_tile_39q.qasm')
r=generate(p,b.exps,s,k,discrete=True,max_gates=3_000_000)
r.update(signature=b.sig,rhs=b.rhs,tile_index=str(idx),base_bit_lengths=[v.bit_length() for v in s])
assert r['qubits']==39
assert simulate(p)==0
with p.open('rb') as f,gzip.open(str(p)+'.gz','wb') as z:shutil.copyfileobj(f,z)
p.unlink()
Path('beal_large_tile_39q.json').write_text(json.dumps(r,indent=2)+'\n')
