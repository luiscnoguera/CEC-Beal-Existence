#!/usr/bin/env python3
"""Regenerate the V6 input and all computed output tables."""
from pathlib import Path
import sys,csv
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT.parent/'v3'),str(ROOT.parent/'v5')]
from coverage import signatures
from triangle_quotient import construct
import projective_descent,septic_sieve,local_barrier
S=[s for s in signatures() if s[:2]!=(3,5) or s[2]<=257]
assert len(S)==437
rows=[]
for es in S:
    q,A,B,C,G=construct(es)
    rows.append(dict(signature='-'.join(map(str,es)),q=q,ambient_order=G,ambient_bits=G.bit_length(),A=str(A),B=str(B),C=str(C)))
with (ROOT/'v5_triangle_plan.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
projective_descent.main()
septic_sieve.main()
local_barrier.main()
