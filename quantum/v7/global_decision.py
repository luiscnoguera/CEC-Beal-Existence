#!/usr/bin/env python3
"""Conditional, finite Beal decision by exact ideal quantum blocks.
Requires the existing CEC V3 global_cec.py. No full-domain run is claimed.
"""
from functools import lru_cache
from itertools import product, islice
from pathlib import Path
from math import gcd, prod
from fractions import Fraction
import argparse, json, sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'v3'))
from global_cec import (root_floor, modulus_prefix, layout, modulus_step,
                        primitive_gate, mask, mcx, diffusion, gate_line)

L_GLOBAL = 18000
WIDTHS = (0, 0, 2)
# Use first two terms of the positive atanh series for log(2).
assert 2*L_GLOBAL*Fraction(56,81)>24626

@lru_cache(None)
def base_bound(L,e):
    return root_floor(1<<L,e)

@lru_cache(None)
def primes_for(L):
    if L<2: raise ValueError('L>=2 required')
    b=(7*L+2)//3+1
    qs=modulus_prefix(b)
    assert prod(qs)>=1<<b
    return qs

def validate(L,es,starts):
    if len(es)!=3 or len(starts)!=3 or not all(2<=e<=L for e in es):
        raise ValueError('three exponents in [2,L] required')
    if any(not 2<=v<=base_bound(L,e) for v,e in zip(starts,es)):
        raise ValueError('block start out of bounds')
    if (starts[2]-2)%4: raise ValueError('z block starts at 2+4k')

def jobs(L=L_GLOBAL, minimum=3):
    """All ordered signatures, including repeated exponents and RHS choices."""
    for es in product(range(minimum,L+1),repeat=3):
        X,Y,Z=(base_bound(L,e) for e in es)
        for x in range(2,X+1):
            for y in range(2,Y+1):
                if gcd(x,y)!=1: continue
                for z in range(2,Z+1,4): yield es,(x,y,z)

def clean_oracle(es,starts,Q,qs):
    # CRT safety follows from the universal bound, not from evaluating F.
    for q in qs: yield from modulus_step(es,starts,Q,q)
    yield from primitive_gate(starts,Q)
    yield from mcx(mask(Q.count,len(qs))+[(Q.primitive,1)],Q.pred,Q.work)
    yield from primitive_gate(starts,Q)
    for q in reversed(qs): yield from modulus_step(es,starts,Q,q,True)

def generate(path,L,es,starts):
    validate(L,es,starts)
    qs=primes_for(L); Q=layout(WIDTHS,qs,True); path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    form=','.join('a'+str(i) for i in range(Q.Q))
    call='oracle '+','.join(f'q[{i}]' for i in range(Q.Q))+';\n'
    hs=''.join(f'h q[{i}];\n' for i in Q.bases[2])
    ng=0
    with path.open('w') as f:
        f.write('OPENQASM 2.0;\ninclude "qelib1.inc";\n')
        f.write(f'// L={L}; exponents={es}; starts={starts}\n')
        f.write('gate oracle '+form+' {\n')
        for g in clean_oracle(es,starts,Q,qs):
            f.write('  '+gate_line(g,True)); ng+=1
        f.write('}\n'+f'qreg q[{Q.Q}];\ncreg result[1];\n'+hs)
        f.write(call+f'z q[{Q.pred}];\n'+call+hs)
        for g in diffusion(Q): f.write(gate_line(g))
        f.write(hs+call+f'measure q[{Q.pred}] -> result[0];\n')
    return dict(qubits=Q.Q,moduli=len(qs),largest_prime=qs[-1],oracle_gates=ng,oracle_calls=3)

def global_or(evaluator,L=L_GLOBAL,minimum=3,max_jobs=None):
    """Certified ideal bit evaluator required; None means incomplete.
    evaluator(es,starts,L) must implement the exact block circuit, not noisy shots.
    """
    for i,(es,starts) in enumerate(jobs(L,minimum)):
        if max_jobs is not None and i>=max_jobs: return None
        flag=evaluator(es,starts,L)
        if flag not in (0,1): raise ValueError('certified bit required')
        if flag==1: return 1
    return 0

def plan(L=L_GLOBAL):
    qs=primes_for(L);Q=layout(WIDTHS,qs,True)
    return dict(power_bound_bits=L,exponents=[3,L],ordered_signatures=(L-2)**3,
                moduli=len(qs),largest_prime=qs[-1],product_bits=prod(qs).bit_length(),
                index_bits=2,residue_bits=len(Q.acc),counter_bits=len(Q.count),
                flags=3,work_bits=len(Q.work),qubits=Q.Q,
                status='uniform ideal circuit family; no complete global run')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--L',type=int,default=L_GLOBAL)
    p.add_argument('--exponents',nargs=3,type=int)
    p.add_argument('--starts',nargs=3,type=int)
    p.add_argument('--output',default='tile.qasm')
    p.add_argument('--prefix',type=int)
    a=p.parse_args()
    if a.exponents is not None:
        if a.starts is None: p.error('--starts required')
        out=generate(a.output,a.L,tuple(a.exponents),tuple(a.starts))
    elif a.prefix is not None:
        out={'jobs':list(islice(jobs(a.L),a.prefix)),'status':'incomplete prefix'}
    else: out=plan(a.L)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
