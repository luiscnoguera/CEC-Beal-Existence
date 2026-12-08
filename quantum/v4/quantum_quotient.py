#!/usr/bin/env python3
"""Exact 7-qubit quotient circuit. No final-answer table is synthesized.
The input has n binary variables but the map has rank 2. The target b is
not used when choosing the basis. Demonstration, not a Beal oracle.
"""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import json

def basis(cols):
    span={0};out=[]
    for c in cols:
        if c not in span:
            out.append(c);span|={x^c for x in span}
    return out

def gates(cols,target,nonlinear=False):
    B=basis(cols);assert len(B)==2
    if nonlinear:assert all(c<4 for c in cols)
    G=[];load=[]
    for i,c in enumerate(B):
        for j in range(3):
            if c>>j&1:load.append(('cx',i,2+j))
    if nonlinear:load.append(('ccx',2,3,4))
    flips=[('x',2+j) for j in range(3) if not target>>j&1]
    oracle=load+flips+[('ccx',2,3,6),('ccx',6,4,5),('ccx',2,3,6)]+flips+list(reversed(load))
    diffusion=[('h',0),('h',1),('x',0),('x',1),('h',1),('cx',0,1),('h',1),('x',0),('x',1),('h',0),('h',1)]
    G=[('h',0),('h',1)]+oracle+[('z',5)]+oracle+diffusion+oracle
    return G,B

def simulate(G):
    state={0:1};h=0
    for op,*r in G:
        if op=='h':
            h+=1;d=defaultdict(int);m=1<<r[0]
            for s,a in state.items():d[s&~m]+=a;d[s|m]+=(-a if s&m else a)
            state={s:a for s,a in d.items() if a}
        elif op=='z':state={s:(-a if s>>r[0]&1 else a) for s,a in state.items()}
        else:
            m=sum(1<<i for i in r[:-1]);t=1<<r[-1];state={s^(t if s&m==m else 0):a for s,a in state.items()}
    assert Fraction(sum(a*a for a in state.values()),1<<h)==1
    assert all(not s&((7<<2)|(1<<6)) for s in state) # work is clean
    return Fraction(sum(a*a for s,a in state.items() if s>>5&1),1<<h)

def qasm(G):
    return 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[7];\ncreg result[1];\n'+''.join(op+' '+','.join(f'q[{i}]' for i in r)+';\n' for op,*r in G)+'measure q[5] -> result[0];\n'

def main():
    rows=[]
    for nonlinear,cols in [(False,[3,5,6,0]*64),(True,[1,2,3,0]*64)]:
        # Brute reference on the rank quotient ONLY, not used to compile oracle.
        B=basis(cols);image={0,B[0],B[1],B[0]^B[1]}
        if nonlinear:image={v|(((v&1)*((v>>1)&1))<<2) for v in image}
        for target in range(8):
            G,_=gates(cols,target,nonlinear);p=simulate(G);assert p==int(target in image)
            tag='nonlinear' if nonlinear else 'linear'
            name=f'{tag}_target{target}.qasm';Path(name).write_text(qasm(G))
            rows.append(dict(mode=tag,original_variables=len(cols),quotient_bits=2,target=target,qubits=7,gates=len(G),P1=str(p),file=name))
    Path('quantum_results.json').write_text(json.dumps(rows,indent=2)+'\n')
    print('16 exact gate simulations passed; 256 original binary variables, 2 quotient bits, 7 logical qubits, one output bit. No target-dependent rank basis or final answer table.')
    print('Gate counts:',min(r['gates'] for r in rows),'through',max(r['gates'] for r in rows))
if __name__=='__main__':main()
