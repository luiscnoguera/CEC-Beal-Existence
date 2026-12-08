#!/usr/bin/env python3
"""Bit-parallel reversible basis tests and exact four-state interference.
Tests may evaluate the true equation directly as a reference; synthesis never does.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, sin, asin, sqrt
from pathlib import Path
from global_cec import *

def verify(exps,starts,widths,discrete=False):
    qs=moduli(exps,starts,widths);L=layout(widths,qs,discrete)
    n=sum(widths);N=1<<n;T=2*N;full=(1<<T)-1
    states=[i|((b&1)<<L.pred) for b in range(2) for i in range(N)]
    registers=[sum(((s>>q)&1)<<i for i,s in enumerate(states)) for q in range(L.Q)]
    ng=0
    for op,*r in oracle(exps,starts,L,qs):
        ng+=1
        if op=='x':registers[r[0]]^=full
        elif op=='cx':registers[r[1]]^=registers[r[0]]
        elif op=='ccx':registers[r[2]]^=registers[r[0]]&registers[r[1]]
        else:raise AssertionError(op)
    marks=[]
    for i,s in enumerate(states):
        x,y,z=tuple(a+sum(((s>>q)&1)<<j for j,q in enumerate(reg)) for a,reg in zip(starts,L.bases))
        marked=(x**exps[0]+y**exps[1]==z**exps[2] and gcd(x,y)==1)
        if i<N:marks.append(marked)
        actual=sum(((word>>i)&1)<<q for q,word in enumerate(registers))
        assert actual==s^(int(marked)<<L.pred),(i,x,y,z,actual,s)
    assert sum(marks)<=multiplicity_bound(widths)
    if discrete:
        # Exact amplitudes: one phase oracle, reflection about uniform vector.
        assert N==4 and sum(marks)<=1
        a=[F(-1 if m else 1,2) for m in marks];mean=sum(a)/4
        a=[2*mean-x for x in a];p=sum((x*x for x,m in zip(a,marks) if m),F(0))
        assert p==int(any(marks))
    print(f'exponents={exps}, starts={starts}, widths={widths}: {L.Q} qubits, {len(qs)} moduli, {ng} oracle gates, {T}/{T} complete basis/target tests, {sum(marks)} marks'+(f', ideal P(1)={p} exactly' if discrete else ''))
    return L.Q,ng,sum(marks)

def verify_arithmetic():
    # Independent direct permutation check on each small constant adder.
    for w in range(1,6):
        reg=tuple(range(w));ctrl=w;work=tuple(range(w+1,2*w+1))
        for k in range(1<<w):
            gs=list(add_const(reg,k,ctrl,work))
            for v,b in product(range(1<<w),range(2)):
                s=v|(b<<ctrl)
                for op,*r in gs:
                    if op=='x':s^=1<<r[0]
                    elif op=='cx':s^=((s>>r[0])&1)<<r[1]
                    else:s^=((s>>r[0])&(s>>r[1])&1)<<r[2]
                assert s==((v+k*b)%(1<<w))|(b<<ctrl)
    print('Controlled constant addition: all inputs, widths 1..5, verified.')

def verify_coverage():
    # Enumerate tiny padded Cartesian domains and confirm unique coverage.
    for B in [(0,2,3),(2,2,2),(3,1,2)]:
        for k in product(*(range(v+1) for v in B)):
            actual=set()
            for i in range(tile_count(B,k)):
                starts=tile_starts(B,k,i)
                for u in product(*(range(1<<x) for x in k)):
                    t=tuple(a+b for a,b in zip(starts,u));assert t not in actual;actual.add(t)
            expected=set(product(*(range(2,2+(1<<x)) for x in B)))
            assert actual==expected
    print('Tile decoder: exhaustive partition coverage and disjointness for all splits of 3 tiny domains.')

def verify_schedule():
    tests=0
    for N in (4,8,16,32,64,128):
        K=N//2
        for t in range(1,K+1):
            j,a=params(N,t);gamma=sin(a/2)**2
            p=sin((2*j+1)*asin(sqrt(t*gamma/N)))**2
            assert abs(p-1)<1e-12
            tests+=1
    print(f'Exact-ideal amplitude schedule: {tests} matched multiplicities numerically checked; no marks -> P(1)=0.')

def main():
    verify_arithmetic();verify_coverage();verify_schedule()
    assert verify((2,2,2),(2,2,2),(2,2,2))[2]==2
    assert verify((3,5,7),(2,2,2),(2,2,2))[2]==0
    assert verify((2,2,2),(3,4,2),(0,0,2),True)[2]==1
    assert verify((3,5,7),(3,4,2),(0,0,2),True)[2]==0
    m=1<<40
    assert verify((2,2,2),(m*m-1,2*m,m*m+1),(1,1,2))[2]>=1
    print('All tests passed. No IBM Quantum hardware execution. Reference equality is evaluated only in tests.')
if __name__=='__main__':main()
