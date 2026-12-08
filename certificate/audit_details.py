#!/usr/bin/env python3
"""Audit tables for the recovered program; no external dependencies.
This is a computational cross-check, not an independent proof of IUT.
"""
import csv
import sys
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'original'))
import beal_35p_auditoria as a

def require(ok,msg):
    if not ok: raise RuntimeError(msg)

def main():
    require(sys.flags.optimize==0,'Do not run with -O: original asserts must be enabled')
    # Independent enumeration of primes (Eratosthenes).
    sieve=bytearray([1])*3678;sieve[:2]=b'\0\0'
    for p in range(2,isqrt(3677)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes(len(sieve[p*p::p]))
    ps=[p for p in range(263,3678) if sieve[p]]
    require(ps==[p for p in range(263,3678) if a.prime(p)],'prime list mismatch')
    require(all(w>=0 for c in a.CUB for _,_,_,w,_,_ in c.rows),'negative cubic weight')
    require(all(w>=0 for s in a.SEMI for w in s.weights.values()),'negative semi weight')
    # Integer root boundary checks.
    for k in (3,5):
        for n in (0,1,2,17,10**30,2**221):
            for d in (-1,0,1):
                m=n**k+d
                if m<0:continue
                r=a.iroot(m,k)
                require(r**k<=m<(r+1)**k,'root boundary')
    # Generate ALL possible exponents from each p separately, rather than
    # selecting them from a prefiltered union. Check both cubic bounds.
    max_e=int(F(31000)/a.lo(2)); ep={}; rows=[]
    for p in ps:
        ep[p]=[e for e in range(p,max_e+1,p) if all(c.possible_e(e) for c in a.CUB[:2])]
        out=[]
        for even in (False,True):
            candidates=[(m,i) for i,c in enumerate(a.CUB) if (m:=c.margin(p,even)) is not None]
            require(bool(candidates),f'no cubic certificate for {p} {even}')
            m,i=max(candidates); require(m>0,f'nonpositive margin {p} {even}')
            out.extend([i,str(m)])
        rows.append([p,*out,len(ep[p]),';'.join(map(str,ep[p]))])
    es=sorted({e for values in ep.values() for e in values})
    erows=[]
    for e in es:
        bounds=[(b,i) for i,s in enumerate(a.SEMI) if (b:=s.assess(e)) is not None]
        require(bool(bounds),f'no semistable bound {e}')
        bits,i=min(bounds); t=a.terminal(e,bits)
        require(t is not None and not t[2],f'unresolved terminal {e}')
        erows.append([e,i,bits,t[0],t[1],len(t[2])])
    # Independent terminal enumeration for e=263: no CRT wheel, only an
    # arithmetic progression modulo 22 followed by direct modular tests.
    e=263;bits=next(r[2] for r in erows if r[0]==e);X=1<<e;B=1<<bits
    low=a.iroot(X-B-1,3)+1;high=a.iroot(X+B,3)
    mods=(11,31,41,61,71,101,131,151,181,191)
    masks={q:{z for z in range(q) if (pow(z,3,q)-pow(2,e,q))%q in {pow(x,5,q) for x in range(q)}} for q in mods}
    candidates=[]
    for r in range(1,22,2):
        if r%11 not in masks[11]:continue
        for z in range(low+(r-low)%22,high+1,22):
            if all(z%q in masks[q] for q in mods[1:]):candidates.append(z)
    require(len(candidates)==next(r[4] for r in erows if r[0]==e),'terminal count mismatch')
    for z in candidates:
        d=abs(z**3-X);x=a.iroot(d,5)
        require(not(x>=3 and x%2 and x**5==d),'actual fifth power')
    with (ROOT/'signatures.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['p','odd_weight_index','odd_margin_exact','even_nonpure_weight_index','even_nonpure_margin_exact','pure_e_count','pure_e']);w.writerows(rows)
    with (ROOT/'pure_exponents.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['e','semistable_weight_index','bits_upper','cube_interval_count','modular_survivors','hits']);w.writerows(erows)
    print('Prime enumeration (independent sieve):',len(ps))
    print('Positive odd and even nonpure margins:',2*len(ps))
    print('Maximum e before filtering:',max_e)
    print('Pure exponent union:',len(es))
    print('Independent e=263 progression survivors:',len(candidates))
    print('All arithmetic checks passed. Conditional conclusion: p <= 257.')
if __name__=='__main__':main()
