#!/usr/bin/env python3
"""Finite triangle-group images, not a decision oracle for generalized Fermat.
Input signatures are inherited conditional V3 data. Standard library only.
"""
import csv, json, math
from pathlib import Path
from fractions import Fraction
from collections import deque

I=(1,0,0,1)
def prime(n):
    return n>=2 and (n==2 or n%2 and all(n%d for d in range(3,math.isqrt(n)+1,2)))
def factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

def mul(a,b,q):
    x,y,z,w=a;u,v,s,t=b
    return ((x*u+y*s)%q,(x*v+y*t)%q,(z*u+w*s)%q,(z*v+w*t)%q)
def mpow(a,n,q):
    b=I
    while n:
        if n&1:b=mul(b,a,q)
        a=mul(a,a,q);n//=2
    return b

def canon(a,q):return min(a,tuple(-v%q for v in a))
def projective_order(a,e,q):
    return canon(mpow(a,e,q),q)==I and all(canon(mpow(a,e//p,q),q)!=I for p in factors(e))
def det(a,q):return (a[0]*a[3]-a[1]*a[2])%q

def construct(es):
    r,s,t=es;L=2*math.lcm(*es);k=1
    while not prime(q:=k*L+1):k+=1
    fs=factors(q-1)
    g=next(a for a in range(2,q) if all(pow(a,(q-1)//p,q)!=1 for p in fs))
    al,be,ga=(pow(g,(q-1)//(2*e),q) for e in es)
    ai,bi,gi=(pow(a,-1,q) for a in (al,be,ga))
    T= (be+bi)%q;U=(ga+gi)%q
    x=(U-ai*T)*pow((al-ai)%q,-1,q)%q;y=(T-x)%q
    A=(al,0,0,ai);B=(x,1,(x*y-1)%q,y);AB=mul(A,B,q);C=(AB[3],-AB[1]%q,-AB[2]%q,AB[0])
    assert all(det(M,q)==1 and projective_order(M,e,q) for M,e in zip((A,B,C),es))
    assert mul(AB,C,q)==I and canon(mul(A,B,q),q)!=canon(mul(B,A,q),q)
    G=q*(q*q-1)//2
    return q,A,B,C,G

def small_nonsplit(es,q):
    """Search companion traces and solve two trace constraints; small q only."""
    traces=[]
    for e in es:
        traces.append(next(t for t in range(q) if projective_order((0,q-1,1,t),e,q)))
    a,b,c=traces;A=(0,q-1,1,a)
    for x in range(q):
        for y in range(q):
            z=(y+a*(b-x)-c)%q;B=(x,y,z,(b-x)%q)
            if det(B,q)==1 and canon(mul(A,B,q),q)!=canon(mul(B,A,q),q):
                D=mul(A,B,q);C=(D[3],-D[1]%q,-D[2]%q,D[0]);assert all(projective_order(M,e,q) for M,e in zip((A,B,C),es));return A,B,C
    raise ValueError('no matrix triple found')

def group_size(A,B,q):
    seen={I};todo=deque([I])
    while todo:
        X=todo.popleft()
        for Y in (A,B):
            Z=canon(mul(X,Y,q),q)
            if Z not in seen:seen.add(Z);todo.append(Z)
    return len(seen)

def ratio_test():
    # Reduced positive ratio u/v has a unique primitive term triple.
    # Compare ratio characterization and direct base-domain enumeration.
    from itertools import product
    def root(n,e):
        lo=0;hi=n+1
        while hi-lo>1:
            m=(hi+lo)//2
            if m**e<=n:lo=m
            else:hi=m
        return lo
    B=10;checks=0
    for es in product(range(2,6),repeat=3):
        r,s,t=es;direct={(x**r,z**t) for x,y,z in product(range(2,B+1),repeat=3) if math.gcd(x,y)==1 and x**r+y**s==z**t}
        ratio=set()
        # Restrict ratios to numerator x^r, denominator z^t; test reduced fraction and difference power.
        for x,z in product(range(2,B+1),repeat=2):
            u,v=x**r,z**t
            if not 0<u<v or math.gcd(u,v)!=1:continue
            y=root(v-u,s)
            if 2<=y<=B and y**s==v-u:ratio.add((u,v))
        assert ratio==direct;checks+=1
    return checks

def main():
    import sys
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('signatures.csv')
    sigs=sorted({tuple(map(int,r['signature'].split('-'))) for r in csv.DictReader(path.open())})
    rows=[]
    for es in sigs:
        q,A,B,C,G=construct(es)
        rows.append(dict(signature='-'.join(map(str,es)),q=q,ambient_order=G,ambient_bits=G.bit_length(),A=str(A),B=str(B),C=str(C)))
    with Path(__file__).with_name('triangle_plan.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    q=29;es=(3,5,7);A,B,C=small_nonsplit(es,q);G=group_size(A,B,q);genus=1+Fraction(G,2)*(1-sum(Fraction(1,e) for e in es))
    assert G==q*(q*q-1)//2 and genus.denominator==1
    out={'signature_count':len(rows),'max_q':max(r['q'] for r in rows),'max_ambient_bits':max(r['ambient_bits'] for r in rows),'min_ambient_bits':min(r['ambient_bits'] for r in rows),'ratio_regression_cases':ratio_test(),'small_example':{'signature':es,'q':q,'A':A,'B':B,'C':C,'group_order':G,'regular_cover_genus':int(genus),'group_label_bits':(G-1).bit_length()},'warning':'finite monodromy labels are NOT rational-point or twist labels; no existence-equivalent low-rank oracle has been constructed'}
    print(json.dumps(out,indent=2));Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
