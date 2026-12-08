#!/usr/bin/env python3
"""Exact finite arithmetic invariants. Standard library, no witness readout."""
from math import gcd, prod
from collections import Counter
from itertools import product
import csv, time, random

def floor_root(n,e):
    if n<0:return -1
    lo=0;hi=1<<((n.bit_length()+e-1)//e)
    if hi**e<=n:return hi
    while hi-lo>1:
        m=(hi+lo)//2
        if m**e<=n:lo=m
        else:hi=m
    return lo

def ceil_root(n,e):
    if n<=0:return 0
    r=floor_root(n,e);return r+(r**e!=n)

def tighten(exps,limits):
    r,s,t=exps;X,Y,Z=limits
    while min(X,Y,Z)>=2:
        q=(min(X,floor_root(Z**t-2**s,r)),min(Y,floor_root(Z**t-2**r,s)),min(Z,floor_root(X**r+Y**s,t)))
        if q==(X,Y,Z):return q
        X,Y,Z=q
    return X,Y,Z

def exact_join(exps,limits):
    """Count primitive equalities by monotone intersection; return no witness."""
    B=tighten(exps,limits)
    if min(B)<2:return 0,0,B
    outer=min(range(3),key=lambda i:B[i]);i,j=[k for k in range(3) if k!=outer]
    signs=(1,1,-1);ei,ej=exps[i],exps[j];steps=hits=0
    k=-signs[j]*signs[i]
    for a in range(2,B[outer]+1):
        A=-signs[outer]*signs[i]*a**exps[outer]
        u=2;v=2 if k==1 else B[j]
        while u<=B[i] and 2<=v<=B[j]:
            left=u**ei;right=A+k*v**ej;steps+=1
            if left==right:
                if gcd(a,u)==1:hits+=1
                u+=1;v+=k
            elif left<right:u=max(u+1,ceil_root(right,ei))
            elif k==1:v=max(v+1,ceil_root(left-A,ej))
            else:v=min(v-1,floor_root(A-left,ej))
    return hits,steps,B

def brute(exps,B):
    r,s,t=exps
    return sum(x**r+y**s==z**t and gcd(x,y)==1 for x,y,z in product(*(range(2,b+1) for b in B)))

def histogram(e,B,M,lower=2):
    h=[0]*M
    for a in range(M):
        n=(B-a)//M-(lower-1-a)//M
        if n:h[pow(a,e,M)]+=n
    return h

def pack(h,w):return int.from_bytes(b''.join(x.to_bytes(w,'little') for x in h),'little')

def modular_count(exps,B,M):
    """Cyclic convolution coefficient; without gcd, hence an upper bound."""
    h1,h2,h3=[histogram(e,b,M) for e,b in zip(exps,B)]
    w=max(1,(((B[0]-1)*(B[1]-1)).bit_length()+7)//8)
    raw=(pack(h1,w)*pack(h2,w)).to_bytes((2*M-1)*w,'little')
    conv=[int.from_bytes(raw[i*w:(i+1)*w],'little') for i in range(2*M-1)]
    return sum(h3[i]*(conv[i]+(conv[i+M] if i+M<len(conv) else 0)) for i in range(M))

def primitive_local(exps,q):
    h=[Counter(pow(x,e,q) for x in range(q)) for e in exps]
    return sum(a*b*h[2].get((i+j)%q,0) for i,a in h[0].items() for j,b in h[1].items())-1

def main():
    rng=random.Random(1729)
    for _ in range(200):
        es=tuple(rng.randrange(2,8) for _ in range(3));B=tuple(rng.randrange(2,13) for _ in range(3))
        assert exact_join(es,B)[0]==brute(es,B),(es,B)
        M=rng.randrange(2,25)
        c=sum((x**es[0]+y**es[1]-z**es[2])%M==0 for x,y,z in product(*(range(2,b+1) for b in B)))
        assert modular_count(es,B,M)==c,(es,B,M)
    print('200 exact join and 200 convolution tests vs independent brute force passed.',flush=True)
    rows=[]
    for es,lim in [((2,2,2),200),((3,3,3),200),((3,5,7),200),((3,5,7),2000),((3,4,11),10000),((4,7,293),10000)]:
        B=(lim,)*3;start=time.perf_counter();count,steps,T=exact_join(es,B);elapsed=time.perf_counter()-start
        rows.append(dict(signature='-'.join(map(str,es)),bound=lim,box=prod(b-1 for b in B),tightened='-'.join(map(str,T)),comparisons=steps,primitive_count=count,seconds=round(elapsed,6)))
        print(rows[-1],flush=True)
    with open('join_results.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    es=(3,5,7);B=(10000,)*3;total=prod(b-1 for b in B);modrows=[]
    for M in (2,6,30,210,2310,30030):
        start=time.perf_counter();n=modular_count(es,B,M);elapsed=time.perf_counter()-start
        row=dict(M=M,local_matches=n,box=total,fraction=n/total,seconds=round(elapsed,6));modrows.append(row);print(row,flush=True)
    with open('modular_results.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=modrows[0].keys());w.writeheader();w.writerows(modrows)
    M=210;B=tuple(1+M*(1<<1000) for _ in range(3));n=modular_count(es,B,M)
    assert n==modular_count(es,(M+1,)*3,M)*(1<<3000)
    print('1000-bit repeated-period factorization verified (not global equality).',flush=True)
if __name__=='__main__':main()
