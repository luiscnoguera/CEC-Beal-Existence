#!/usr/bin/env python3
"""Certified continuous dyadic projection: upper bounds on complete pair domains."""
from itertools import combinations,product
from fractions import Fraction
from math import log10, gcd
import csv,random,json,sys
from pathlib import Path

def inequalities(e,L,dom):
    a=[]
    for i in range(3):
        v=[0]*3;v[i]=-1;a.append((tuple(v),-1))
        v=[0]*3;v[i]=2*e[i];a.append((tuple(v),L+1))
    a.append((e,L))
    for i in (0,1):
        v=[0]*3;v[i]=e[i];v[2]=-e[2];a.append((tuple(v),e[2]-1))
    v=[0]*3;v[2]=e[2];v[dom]=-e[dom];a.append((tuple(v),e[dom]))
    return a

def project(rows,k):
    p=[(a,b) for a,b in rows if a[k]>0];n=[(a,b) for a,b in rows if a[k]<0];z=[(a,b) for a,b in rows if a[k]==0]
    for a,b in p:
        for c,d in n:
            v=tuple(-c[k]*x+a[k]*y for x,y in zip(a,c));rhs=-c[k]*b+a[k]*d
            g=gcd(*v,rhs)
            z.append((tuple(x//g for x in v),rhs//g) if g else (v,rhs))
    return z

def interval(rows,i,j,x,L,e):
    lo=1;hi=(L+1)//(2*e[j])
    for a,b in rows:
        d=b-a[i]*x;c=a[j]
        if c>0:hi=min(hi,d//c)
        elif c<0:lo=max(lo,-((-d)//c))
        elif d<0:return None
        if lo>hi:return None
    return lo,hi

def bands(e,L,i,j):
    k=3-i-j;ps=[project(inequalities(e,L,d),k) for d in (0,1)]
    for x in range(1,(L+1)//(2*e[i])+1):
        ranges=sorted(v for rows in ps if (v:=interval(rows,i,j,x,L,e)) is not None)
        union=[]
        for a,b in ranges:
            if union and a<=union[-1][1]+1:union[-1]=(union[-1][0],max(b,union[-1][1]))
            else:union.append((a,b))
        for a,b in union:yield x,a,b

def count(e,L,i,j):return sum((1<<x)*((1<<(b+1))-(1<<a)) for x,a,b in bands(e,L,i,j))
def log10_int(n):
    if not n:return None
    k=max(0,n.bit_length()-53);return log10(n>>k)+k*log10(2)

def main():
    rng=random.Random(56);nchecks=0
    for _ in range(100):
        e=tuple(rng.randrange(2,8) for _ in range(3));L=rng.randrange(12,45)
        for i,j in combinations(range(3),2):
            bs={(x,y) for x,a,b in bands(e,L,i,j) for y in range(a,b+1)}
            for d in product(*(range(1,(L+1)//(2*z)+1) for z in e)):
                if any(all(sum(a*h for a,h in zip(v,d))<=rhs for v,rhs in inequalities(e,L,dom)) for dom in (0,1)):
                    assert (d[i],d[j]) in bs
            nchecks+=1
    print('Projection coverage: 300 independently enumerated dyadic tests passed.',flush=True)
    src=Path(__file__).with_name('v3_plan.csv');rows=[];T=V=0
    for a in csv.DictReader(src.open()):
        e=tuple(map(int,a['exponents'].split('-')));H=int(a['H']);L=H*1000000//693147
        N,i,j=min((count(e,L,i,j),i,j) for i,j in combinations(range(3),2))
        T+=N;V+=1<<int(a['discrete_log2_tiles'])
        rows.append(dict(signature=a['signature'],rhs_slot=a['rhs_slot'],exponents=a['exponents'],pair=f'{i}-{j}',pair_index_bits=(N-1).bit_length() if N else 0,log10_pair_upper=log10_int(N),v3_tile_log10=int(a['discrete_log2_tiles'])*log10(2)))
    with open('projected_plan.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    out=dict(rows=len(rows),signatures=len(set(r['signature'] for r in rows)),total_pair_upper_log10=log10_int(T),v3_total_tiles_log10=log10_int(V),max_pair_index_bits=max(r['pair_index_bits'] for r in rows),orientations_pair_bits_le_400=sum(r['pair_index_bits']<=400 for r in rows))
    print(json.dumps(out,indent=2),flush=True);Path('projection_summary.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
