#!/usr/bin/env python3
"""Complete mixed-radix CRT parametrization of two-base candidates.
No answer to the Diophantine equation is used to build the residue lists.
For distinct c,a with a odd prime, choose primes q=1 mod c and gcd(a,q-1)=1.
Each local list has size 1+(q-1)/c. For a=4,c=3, exact bitset
intersection gives a safe uniform radix for both signs.
"""
from math import gcd
from functools import lru_cache
from itertools import product
from pathlib import Path
from collections import Counter
from coverage import signatures,height,prime,bands
import csv

@lru_cache(None)
def primes_for(c,a,limit=30000):
    return tuple(q for q in range(c+1,limit+1,c) if (a==4 and c==3 or gcd(a,q-1)==1) and prime(q))

@lru_cache(None)
def radix(q,c,a):
    if gcd(a,q-1)==1:return 1+(q-1)//c
    assert (c,a)==(3,4)
    A=sum(1<<w for w in {pow(u,a,q) for u in range(1,q)})
    B=sum(1<<w for w in {pow(u,c,q) for u in range(q)})
    mask=(1<<q)-1;d=gcd(a,q-1)
    # Negative sign yields the same maximum, since cubes are closed under negation.
    return max(d*(B & (((A<<v)|(A>>(q-v)))&mask)).bit_count()+((B>>v)&1) for v in range(q))

@lru_cache(None)
def plan(c,a,i):
    M=R=1;qs=[];L=1<<i
    for q in primes_for(c,a):
        if M*q>L:break
        r=radix(q,c,a)
        if r>=q:continue
        M*=q;R*=r;qs.append(q)
    return tuple(qs),M,R,((L+M-1)//M)*R

def choices(q,c,a,b,v,s1,s2):
    # Need s1*u^a+s2*v^b to be a c-th power modulo q.
    P={pow(z,c,q) for z in range(q)}
    # s1 is its own inverse (+/-1); exponent a invertible mod q-1.
    shift=s2*pow(v,b,q)
    if gcd(a,q-1)==1:
        inv=pow(a,-1,q-1)
        return sorted(pow((s1*(w-shift))%q,inv,q) for w in P)
    return [u for u in range(q) if (s1*pow(u,a,q)+shift)%q in P]

def decode_u(c,a,b,i,v,s1,s2,k):
    qs,M,R,C=plan(c,a,i)
    if not 0<=k<C:return None
    quotient,k=divmod(k,R);r=0;m=1
    for q in qs:
        rr=choices(q,c,a,b,v,s1,s2);k,d=divmod(k,radix(q,c,a))
        assert len(rr)<=radix(q,c,a)
        if d>=len(rr):return None
        r+=m*((rr[d]-r)*pow(m,-1,q)%q);m*=q
    assert k==0 and m==M
    low=1<<i;u=low+(r-low)%M+quotient*M
    return u if u<2*low else None

def compressed_bits(c,a,b,H,slot):
    N=old=0
    for i,l,h in bands(c,a,b,H,slot):
        vs=(1<<(h+1))-(1<<l)
        N+=plan(c,a,i)[3]*vs;old+=(1<<i)*vs
    return (N-1).bit_length() if N else 0,(old-1).bit_length() if old else 0

def main():
    # Test coverage and absence of duplicate candidates, independently of CRT decoder.
    checks=0
    for (c,a),b,i,v,s1,s2 in product(((3,4),(3,5),(3,7),(4,5),(4,7)),(11,),(4,6,8),range(2,7),(-1,1),(-1,1)):
        qs,M,R,C=plan(c,a,i)
        actual=[u for k in range(C) if (u:=decode_u(c,a,b,i,v,s1,s2,k)) is not None]
        expected=[u for u in range(1<<i,1<<(i+1)) if all((s1*pow(u,a,q)+s2*pow(v,b,q))%q in {pow(z,c,q) for z in range(q)} for q in qs)]
        assert sorted(actual)==expected,(c,a,b,i,v,s1,s2)
        checks+=1
    print('CRT mixed-radix decoding: exact coverage in',checks,'independent small tests')
    S=[s for s in signatures() if s[:2]!=(3,5) or s[2]<=257];rows=[]
    for s in S:
        c,a,b=s;values=[]
        for slot,t in enumerate(s):
            rem=list(s);rem.pop(slot);H=height(*rem,t)
            n,old=compressed_bits(c,a,b,H,slot);values.append((t,H,old,n))
        rows.append((s,max(x[2] for x in values),max(x[3] for x in values),values))
    for s in [(3,5,7),(3,5,257),(3,4,11),(4,5,7),(4,7,293),(3,7,661),(3,11,661)]:
        print(s,next(x[1:] for x in rows if x[0]==s))
    print('Fits index budget <=90,<=400:',sum(x[2]<=90 for x in rows),sum(x[2]<=400 for x in rows))
    print('Maximum bit reduction:',max(rows,key=lambda x:x[1]-x[2])[:3])
    print('Smallest compressed worst-orientation index:',min(rows,key=lambda x:x[2])[:3])
    with (Path(__file__).parent/'crt_coverage.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['c','a','b','prior_index_bits','CRT_index_bits','orientations_(rhs,H,old,new)']);w.writerows([(*s,old,n,repr(v)) for s,old,n,v in rows])
if __name__=='__main__':main()
