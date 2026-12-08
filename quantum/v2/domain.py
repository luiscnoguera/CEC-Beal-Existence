#!/usr/bin/env python3
"""Reference complete decoder for all canonical branches; not a quantum-width claim."""
from math import gcd
from itertools import product
from crt_compact import plan,decode_u
from coverage import height,bands

def boxes(signature,H,rhs_slot):
    c,a,b=signature
    for i,l,h in bands(c,a,b,H,rhs_slot):yield i,l,h,plan(c,a,i)[3]

def branch_size(signature,H,rhs_slot):return sum(C*((1<<(h+1))-(1<<l)) for i,l,h,C in boxes(signature,H,rhs_slot))
def signs(rhs_slot):return ((1,1),(1,-1),(-1,1))[rhs_slot]

def branch_height(signature,rhs_slot):
    exps=list(signature);t=exps.pop(rhs_slot);return height(*exps,t)

def decode(signature,rhs_slot,index,H=None):
    if H is None:H=branch_height(signature,rhs_slot)
    if index<0:return None
    c,a,b=signature;s1,s2=signs(rhs_slot)
    for i,l,h,C in boxes(signature,H,rhs_slot):
        size=C*((1<<(h+1))-(1<<l))
        if index>=size:index-=size;continue
        v,k=divmod(index,C);v+=1<<l
        u=decode_u(c,a,b,i,v,s1,s2,k)
        return None if u is None else (u,v)
    return None

def iroot(n,e):
    if n<0:raise ValueError('nonnegative input required')
    lo=0;hi=1<<((n.bit_length()+e-1)//e+1)
    while hi-lo>1:
        m=(lo+hi)//2
        if m**e<=n:lo=m
        else:hi=m
    return lo

def predicate(signature,rhs_slot,index,H=None):
    pair=decode(signature,rhs_slot,index,H)
    if pair is None:return False
    u,v=pair;c,a,b=signature;s1,s2=signs(rhs_slot)
    if gcd(u,v)!=1:return False
    F=s1*u**a+s2*v**b
    if F<2**c:return False
    w=iroot(F,c)
    return w>=2 and w**c==F

def main():
    # Independent check of the decoder's finite dyadic supersets, using a
    # direct scan solely for small regression tests, never for construction.
    for sig,H in [((2,2,2),15),((3,4,5),27),((3,5,7),32)]:
        c,a,b=sig
        for slot in range(3):
            N=branch_size(sig,H,slot);s1,s2=signs(slot)
            pairs=[x for k in range(N) if (x:=decode(sig,slot,k,H)) is not None]
            assert len(pairs)==len(set(pairs))
            valid=[];L=H*1000000//693147
            for u in range(2,1<<(L//(2*a)+1)):
                for v in range(2,1<<(L//(2*b)+1)):
                    i=u.bit_length()-1;j=v.bit_length()-1
                    if not any(ii==i and l<=j<=h for ii,l,h in bands(c,a,b,H,slot)):continue
                    F=s1*u**a+s2*v**b
                    if F>=2**c and gcd(u,v)==1 and iroot(F,c)**c==F:valid.append((u,v))
            actual=[decode(sig,slot,k,H) for k in range(N) if predicate(sig,slot,k,H)]
            assert sorted(actual)==sorted(valid)
    # A regression against actual primitive solutions, independent of the boxes.
    # 2^L0 <= exp(H) since log2 < 0.693148; all such triples must be covered.
    for sig in [(2,2,2),(2,2,3),(2,3,3),(3,4,5),(3,5,7)]:
        c,a,b=sig
        for slot in range(3):
            s1,s2=signs(slot)
            for u,v in product(range(2,25),repeat=2):
                F=s1*u**a+s2*v**b
                if F<2**c:continue
                w=iroot(F,c)
                if w**c!=F:continue
                P=u**a*v**b*w**c
                H=(P.bit_length()*693148+999999)//1000000
                i=u.bit_length()-1;j=v.bit_length()-1
                assert any(ii==i and l<=j<=h for ii,l,h in bands(c,a,b,H,slot)),(sig,slot,u,v,H)
    print('Complete global index decoder and exact root predicate: 9 independent small-branch checks passed; actual-height regression passed.')
if __name__=='__main__':main()
