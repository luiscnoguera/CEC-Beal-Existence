from math import isqrt
from fractions import Fraction
from itertools import permutations
from collections import Counter
import csv
from pathlib import Path

def prime(p): return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def signatures():
    # Zhou II, Theorem A, after reducing every exponent to 4 or an odd prime.
    S=set()
    for a,b,low,high in [(4,5,7,303),(4,7,7,303),(3,4,11,113),(3,5,7,3677),(3,7,11,667),(3,11,11,667),(3,13,14,29),(3,17,18,29)]:
        S.update((a,b,p) for p in range(low,high+1) if prime(p))
    return sorted(S)

def height(r,s,t):
    # Zhou I, Thm 4.4, Table 1. Choose the tightest applicable bound.
    m=min(r,s)
    H=24626
    if min(r,s,t)>=4:H=min(H,2283)
    if min(r,s,t)>=5:H=min(H,907)
    if min(r,s,t)>=6:H=min(H,697)
    if min(r,s,t)>=7:H=min(H,635)
    if min(r,s,t)>=8:H=min(H,573)
    if m==3 and t==4:H=min(H,14750)
    if m==3 and t>=5:H=min(H,6648)
    if m==4 and t==3:H=min(H,7254)
    if m>=5 and t==3:H=min(H,3406)
    return H

def bands(c,a,b,H,slot):
    # Certified dyadic boxes; orientation matters. All bases >= 2.
    L=H*1000000//693147
    for i in range(1,(L+1)//(2*a)+1):
        lo=1;hi=min((L-c-a*i)//b,(L+1)//(2*b))
        if slot==0:
            intervals=[(lo,min(hi,(L-2*a*i)//b,(L-a*i)//(2*b)))]
        elif slot==1:
            # u^a is RHS. One of the other powers is at least half of it.
            hi=min(hi,(a*(i+1)-1)//b)
            intervals=[(lo,min(hi,(L+1-2*a*i)//b)),(max(lo,(a*i+b-1)//b-1),hi)]
        elif slot==2:
            # v^b is RHS, with the symmetric half-size disjunction.
            lo=max(lo,a*i//b)
            intervals=[(lo,min(hi,(L+1-a*i)//(2*b))),(lo,min(hi,a*(i+1)//b))]
        else:raise ValueError(slot)
        merged=[]
        for l,h in sorted(intervals):
            if l>h:continue
            if merged and l<=merged[-1][1]+1:merged[-1]=(merged[-1][0],max(h,merged[-1][1]))
            else:merged.append((l,h))
        for l,h in merged:yield i,l,h

def bits(c,a,b,H,slot):
    N=sum((1<<i)*((1<<(h+1))-(1<<l)) for i,l,h in bands(c,a,b,H,slot))
    return (N-1).bit_length() if N else 0

def main():
    lo=2*sum((Fraction(1,3)**(2*j+1)/ (2*j+1) for j in range(10)),Fraction(0))
    assert lo>Fraction(693147,1000000)
    S=signatures(); T=[s for s in S if s[:2]!=(3,5) or s[2]<=257]
    print('canonical before/after:',len(S),len(T))
    print('groups before:', sorted(Counter(s[:2] for s in S).items()))
    print('groups after:', sorted(Counter(s[:2] for s in T).items()))
    rows=[]
    for s in T:
        c,a,b=s; by=[]
        for slot,t in enumerate(s):
            r=list(s);r.pop(slot)
            H=height(*r,t)
            n=bits(c,a,b,H,slot)
            by.append((t,H,n))
        rows.append((s,max(n for t,H,n in by),by))
    for s in [(3,5,7),(3,5,257),(3,4,11),(4,5,7),(3,7,661),(3,11,661)]:
        print(s,next((x[1:] for x in rows if x[0]==s),None))
    print('max dyadic candidate-index bits by signature:',max(rows,key=lambda x:x[1]))
    print('within 90 or 400 index bits only:',sum(x[1]<=90 for x in rows),sum(x[1]<=400 for x in rows))
    print('min index bound:',min(rows,key=lambda x:x[1]))
    with (Path(__file__).parent/'coverage.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['c','a','b','max_index_bits_one_orientation','orientations_(rhs,height,index_bits)']);w.writerows([(*s,n,repr(by)) for s,n,by in rows])
if __name__=='__main__':main()
