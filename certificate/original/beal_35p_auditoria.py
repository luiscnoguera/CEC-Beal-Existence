#!/usr/bin/env python3
"""Exact arithmetic audit of signature (3,5,p), p>=263.
Conditional on the IUT estimates in Zhou, arXiv:2510.05448v1:
Corollary 1.7 and (2.1), Lemma 4.1 (4.1),(4.2), Proposition 4.4(i),
volume constants in Lemmas 2.6, 4.5, 4.6. No quantum hardware or LP needed.
All signs covered by the signed equation +/-x^5 +/-y^p=z^3.
For pure powers of 2 the semistable j denominator has 2-adic valuation
2e-8>0, hence is not among the exceptional j values in Lemma 2.1.
"""
from fractions import Fraction as F
from math import isqrt,lcm
from itertools import combinations
from functools import lru_cache
L=(17,19,23,29,31); L3=(*L,37)
A=(978,1041,1178,1389,1475); B=(403,425,472,544,578)
C=dict(zip(L3,(156,164,182,210,219,248)))
Q=(0,2,3,*L); Q3=(0,3,*L3)
logs={}
for q in (2,3,5,*L3):
    t=F(q-1,q+1); n=240
    s=2*sum((t**(2*j+1)/(2*j+1) for j in range(n)),F(0))
    u=s+2*t**(2*n+1)/((2*n+1)*(1-t*t))
    logs[q]=(F((s*100000).__floor__(),100000),F((u*100000).__ceil__(),100000))
logs[0]=logs[5]  # generic primes >=5
lo=lambda q:logs[q][0]
hi=lambda q:logs[q][1]

def prime(n):return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
def cubic_weights(typ,alt=False):
    if alt:return {(2,0,17):4,(2,0,19):10,(2,0,29):10,(2,0,31):10,(typ,1,17):21,(typ,1,23):30}
    return {(2,0,19):5,(2,0,23):10,(2,0,29):10,(2,0,31):10,(typ,1,17):30,(typ,1,19):19}
def scaled_terms(weights):
    rows=[]
    for (k,o,l),w in weights.items():
        w=F(w); a=6*F(l*l+5*l,l*l+l-12)*(1-F(1,(12 if k==1 else 4)*l)); c=(A if k==1 else B)[L.index(l)]
        rows.append((k,o,l,w,w*a,w*c))
    D=lcm(*(v.denominator for row in rows for v in row[3:]));
    return D,[(k,o,l,int(w*D),int(a*D),int(c*D)) for k,o,l,w,a,c in rows]

def cost(rows,p,side,q,v):
    s=0
    for k,o,l,w,a,c in rows:
        m=((15 if o==0 else 5) if side==0 else (p if o==0 else 3*p))*v-3*(q==3)
        # 4.1 constant includes log(6l). 4.2 constant covers log(6)
        # and 6Vol(R2), with Vol(R3)<=Vol(R2); charge log(l) separately.
        if q not in (2,3) and not(k==1 and q==l):s-=a
        if q!=l and (k==1 or q!=2) and m%l:s+=w*m
    return s

def mincost(rows,p,side,q):
    lim=(F(31000)/((15 if side==0 else p)*lo(q))).__floor__()
    return min(cost(rows,p,side,q,v) for v in range(1,lim+1))

class Cubic:
    def __init__(self,weights):
        self.D,self.rows=scaled_terms(weights)
        self.loss={q:max(0,-mincost(self.rows,7,0,q)) for q in Q}
        assert self.loss[0]==0
    def rhs(self,even):
        return sum(r[-1] for r in self.rows)+sum(v*hi(q) for q,v in self.loss.items() if q and not(even and q==2))
    def margin(self,p,even):
        ys={q:mincost(self.rows,p,1,q) for q in Q if even or q!=2}
        if min(ys.values())<0:return None
        lower=min(v*lo(q) for q,v in ys.items() if q!=2)+(ys[2]*lo(2) if even else 0)
        return (lower-self.rhs(even))/self.D
    def possible_e(self,e):return cost(self.rows,e,1,2,1)*lo(2)<=self.rhs(True)

# Positive rational weights selected by linear programming in earlier experiments,
# then independently checked here for every valuation, with no float arithmetic.
CUB=[Cubic(cubic_weights(t,alt)) for t in (1,2) for alt in (False,True)]
CUB += [Cubic({(2,0,17):F('92099/400000'),(2,0,29):F('12569/10000000'),(2,1,19):F('5234071/10000000'),(2,1,23):F('490177/2000000')}),
        Cubic({(1,1,19):F('5259979/10000000'),(1,1,23):F('292221/10000000'),(2,0,17):F('2340501/10000000'),(2,0,29):F('6357/5000000'),(2,1,23):F('1047293/5000000')})]

class Semi:
    def __init__(self,weights,a,b):
        self.weights={q:F(w) for q,w in weights.items()};self.a=F(a);self.b=F(b)
        assert self.a>=5*self.b/3 and self.b>=0
        rows=[(l,w,w*3*F(l*l+5*l,l*l+l-12)*(1-F(1,3*l))) for l,w in self.weights.items()]
        D=lcm(self.a.denominator,self.b.denominator,*(v.denominator for _,w,c in rows for v in (w,c)))
        rr=[(l,int(w*D),int(c*D)) for l,w,c in rows]; aa=int(self.a*D);bb=int(self.b*D)
        losses={}
        for q in Q3:
            loss=0
            for m,lim,target in ((5,2066,aa),(3,10334,-bb)):
                # Coefficients for prime q of valuation v, folding q=l into C_l.
                for v in range(1,lim+1):
                    z=sum((w*m*v if v%l else 0)-c for l,w,c in rr if q!=l)
                    loss=max(loss,target*v-z)
            losses[q]=F(loss,D)
        self.valid=losses[0]==0
        self.R=sum(w*C[l] for l,w in self.weights.items())+sum(losses[q]*hi(q) for q in Q3 if q)
    def assess(self,e):
        if not self.valid:return None
        P=sum(w*(e-4) for l,w in self.weights.items() if (e-4)%l)
        # a log x - b log z + P log 2 <= R.  z^3 <= x^5 + 2^e.
        H=self.R-P*lo(2)+self.b*F(e+1,3)*hi(2)
        # Large x branch excluded if (a*e/5+P-b*(e+1)/3)log2 > R.
        coeff=P+self.a*F(e,5)-self.b*F(e+1,3)
        if coeff<=0 or coeff*lo(2)<=self.R:return None
        # Thus x^5 < 2^e and log x <= H/a.
        if H<0:return -1
        return (5*H/(self.a*lo(2))).__ceil__()

def fw(a,b):return dict(zip(L3,map(F,a))),F(999998,1000000),F(b)
raw=[(['1561359/5000000','1004179/10000000','125801/1250000','125801/1250000','125801/1250000','0'],'858451/2000000'),
     (['209571/500000','551329/5000000','1008221/10000000','1008221/10000000','1008221/10000000','0'],'51513/100000'),
     (['3035061/10000000','2012951/10000000','2015677/10000000','2015677/10000000','0','0'],'2722817/5000000'),
     (['0','1938257/5000000','1003287/10000000','1005603/10000000','100559/1000000','100559/1000000'],'4163711/10000000'),
     (['1528693/5000000','178423/625000','398773/2000000','1993719/10000000','24077/10000000','0'],'599991/1000000')]
SEMI=[Semi(*fw(a,b)) for a,b in raw]
assert all(s.valid for s in SEMI)
for k in range(4,7):
    for S in combinations(L3,k):
        A3=sum(3*F(l*l+5*l,l*l+l-12)*(1-F(1,3*l)) for l in S);b=A3-3*k
        for a in (5*b/3,5*k-A3):
            if a>=5*b/3:SEMI.append(Semi(dict.fromkeys(S,1),a,b))

def iroot(n,k):
    assert n>=0
    a,b=0,1<<((n.bit_length()+k-1)//k)
    while a<b:
        m=(a+b+1)//2
        if m**k<=n:a=m
        else:b=m-1
    return a

def terminal(e,bits):
    if bits<0:return 0,0,[]
    if bits>=e:return None
    X=1<<e;B=1<<bits;low=iroot(X-B-1,3)+1;high=iroot(X+B,3);N=max(0,high-low+1)
    if N>30_000_000:return None
    if not N:return 0,0,[]
    res=[0];M=1
    for q in (2,11,31,41,61):
        p5={pow(x,5,q) for x in range(q)}
        allowed=[j for j in range(q) if ((low+j)%2 if q==2 else (pow((low+j)%q,3,q)-pow(2,e,q))%q in p5)]
        inv=pow(M,-1,q);res=[a+M*((b-a)*inv%q) for a in res for b in allowed];M*=q
    masks=[]
    for q in (71,101,131,151,181,191):
        p5={pow(x,5,q) for x in range(q)}
        masks.append((q,{j for j in range(q) if (pow((low+j)%q,3,q)-pow(2,e,q))%q in p5}))
    survivors=0;hits=[]
    for a in res:
        for j in range(a,N,M):
            if not all(j%q in r for q,r in masks):continue
            survivors+=1;z=low+j;d=abs(z**3-X);x=iroot(d,5)
            if x>=3 and x%2 and x**5==d:hits.append((x,z))
    return N,survivors,hits

def main():
    ps=[p for p in range(263,3678) if prime(p)]
    Es=[e for e in range(263,(F(31000)/lo(2)).__floor__()+1) if all(c.possible_e(e) for c in CUB[:2])]
    used={e for e in Es if any(e%p==0 for p in ps)}
    print('Prime signatures:',len(ps),'Pure exponents to test:',len(used),flush=True)
    failed=[];done=[]
    pure={}
    for e in sorted(used):
        bounds=[b for s in SEMI if (b:=s.assess(e)) is not None];bits=min(bounds) if bounds else None
        t=terminal(e,bits) if bits is not None else None
        pure[e]=t is not None and not t[2]
        print('e',e,'bits',bits,'terminal',t,'excluded',pure[e],flush=True)
    for p in ps:
        for even in (False,True):
            ms=[m for c in CUB if (m:=c.margin(p,even)) is not None]
            if not ms or max(ms)<=0:failed.append((p,'even_nonpure' if even else 'odd'))
        if not all(pure[e] for e in used if e%p==0):failed.append((p,'pure'))
        if not any(x[0]==p for x in failed):done.append(p)
    print('Complete exclusions:',len(done));print('Unresolved:',failed)
    print('Largest unresolved in audited range:',max((p for p,_ in failed),default=None))
    print('Max remaining exponent if all above excluded:',257 if not failed else max(p for p,_ in failed))

if __name__=='__main__':main()
