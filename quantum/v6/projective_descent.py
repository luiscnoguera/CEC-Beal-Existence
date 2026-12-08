#!/usr/bin/env python3
"""Projective permutation covers for inherited CEC V5 signatures.
No construction of arithmetic Belyi models, twist enumeration or Beal decision.
Standard library only. Exact matrices/cycle counts; explicit orbit tests.
"""
from math import gcd,isqrt
from fractions import Fraction
from pathlib import Path
import csv,json
from collections import deque
ROOT=Path(__file__).resolve().parent
I=(1,0,0,1)

def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p::p]=bytes(len(s[p*p::p]))
    return [p for p in range(5,n+1) if s[p]]
def factors(n):
    fs=[];p=2
    while p*p<=n:
        if n%p==0:
            fs.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:fs.append(n)
    return fs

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
def order(a,e,q):return canon(mpow(a,e,q),q)==I and all(canon(mpow(a,e//p,q),q)!=I for p in factors(e))
def det(a,q):return (a[0]*a[3]-a[1]*a[2])%q
def split(e,q):return (q-1)%(2*e)==0
def admissible(es,q):return all(split(e,q) or (q+1)%(2*e)==0 for e in es) and any(split(e,q) for e in es)
def primitive_eigen(e,q):
    assert split(e,q)
    n=2*e
    for g in range(2,q):
        z=pow(g,(q-1)//n,q)
        if all(pow(z,n//p,q)!=1 for p in factors(n)):return z
    raise AssertionError('split eigenvalue')
def nonsplit_trace(e,q):
    assert (q+1)%(2*e)==0
    D=next(d for d in range(2,q) if pow(d,(q-1)//2,q)==q-1)
    def mul2(a,b):return ((a[0]*b[0]+D*a[1]*b[1])%q,(a[0]*b[1]+a[1]*b[0])%q)
    def pow2(a,n):
        b=(1,0)
        while n:
            if n&1:b=mul2(b,a)
            a=mul2(a,a);n//=2
        return b
    n=2*e
    for k in range(q):
        a=pow2((k,1),(q*q-1)//n)
        if all(pow2(a,n//p)!=(1,0) for p in factors(n)):
            assert pow2(a,q+1)==(1,0) and a[1]!=0
            return 2*a[0]%q
    raise AssertionError('nonsplit eigenvalue')
def trace(e,q):
    if split(e,q):
        a=primitive_eigen(e,q);return (a+pow(a,-1,q))%q
    return nonsplit_trace(e,q)
def genus(es,q):
    cycles=[2+(q-1)//e if split(e,q) else (q+1)//e for e in es]
    g=1+Fraction(q+1-sum(cycles),2)
    assert g.denominator==1
    return int(g),cycles
def construct(es,q):
    k=next(i for i,e in enumerate(es) if split(e,q))
    r,s,t=es[k:]+es[:k];a=primitive_eigen(r,q);ai=pow(a,-1,q)
    T,U=trace(s,q),trace(t,q)
    x=(U-ai*T)*pow((a-ai)%q,-1,q)%q;y=(T-x)%q
    A=(a,0,0,ai);B=(x,1,(x*y-1)%q,y);AB=mul(A,B,q);C=(AB[3],-AB[1]%q,-AB[2]%q,AB[0])
    assert B[2]!=0
    assert canon(mul(A,B,q),q)!=canon(mul(B,A,q),q)
    M=(A,B,C);M=M[3-k:]+M[:3-k] if k else M
    assert all(det(a,q)==1 and order(a,e,q) for a,e in zip(M,es)) and mul(mul(M[0],M[1],q),M[2],q)==I
    return M
def act(a,x,q):
    u,v,w,z=a
    if x==q:return q if w==0 else u*pow(w,-1,q)%q
    d=(w*x+z)%q
    return q if d==0 else (u*x+v)*pow(d,-1,q)%q
def verify_action(M,q,cycles):
    perms=[[act(a,x,q) for x in range(q+1)] for a in M]
    assert all(len(set(p))==q+1 for p in perms)
    assert all(perms[0][perms[1][perms[2][i]]]==i for i in range(q+1))
    seen={0};todo=deque([0])
    while todo:
        x=todo.popleft()
        for p in perms[:2]:
            y=p[x]
            if y not in seen:seen.add(y);todo.append(y)
    assert len(seen)==q+1
    for p,n in zip(perms,cycles):
        visited=set();c=0
        for x in range(q+1):
            if x in visited:continue
            c+=1
            while x not in visited:visited.add(x);x=p[x]
        assert c==n
def main():
    old=list(csv.DictReader((ROOT/'v5_triangle_plan.csv').open()));assert len(old)==437
    ps=primes(max(int(x['q']) for x in old));rows=[]
    for a in old:
        es=tuple(map(int,a['signature'].split('-')))
        assert gcd(es[0],es[1]*es[2])==1 and max(es)>=7
        q=next(q for q in ps if q<=int(a['q']) and admissible(es,q) and genus(es,q)[0]>=2)
        g,cy=genus(es,q);M=construct(es,q)
        verify_action(M,q,cy)
        rows.append(dict(signature=a['signature'],q=q,degree=q+1,genus=g,sheet_bits=q.bit_length(),v5_regular_degree=a['ambient_order'],v5_split_q=a['q'],cycles=';'.join(map(str,cy)),split=';'.join(str(int(split(e,q))) for e in es),A=M[0],B=M[1],C=M[2]))
    with (ROOT/'projective_plan.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    result=dict(signatures=len(rows),explicit_action_checks=len(rows),max_q=max(r['q'] for r in rows),min_genus=min(r['genus'] for r in rows),max_genus=max(r['genus'] for r in rows),max_degree=max(r['degree'] for r in rows),max_sheet_bits=max(r['sheet_bits'] for r in rows),total_sheet_count=sum(r['degree'] for r in rows),improved_q=sum(r['q']<int(r['v5_split_q']) for r in rows),degree_le_100=sum(r['degree']<=100 for r in rows),degree_le_1000=sum(r['degree']<=1000 for r in rows),examples=[r for r in rows if r['signature'] in ['3-5-7','3-5-11','3-4-11','3-5-257','4-7-293']],warning='Sheet labels are not arithmetic field/twist labels; no bound on time or number of fields.')
    print(json.dumps(result,indent=2));(ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
