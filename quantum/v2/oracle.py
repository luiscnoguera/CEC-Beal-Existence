#!/usr/bin/env python3
"""Small executable gate-level CRT oracle; no solution-table synthesis.
Input registers are three 2-bit integers, representing positive bases 2..5.
QASM uses real-valued rotations for exact ideal amplitude amplification; actual
hardware and angle synthesis are approximate. The finite example is NOT Beal.
"""
from itertools import product
from math import gcd, prod, ceil, asin, sqrt, sin, pi
from pathlib import Path
import argparse

class Circuit:
    def __init__(self): self.g=[]
    def x(self,t): self.g.append(('x',t))
    def h(self,t): self.g.append(('h',t))
    def cx(self,c,t): self.g.append(('cx',c,t))
    def ccx(self,a,b,t): self.g.append(('ccx',a,b,t))
    def mcx(self,controls,t,work):
        """Conjunction of (bit, expected value), using clean reusable work."""
        cs=[c for c,v in controls]; neg=[c for c,v in controls if not v]
        assert len(set(cs+[t]))==len(cs)+1
        assert not set(cs+[t])&set(work)
        for c in neg:self.x(c)
        n=len(cs)
        if n==0:self.x(t)
        elif n==1:self.cx(cs[0],t)
        elif n==2:self.ccx(*cs,t)
        else:
            assert len(work)>=n-2
            a=Circuit();a.ccx(cs[0],cs[1],work[0])
            for j in range(2,n-1):a.ccx(work[j-2],cs[j],work[j-1])
            self.g+=a.g;self.ccx(work[n-3],cs[-1],t);self.g+=a.g[::-1]
        for c in reversed(neg):self.x(c)
    def append(self,c):self.g+=c.g

def mask(reg,v):return [(q,(v>>j)&1) for j,q in enumerate(reg)]

def swap(c,reg,a,b,controls,work):
    # Transposition of two computational basis states along a Gray path.
    path=[a]
    for j in range(len(reg)):
        if (a^b)>>j&1:path.append(path[-1]^(1<<j))
    assert path[-1]==b
    edges=list(zip(path,path[1:]));edges+=edges[-2::-1]
    for u,v in edges:
        j=(u^v).bit_length()-1
        c.mcx(controls+[(q,(u>>i)&1) for i,q in enumerate(reg) if i!=j],reg[j],work)

def shift(c,reg,p,a,controls,work):
    # Cyclic permutation r -> r+a mod p; unused bit patterns fixed.
    visited=set()
    for r in range(p):
        if r in visited:continue
        cycle=[];u=r
        while u not in visited:visited.add(u);cycle.append(u);u=(u+a)%p
        for v in cycle[1:]:swap(c,reg,cycle[0],v,controls,work)

def build(exponents):
    H=max(5**exponents[0]+5**exponents[1],5**exponents[2])
    mods=[]
    for q in (7,11,13,17,19,23,29,31):
        mods.append(q)
        if prod(mods)>H:break
    assert prod(mods)>H
    regs=[list(range(i,i+2)) for i in (0,2,4)]
    w=max(mods).bit_length();res=list(range(6,6+w));flags=list(range(6+w,7+w+len(mods)))
    pred=flags[-1]+1;aux=pred+1;out=pred+2;work=list(range(out+1,out+1+max(4,len(flags)-2,w-1)))
    compute=Circuit()
    for p,flag in zip(mods,flags):
        accum=Circuit()
        for k,(reg,e) in enumerate(zip(regs,exponents)):
            for i in range(4):
                v=pow(i+2,e,p)*(-1 if k==2 else 1)%p
                shift(accum,res,p,v,mask(reg,i),work)
        compute.append(accum);compute.mcx(mask(res,0),flag,work);compute.g+=accum.g[::-1]
    # gcd(x,y) is sufficient after equality. This small local gcd lookup
    # depends only on TWO input bases, not on the equation or solutions.
    for x,y in product(range(4),repeat=2):
        if gcd(x+2,y+2)==1:compute.mcx(mask(regs[0],x)+mask(regs[1],y),flags[-1],work)
    u=Circuit();u.append(compute);u.mcx([(f,1) for f in flags],pred,work);u.g+=compute.g[::-1]
    return u,mods,pred,aux,out,work,work[-1]+1

def run_basis(g,b):
    for name,*q in g:
        if name=='x':b^=1<<q[0]
        elif name=='cx':b^=((b>>q[0])&1)<<q[1]
        elif name=='ccx':b^=((b>>q[0])&(b>>q[1])&1)<<q[2]
        else:raise ValueError(name)
    return b

def params(N,t):
    # Choose j such that target theta <= asin(sqrt(t/N)).
    j=max(1,ceil(pi/(4*asin(sqrt(t/N)))-.5))
    theta=pi/(4*j+2);gamma=N*sin(theta)**2/t
    assert 0<gamma<=1+1e-12
    return j,min(gamma,1.)

def probability(N,m,t):
    j,gamma=params(N,t)
    return sin((2*j+1)*asin(sqrt(m*gamma/N)))**2

def qasm_gate(g):
    op,*q=g
    return f'{op} '+','.join(f'q[{i}]' for i in q)+';'

def write_run(exponents,t,path):
    oracle,mods,pred,aux,out,work,n=build(exponents)
    j,gamma=params(64,t);angle=2*asin(sqrt(gamma))
    # Full oracle gate, defined once. All temporary registers return to zero.
    f=path.open('w');f.write('OPENQASM 2.0;\ninclude "qelib1.inc";\n')
    f.write('// Input bases 2..5. Run every t=1..16 for exact ideal OR.\n')
    f.write('// Numerical angles approximate the ideal mathematical rotations.\n')
    f.write('gate oracle '+','.join(f'a{i}' for i in range(n))+' {\n')
    for op,*q in oracle.g:f.write('  '+op+' '+','.join(f'a{i}' for i in q)+';\n')
    f.write('}\n');f.write(f'qreg q[{n}];\ncreg result[1];\n')
    call='oracle '+','.join(f'q[{i}]' for i in range(n))+';\n'
    A=''.join(f'h q[{i}];\n' for i in range(6))+f'ry({angle:.17g}) q[{aux}];\n'
    Ai=f'ry({-angle:.17g}) q[{aux}];\n'+''.join(f'h q[{i}];\n' for i in range(6))
    refl=Circuit();reg=list(range(6))+[aux]
    for q in reg:refl.x(q)
    refl.h(aux);refl.mcx([(q,1) for q in range(6)],aux,work);refl.h(aux)
    for q in reg:refl.x(q)
    # Reflection is I-2|0><0|, differing by global sign only.
    D=Ai+'\n'.join(map(qasm_gate,refl.g))+'\n'+A
    f.write(A)
    for _ in range(j):f.write(call+f'cz q[{pred}],q[{aux}];\n'+call+D)
    f.write(call+f'ccx q[{pred}],q[{aux}],q[{out}];\n'+call+f'measure q[{out}] -> result[0];\n');f.close()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--t',type=int,default=2);args=ap.parse_args()
    assert 1<=args.t<=16
    # Every possible truth table with N=64 and m<=16 has the same marked
    # subspace dynamics (only m matters). Numerically check all 17 counts.
    for m in range(17):
        ps=[probability(64,m,t) for t in range(1,17)]
        assert all(p==0 for p in ps) if m==0 else abs(ps[m-1]-1)<1e-12
    print('Amplitude schedule: 17 possible counts checked; ideal proof in README.')
    for es in [(2,2,2),(3,5,7)]:
        u,mods,pred,aux,out,work,n=build(es);hits=0
        for i in range(64):
            x,y,z=[((i>>j)&3)+2 for j in (0,2,4)]
            expected=(x**es[0]+y**es[1]==z**es[2] and gcd(x,y)==1)
            for target in (0,1):
                state=i|(target<<pred);want=i|((target^expected)<<pred)
                assert run_basis(u.g,state)==want,(es,i,target)
            hits+=expected
        print(f'{es}: {n} qubits, {len(u.g)} X/CX/CCX gates per oracle; {len(mods)} CRT moduli {mods}; all 128 basis/flag inputs verified; {hits} test-domain marks')
        write_run(es,args.t,Path(__file__).parent/('demo_'+''.join(map(str,es))+f'_t{args.t}.qasm'))
    print('Only output bit measured in QASM; no IBM hardware executed.')
if __name__=='__main__':main()
