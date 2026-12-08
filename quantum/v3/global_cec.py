#!/usr/bin/env python3
"""CEC V3: exhaustive finite circuit FAMILY, not a practical Beal solver.
Standard library only. No table of final Diophantine solutions is synthesized.
Local tables contain individual modular powers and pairwise gcd only.
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
from fractions import Fraction
from math import gcd, isqrt, asin, sqrt, sin, pi, ceil, log10, prod
from itertools import product
from pathlib import Path
import argparse, csv, json
from coverage import signatures, height

LOG2_LO = Fraction(693147,1000000)
assert 2*sum((Fraction(1,3)**(2*j+1)/(2*j+1) for j in range(12)),Fraction(0)) > LOG2_LO

def root_floor(n,e):
    if n<0 or e<1: raise ValueError('root domain')
    if n<2 or e==1:return n
    lo=0;hi=1<<((n.bit_length()+e-1)//e)
    # hi^e may equal n; use an exclusive upper endpoint.
    hi+=1
    while hi-lo>1:
        m=(lo+hi)//2
        if m**e<=n:lo=m
        else:hi=m
    return lo

@dataclass(frozen=True)
class Branch:
    sig: tuple
    rhs: int
    exps: tuple
    H: int
    B: tuple
    limits: tuple

@lru_cache(None)
def branch(sig,rhs):
    exps=tuple(e for i,e in enumerate(sig) if i!=rhs)+(sig[rhs],)
    H=height(*exps)
    L=H*1000000//693147
    # C^2<=2ABC, every term <=C, log2(ABC)<L+1.
    # For a solution each base^2e < 2^(L+2); hence floor(log2(base)) <= floor((L+1)/(2e)).
    # Use a padded power-of-two interval [2, 2^B+1], covering all bases.
    if any(2*e>=L+2 for e in exps):return None
    B=tuple((L+1)//(2*e)+1 for e in exps)
    lim=tuple((1<<k)-1 for k in B)
    return Branch(sig,rhs,exps,H,B,lim)

def branches(use_257=True):
    for s in signatures():
        if use_257 and s[:2]==(3,5) and s[2]>257:continue
        for rhs in range(3):
            b=branch(s,rhs)
            if b is not None:yield b

@lru_cache(None)
def prime_table(limit):
    a=bytearray(b'\1')*(limit+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(limit)+1):
        if a[p]:a[p*p::p]=b'\0'*len(a[p*p::p])
    return tuple(i for i in range(2,limit+1) if a[i])

@lru_cache(None)
def modulus_prefix(bit_bound):
    """A deterministic prime prefix whose product >= 2^bit_bound."""
    if bit_bound<1:raise ValueError('bound')
    lim=max(32,2*bit_bound)
    while True:
        M=1;qs=[]
        for q in prime_table(lim):
            M*=q;qs.append(q)
            if M >= 1<<bit_bound:return tuple(qs)
        lim*=2

def residual_bound(exps,starts,widths):
    end=tuple(a+(1<<k)-1 for a,k in zip(starts,widths))
    lo=[a**e for a,e in zip(starts,exps)]
    hi=[a**e for a,e in zip(end,exps)]
    return max(abs(lo[0]+lo[1]-hi[2]),abs(hi[0]+hi[1]-lo[2]))

def moduli(exps,starts,widths):
    R=residual_bound(exps,starts,widths)
    qs=modulus_prefix(max(1,R.bit_length()))
    assert prod(qs)>R
    return qs

@dataclass(frozen=True)
class Layout:
    widths: tuple
    bases: tuple
    acc: tuple
    count: tuple
    local: int
    primitive: int
    pred: int
    aux: int|None
    work: tuple
    Q: int
    pair: tuple
    discrete: bool

def layout(widths,qs,discrete=False):
    if len(widths)!=3 or min(widths)<0:raise ValueError('widths')
    if discrete and (sum(widths)!=2 or sorted(widths)!=[0,0,2]):
        raise ValueError('discrete mode requires one 2-bit base and two fixed bases')
    at=0
    def alloc(n):
        nonlocal at
        r=tuple(range(at,at+n));at+=n;return r
    bases=tuple(alloc(k) for k in widths)
    w=((max(qs)-1) if discrete else 3*(max(qs)-1)).bit_length();c=len(qs).bit_length()
    acc=alloc(w);count=alloc(c)
    local,primitive,pred=alloc(3)
    aux=None if discrete else alloc(1)[0]
    # On a true equality, gcd of any two bases suffices for primitivity.
    pair=min(((0,1),(0,2),(1,2)),key=lambda ij:widths[ij[0]]+widths[ij[1]])
    # All MCX gates use a single shared clean-ancilla ladder.
    n=sum(widths)
    num_work=max(0,w-2,c-1,max(widths)-2,sum(widths[i] for i in pair)-2,n-2)
    work=alloc(num_work)
    return Layout(tuple(widths),bases,acc,count,local,primitive,pred,aux,work,at,pair,discrete)

def choose_widths(B,qs,budget,cap=None):
    k=[0,0,0]
    w=(3*(max(qs)-1)).bit_length(); c=len(qs).bit_length()
    def width(z):return sum(z)+w+c+4+max(0,w-2,c-1,sum(z)-2)
    while True:
        cand=[]
        for i in range(3):
            if k[i]>=B[i] or (cap is not None and k[i]>=cap):continue
            z=k.copy();z[i]+=1
            if width(z)<=budget:cand.append((k[i],-B[i],i,z))
        if not cand:break
        k=min(cand)[3]
    if width(k)>budget:raise ValueError('budget smaller than workspace')
    return tuple(k)

def exact_widths(B):
    i=max(range(3),key=lambda i:B[i])
    if B[i]<2:raise ValueError('branch too small for four-candidate mode')
    return tuple(2 if j==i else 0 for j in range(3))

def tile_count(B,k):
    if any(not 0<=u<=v for u,v in zip(k,B)):raise ValueError('tile width')
    return 1<<sum(v-u for v,u in zip(B,k))

def tile_starts(B,k,index):
    if not 0<=index<tile_count(B,k):raise ValueError('tile number out of range')
    ans=[]
    for v,u in zip(B,k):
        index,d=divmod(index,1<<(v-u));ans.append(2+(d<<u))
    assert index==0
    return tuple(ans)

# Each gate is an exact classical reversible permutation on basis states.
# Negative controls are expanded to X gates; all ancillas are clean.
def mcx(controls,target,work):
    cs=[q for q,v in controls];neg=[q for q,v in controls if not v];n=len(cs)
    assert len(set(cs+[target]))==n+1 and not set(cs+[target])&set(work)
    for q in neg:yield ('x',q)
    if n==0:yield ('x',target)
    elif n==1:yield ('cx',cs[0],target)
    elif n==2:yield ('ccx',cs[0],cs[1],target)
    else:
        assert len(work)>=n-2
        chain=[('ccx',cs[0],cs[1],work[0])]
        chain.extend(('ccx',work[i-2],cs[i],work[i-1]) for i in range(2,n-1))
        yield from chain;yield ('ccx',work[n-3],cs[-1],target);yield from reversed(chain)
    for q in reversed(neg):yield ('x',q)

def mask(reg,n):return [(q,(n>>i)&1) for i,q in enumerate(reg)]

def add_const(reg,value,control,work):
    """Addition mod 2^len(reg), controlled by a single bit or unconditional."""
    value%=1<<len(reg)
    ctr=[] if control is None else [(control,1)]
    for j in range(len(reg)):
        if (value>>j)&1:
            for i in range(len(reg)-1,j,-1):
                yield from mcx(ctr+[(q,1) for q in reg[j:i]],reg[i],work)
            yield from mcx(ctr,reg[j],work)

def accumulation(exps,starts,L,q,inverse=False):
    order=range(2,-1,-1) if inverse else range(3)
    for i in order:
        reg=L.bases[i];k=L.widths[i];sign=-1 if i==2 else 1
        vals=range((1<<k)-1,-1,-1) if inverse else range(1<<k)
        for v in vals:
            a=(sign*pow(starts[i]+v,exps[i],q))%q
            if a==0:continue
            if inverse:a=-a
            if k:
                yield from mcx(mask(reg,v),L.local,L.work)
                yield from add_const(L.acc,a,L.local,L.work)
                yield from mcx(mask(reg,v),L.local,L.work)
            else:yield from add_const(L.acc,a,None,L.work)

def local_equal(L,q):
    # Sum of three nonnegative canonical residues <=3(q-1); no wrap.
    for a in (0,q,2*q):
        if a<=3*(q-1):yield from mcx(mask(L.acc,a),L.local,L.work)

def discrete_modulus_step(exps,starts,L,q,inverse=False):
    # One variable base, two fixed. Compute the variable power residue into
    # a clean register, NOT the final Boolean equation. The target is formed
    # from the two fixed powers for this single modulus only.
    i=L.widths.index(2);reg=L.bases[i];signs=(1,1,-1)
    target=(-signs[i]*sum(signs[j]*pow(starts[j],exps[j],q) for j in range(3) if j!=i))%q
    def load():
        for v in range(4):
            value=pow(starts[i]+v,exps[i],q)
            for j,b in enumerate(L.acc):
                if (value>>j)&1:yield from mcx(mask(reg,v),b,L.work)
    yield from load()
    yield from mcx(mask(L.acc,target),L.local,L.work)
    yield from add_const(L.count,-1 if inverse else 1,L.local,L.work)
    yield from mcx(mask(L.acc,target),L.local,L.work)
    yield from load() # commuting XOR loads, self-inverse

def modulus_step(exps,starts,L,q,inverse=False):
    if L.discrete:
        yield from discrete_modulus_step(exps,starts,L,q,inverse);return
    yield from accumulation(exps,starts,L,q)
    yield from local_equal(L,q)
    yield from add_const(L.count,-1 if inverse else 1,L.local,L.work)
    yield from local_equal(L,q)
    yield from accumulation(exps,starts,L,q,True)

def primitive_gate(starts,L):
    i,j=L.pair
    # This is a local gcd table only; never evaluates the Diophantine equality.
    for u,v in product(range(1<<L.widths[i]),range(1<<L.widths[j])):
        if gcd(starts[i]+u,starts[j]+v)==1:
            yield from mcx(mask(L.bases[i],u)+mask(L.bases[j],v),L.primitive,L.work)

def oracle(exps,starts,L,qs):
    if prod(qs)<=residual_bound(exps,starts,L.widths):raise ValueError('CRT product insufficient')
    for q in qs:yield from modulus_step(exps,starts,L,q)
    yield from primitive_gate(starts,L)
    yield from mcx(mask(L.count,len(qs))+[(L.primitive,1)],L.pred,L.work)
    yield from primitive_gate(starts,L)
    for q in reversed(qs):yield from modulus_step(exps,starts,L,q,True)

def diffusion(L):
    reg=[q for r in L.bases for q in r]
    if L.aux is not None:reg.append(L.aux)
    # I-2|0><0|; relative to usual Grover diffusion only a global sign.
    if not reg:return
    for q in reg:yield ('x',q)
    yield ('h',reg[-1])
    yield from mcx([(q,1) for q in reg[:-1]],reg[-1],L.work)
    yield ('h',reg[-1])
    for q in reversed(reg):yield ('x',q)

def multiplicity_bound(widths):return 1<<(sum(widths)-max(widths))

def params(N,t):
    # Exact mathematical definition (float used only for emitted angles).
    if not 1<=t<=N:raise ValueError('multiplicity')
    j=max(1,ceil(pi/(4*asin(sqrt(t/N)))-.5))
    gamma=N*sin(pi/(4*j+2))**2/t
    if gamma>1+1e-12:raise ArithmeticError('angle rounding')
    return j,2*asin(sqrt(min(1.,gamma)))

def gate_line(g,formal=False):
    name,*qs=g
    return name+' '+','.join('a'+str(q) if formal else f'q[{q}]' for q in qs)+';\n'

def generate(path,exps,starts,widths,t=None,discrete=False,max_gates=2_000_000,max_iterations=100_000):
    if min(starts)<2:raise ValueError('all bases >=2')
    qs=moduli(exps,starts,widths);L=layout(widths,qs,discrete)
    n=sum(widths);N=1<<n;K=multiplicity_bound(widths)
    if discrete:j,angle=1,None
    else:
        if t is None or not 1<=t<=K:raise ValueError('choose 1<=t<=K')
        j,angle=params(N,t)
    if j>max_iterations:raise ValueError('iteration cap; increase explicitly only for research')
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix(path.suffix+'.tmp')
    # Local table synthesis and gate output are guarded before/while writing.
    if max(widths)>20 or sum(widths[i] for i in L.pair)>24:
        raise ValueError('local-table generation cap exceeded; symbolic plan only')
    arity=','.join(f'a{i}' for i in range(L.Q));call='oracle '+','.join(f'q[{i}]' for i in range(L.Q))+';\n'
    data=[q for r in L.bases for q in r]
    A=''.join(f'h q[{i}];\n' for i in data)+(f'ry({angle:.17g}) q[{L.aux}];\n' if angle is not None else '')
    Ai=(f'ry({-angle:.17g}) q[{L.aux}];\n' if angle is not None else '')+''.join(f'h q[{i}];\n' for i in reversed(data))
    phase=f'z q[{L.pred}];\n' if discrete else f'cz q[{L.pred}],q[{L.aux}];\n'
    D=Ai+''.join(gate_line(g) for g in diffusion(L))+A
    ng=0
    try:
        with tmp.open('w',encoding='ascii') as f:
            f.write('OPENQASM 2.0;\ninclude "qelib1.inc";\n')
            f.write(f'// exponents {exps}; starts {starts}; widths {widths}; K={K}; t={t}.\n')
            f.write('// Only output flag is measured; exactness is in the ideal model.\n')
            f.write('gate oracle '+arity+' {\n')
            for g in oracle(exps,starts,L,qs):
                ng+=1
                if ng>max_gates:raise ValueError('oracle gate cap exceeded; no incomplete QASM kept')
                f.write('  '+gate_line(g,True))
            f.write('}\n'+f'qreg q[{L.Q}];\ncreg result[1];\n'+A)
            for _ in range(j):f.write(call+phase+call+D)
            f.write(call+f'measure q[{L.pred}] -> result[0];\n')
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True);raise
    return dict(path=str(path),qubits=L.Q,index_bits=n,moduli=len(qs),largest_modulus=max(qs),acc_bits=len(L.acc),count_bits=len(L.count),work_bits=len(L.work),oracle_gates=ng,oracle_calls=2*j+1,oracle_gate_calls=ng*(2*j+1),N=N,K=K,iterations=j,discrete=discrete)

def log10_int(n):
    if n<1:return float('-inf')
    k=max(0,n.bit_length()-53);return log10(n>>k)+k*log10(2)

def plan(path,use_257=True):
    rows=[];totals={m:0 for m in ('discrete','90','400','90_cap2')};maxq={m:0 for m in totals};maxn={m:0 for m in totals};worst={m:None for m in totals}
    for b in branches(use_257):
        qs=moduli(b.exps,(2,2,2),b.B)
        opts={'discrete':exact_widths(b.B),'90':choose_widths(b.B,qs,90),'400':choose_widths(b.B,qs,400),'90_cap2':choose_widths(b.B,qs,90,2)}
        row=dict(signature='-'.join(map(str,b.sig)),rhs_slot=b.rhs,exponents='-'.join(map(str,b.exps)),H=b.H,base_index_bits='-'.join(map(str,b.B)),full_index_bits=sum(b.B),crt_moduli=len(qs),largest_modulus=max(qs))
        for m,k in opts.items():
            L=layout(k,qs,m=='discrete');nb=tile_count(b.B,k);totals[m]+=nb
            if L.Q>maxq[m]:maxq[m]=L.Q;worst[m]=(b.sig,b.rhs)
            maxn[m]=max(maxn[m],sum(k))
            row.update({m+'_widths':'-'.join(map(str,k)),m+'_qubits':L.Q,m+'_index_bits':sum(k),m+'_log2_tiles':sum(b.B)-sum(k),m+'_log2_K':sum(k)-max(k)})
        rows.append(row)
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={'branches':len(rows),'signatures':len(set(r['signature'] for r in rows)),'accepted_257':use_257,'max_full_index_bits':max(r['full_index_bits'] for r in rows),'max_moduli':max(r['crt_moduli'] for r in rows),'max_prime':max(r['largest_modulus'] for r in rows),'modes':{m:{'max_qubits':maxq[m],'max_index_bits':maxn[m],'worst_width_branch':worst[m],'total_tiles_log10':log10_int(totals[m]),'total_tiles_bit_length':totals[m].bit_length()} for m in totals}}
    return summary

def cli():
    p=argparse.ArgumentParser(description=__doc__);sp=p.add_subparsers(dest='action',required=True)
    pl=sp.add_parser('plan');pl.add_argument('--output',default='global_plan.csv');pl.add_argument('--without-257',action='store_true')
    g=sp.add_parser('tile');g.add_argument('--signature',nargs=3,type=int,required=True);g.add_argument('--rhs',type=int,choices=range(3),required=True);g.add_argument('--tile',type=int,default=0);g.add_argument('--budget',type=int,default=90);g.add_argument('--cap',type=int,default=2);g.add_argument('--widths',nargs=3,type=int);g.add_argument('--discrete',action='store_true');g.add_argument('--t',type=int,default=1);g.add_argument('--output',default='tile.qasm');g.add_argument('--max-gates',type=int,default=2_000_000);g.add_argument('--max-iterations',type=int,default=100_000)
    d=sp.add_parser('demo');d.add_argument('--exponents',nargs=3,type=int,default=(3,5,7));d.add_argument('--starts',nargs=3,type=int,default=(2,2,2));d.add_argument('--widths',nargs=3,type=int,default=(2,2,2));d.add_argument('--discrete',action='store_true');d.add_argument('--t',type=int,default=1);d.add_argument('--output',default='demo.qasm');d.add_argument('--max-gates',type=int,default=2_000_000)
    a=p.parse_args()
    if a.action=='plan':print(json.dumps(plan(a.output,not a.without_257),indent=2));return
    if a.action=='demo':print(json.dumps(generate(a.output,tuple(a.exponents),tuple(a.starts),tuple(a.widths),a.t,a.discrete,a.max_gates),indent=2));return
    b=branch(tuple(a.signature),a.rhs)
    if b is None:raise SystemExit('empty branch')
    qs=moduli(b.exps,(2,2,2),b.B)
    k=tuple(a.widths) if a.widths is not None else exact_widths(b.B) if a.discrete else choose_widths(b.B,qs,a.budget,a.cap)
    starts=tile_starts(b.B,k,a.tile);actual=layout(k,moduli(b.exps,starts,k),a.discrete)
    if actual.Q>a.budget:raise SystemExit(f'width {actual.Q} exceeds budget {a.budget}')
    result=generate(a.output,b.exps,starts,k,a.t,a.discrete,a.max_gates,a.max_iterations)
    result.update(signature=b.sig,rhs_slot=b.rhs,tile=a.tile,starts=starts,widths=k)
    print(json.dumps(result,indent=2))
if __name__=='__main__':cli()
