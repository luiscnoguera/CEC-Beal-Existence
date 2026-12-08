from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'v3'))
from qasm_exact_test import simulate
from global_decision import generate,plan,primes_for,layout,WIDTHS,clean_oracle
from math import gcd
from fractions import Fraction

def verify_global_width(es,starts):
    qs=primes_for(18000);Q=layout(WIDTHS,qs,True)
    states=[i|(b<<Q.pred) for b in (0,1) for i in range(4)]
    regs=[sum(((s>>q)&1)<<k for k,s in enumerate(states)) for q in range(Q.Q)]
    ng=0
    for op,*r in clean_oracle(es,starts,Q,qs):
        ng+=1
        if op=='x':regs[r[0]]^=255
        elif op=='cx':regs[r[1]]^=regs[r[0]]
        elif op=='ccx':regs[r[2]]^=regs[r[0]]&regs[r[1]]
        else:raise ValueError(op)
    marks=[]
    x,y,z=starts;r,s,t=es
    for k,old in enumerate(states):
        marked=int(gcd(x,y)==1 and x**r+y**s==(z+k%4)**t)
        got=sum(((word>>k)&1)<<q for q,word in enumerate(regs))
        assert got==old^(marked<<Q.pred)
        if k<4:marks.append(marked)
    assert sum(marks)<=1
    a=[Fraction(-1 if m else 1,2) for m in marks];mean=sum(a)/4
    p=sum(((2*mean-v)**2 for v,m in zip(a,marks) if m),Fraction(0))
    assert p==int(any(marks))
    print(f'{Q.Q}q oracle {es} {starts}: {ng} gates, all 8 basis/target inputs verified; ideal P(1)={p}',flush=True)
    return p

generate('positive.qasm',5,(2,2,2),(3,4,2))
generate('negative.qasm',7,(3,3,3),(2,3,2))
assert simulate('positive.qasm')==1
assert simulate('negative.qasm')==0
assert plan()['qubits']==45
assert verify_global_width((2,2,2),(3,4,2))==1
assert verify_global_width((3,5,7),(2,3,2))==0
print('Uniform 45-qubit layout and full-prime-prefix controls verified. No full-domain or IBM hardware run.')
