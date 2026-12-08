#!/usr/bin/env python3
"""Necessary Frobenius restrictions for (5,3,7), not an emptiness proof."""
import warnings,csv,json
from pathlib import Path
from sympy import symbols, Poly, factor_list, discriminant, primerange
from sympy.utilities.exceptions import SymPyDeprecationWarning
warnings.filterwarnings('ignore',category=SymPyDeprecationWarning)
X=symbols('X');ROOT=Path(__file__).resolve().parent
PHI=15*X**7-35*X**6+21*X**5
POLYS=[X**7-3**a*5 for a in range(1,7)]+[X**7-483*X**2+3955*X-3945]
D=[int(discriminant(p,X)) for p in POLYS]
def pattern(p,q):
    ff=factor_list(Poly(p,X,modulus=q))[1]
    assert all(e==1 for f,e in ff),(p,q)
    return tuple(sorted(f.degree() for f,e in ff))
def allowed(q):
    A,B,C=({pow(u,e,q) for u in range(1,q)} for e in (5,3,7))
    lam={a*pow(c,-1,q)%q for a in A for c in C if (c-a)%q in B}
    unit={pattern(PHI-l,q) for l in lam}
    tail0=pattern(15*X**2-35*X+21,q)
    xdiv={tuple(sorted(tail0+pattern(21*X**5-pow(c,-1,q),q))) for c in B&C}
    tail1=pattern(15*X**4+10*X**3+6*X**2+3*X+1,q)
    ydiv={tuple(sorted(tail1+pattern(35*X**3+pow(c,-1,q),q))) for c in A&C}
    zdiv={pattern(15*X**7-a,q) for a in A if (-a)%q in B}
    return [unit,xdiv,ydiv,zdiv]
def main():
    assert Poly(PHI.diff(X)-105*X**4*(X-1)**2,X).is_zero
    assert PHI.subs(X,1)==1 and PHI.subs(X,0)==0
    t=symbols('t');assert discriminant(PHI-t,X).expand()==(-3**6*5**6*7**7*t**4*(t-1)**2).expand()
    rows=[];survivors=set(range(7));case_counts=[0]*7
    for q0 in primerange(11,150):
        q=int(q0)
        if any(d%q==0 for d in D):continue
        sets=allowed(q)
        for i,p in enumerate(POLYS):
            pt=pattern(p,q);bits=''.join('1' if pt in s else '0' for s in sets)
            if bits=='0000':survivors.discard(i)
            case_counts[i]+=bits.count('1')
            rows.append(dict(q=q,field=i+1,splitting='-'.join(map(str,pt)),allowed_unit=int(bits[0]),allowed_X_div=int(bits[1]),allowed_Y_div=int(bits[2]),allowed_Z_div=int(bits[3])))
    with (ROOT/'septic_local_plan.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    out=dict(primes_tested=len(rows)//7,field_prime_tests=len(rows),surviving_fields=sorted(i+1 for i in survivors),allowed_case_counts=case_counts,warning='Only necessary conditions at finitely many good primes; no independent proof of septic classification or global emptiness.')
    print(json.dumps(out,indent=2));(ROOT/'septic_results.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
