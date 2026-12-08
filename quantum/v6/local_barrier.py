#!/usr/bin/env python3
"""Exact obstruction to finite congruence-only rejection; forced divisors from septic sieve."""
import csv,json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def nonlift(es,M):
    x=M;y=M+1;z=(x**es[0]+y**es[1]+1)*M*(M+1)+1
    assert min(x,y,z)>=2
    assert math.gcd(x,y)==math.gcd(x,z)==math.gcd(y,z)==1
    assert (pow(x,es[0],M)+pow(y,es[1],M)-pow(z,es[2],M))%M==0
    assert z>x**es[0]+y**es[1]
def main():
    sigs=[tuple(map(int,r['signature'].split('-'))) for r in csv.DictReader((ROOT/'v5_triangle_plan.csv').open())]
    tests=0
    for es in sigs:
        for M in [2,7,2**12,3**8,2310,10**20+39]:
            nonlift(es,M);tests+=1
    rs=list(csv.DictReader((ROOT/'septic_local_plan.csv').open()));out=[]
    for i in range(1,8):
        required=[r for r in rs if int(r['field'])==i and r['allowed_unit']=='0']
        lower=1;fixed=[1,1,1]
        for r in required:
            q=int(r['q']);allowed=[k for k,v in enumerate(('allowed_X_div','allowed_Y_div','allowed_Z_div')) if r[v]=='1'];assert allowed
            lower*=q**min((5,3,7)[k] for k in allowed)
            if len(allowed)==1:fixed[allowed[0]]*=q
        out.append(dict(field=i,forced_primes=len(required),forced_divisors_X_Y_Z=fixed,lower_bound_X5Y3Z7=str(lower),log10_lower=math.log10(lower)))
    result=dict(congruence_counterexamples=tests,forced_divisors=out)
    print(json.dumps(result,indent=2));(ROOT/'barrier_results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
