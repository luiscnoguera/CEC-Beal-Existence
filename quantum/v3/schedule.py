#!/usr/bin/env python3
"""Lazy global job schedule; no claim of a practical global run."""
from itertools import islice
from dataclasses import dataclass, asdict
import argparse, json
from global_cec import branches,moduli,exact_widths,choose_widths,tile_starts,tile_count,multiplicity_bound,layout,generate

@dataclass(frozen=True)
class Job:
    signature:tuple
    rhs:int
    exponents:tuple
    tile:int
    starts:tuple
    widths:tuple
    t:int|None
    discrete:bool
    qubits_upper:int


def interval_possible(exps,starts,widths):
    """Optional SAFE block pruning, not a per-candidate equality test."""
    end=tuple(a+(1<<k)-1 for a,k in zip(starts,widths))
    lo=tuple(a**e for a,e in zip(starts,exps));hi=tuple(a**e for a,e in zip(end,exps))
    return lo[0]+lo[1]<=hi[2] and hi[0]+hi[1]>=lo[2]


def jobs(mode='discrete',budget=90,cap=2,use_257=True,prune=False):
    for b in branches(use_257):
        qs=moduli(b.exps,(2,2,2),b.B)
        discrete=mode=='discrete'
        k=exact_widths(b.B) if discrete else choose_widths(b.B,qs,budget,cap)
        Q=layout(k,qs,discrete).Q
        if Q>budget:raise ValueError('budget too small for complete coverage')
        for tile in range(tile_count(b.B,k)):
            starts=tile_starts(b.B,k,tile)
            if prune and not interval_possible(b.exps,starts,k):continue
            for t in (None,) if discrete else range(1,multiplicity_bound(k)+1):
                yield Job(b.sig,b.rhs,b.exps,tile,starts,k,t,discrete,Q)


def run_ideal(job_stream,exact_evaluator,max_jobs):
    """Abstract global OR for a CERTIFIED IDEAL evaluator, not noisy hardware.
    Returns 1 on any certified positive, 0 only after exhausting the complete
    stream, or None when an execution limit has been reached. Completeness is
    the caller's obligation: do not pass a sampled or truncated stream.
    No witness is returned. The stream can be too large to finish in practice.
    """
    it=iter(job_stream)
    for _ in range(max_jobs):
        try:job=next(it)
        except StopIteration:return 0
        flag=exact_evaluator(job)
        if flag not in (0,1):raise ValueError('expected a certified ideal bit')
        if flag==1:return 1
    # Peek only to distinguish exhaustion; does not evaluate the next job.
    try:next(it)
    except StopIteration:return 0
    return None


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['discrete','coherent'],default='discrete');p.add_argument('--budget',type=int,default=90);p.add_argument('--cap',type=int,default=2);p.add_argument('--limit',type=int,default=3);p.add_argument('--without-257',action='store_true');p.add_argument('--prune',action='store_true')
    a=p.parse_args()
    if not 1<=a.limit<=1000:raise SystemExit('CLI prefix must have 1..1000 jobs')
    for job in islice(jobs(a.mode,a.budget,a.cap,not a.without_257,a.prune),a.limit):print(json.dumps(asdict(job)))
    print('INCOMPLETE: this is a schedule prefix, not a mathematical decision.')
if __name__=='__main__':main()
