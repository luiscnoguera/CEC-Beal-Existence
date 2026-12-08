#!/usr/bin/env python3
"""Majority readout for CEC: classical decoding, not fault-tolerant computation."""
from fractions import Fraction
from math import comb
from pathlib import Path
import argparse
import re


def majority_counts(counts, agreement=Fraction(1, 2)):
    """Decode 0/1 counts; None is inconclusive. Require strict majority.
    Optional agreement (e.g. 97/100) is an acceptance threshold, not a
    calibrated confidence level. Counts are from one logical block only.
    """
    agreement = Fraction(agreement)
    if not Fraction(1, 2) <= agreement <= 1:
        raise ValueError('agreement must lie in [1/2, 1]')
    if any(k not in ('0', '1') or type(v) is not int or v < 0
           for k, v in counts.items()):
        raise ValueError('expected nonnegative integer counts for 0 and 1')
    a, b = counts.get('0', 0), counts.get('1', 0)
    n = a+b
    if not n:
        raise ValueError('no readouts')
    winner = max(a, b)
    bit = None if a == b or Fraction(winner, n) < agreement else int(b > a)
    return {'bit': bit, 'shots': n, 'zeros': a, 'ones': b,
            'agreement': Fraction(winner, n)}


def decode_word(word, agreement=Fraction(1, 2)):
    """Decode redundant output qubits measured in the computational basis."""
    if not word or set(word)-{'0','1'}:
        raise ValueError('expected a binary word')
    return majority_counts({'0':word.count('0'),'1':word.count('1')}, agreement)


def tail(n, p, k):
    """Exact binomial tail for independent flips, p a rational probability."""
    p = Fraction(p)
    if type(n) is not int or n < 1 or not 0 <= p <= 1 or not 0 <= k <= n+1:
        raise ValueError('invalid binomial parameters')
    return sum((comb(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1)), Fraction(0))


def error_bound(n, p):
    """Probability of wrong majority or tie, with independent flips p<1/2."""
    p = Fraction(p)
    if not 0 <= p < Fraction(1,2):
        raise ValueError('requires p<1/2')
    return tail(n,p,(n+1)//2)


def conservative_global_bound(n, p, blocks):
    """Union bound using Chernoff (4p(1-p))^floor(n/2), no block independence needed.
    Bounds wrong majority or tie for strict majority (no added agreement gate).
    Each block must satisfy the independent-shot p bound, also conditional on
    previous controller history. A bound >=1 is uninformative.
    """
    p = Fraction(p)
    if type(n) is not int or n < 2 or type(blocks) is not int or blocks < 1 or not 0 <= p < Fraction(1,2):
        raise ValueError('invalid bound parameters')
    return min(Fraction(1), blocks*(4*p*(1-p))**(n//2))


def global_vote(job_stream, sampler, shots=100, agreement=Fraction(1,2), max_jobs=None):
    """sampler(job, shots) returns {'0':..., '1':...} from fresh shots.
    Stream must be complete for a global zero. None means inconclusive or
    interrupted. Output is statistical under a noise model, not certified ideal.
    """
    if type(shots) is not int or shots < 1:
        raise ValueError('shots must be positive')
    if max_jobs is not None and (type(max_jobs) is not int or max_jobs<0):
        raise ValueError('invalid job limit')
    for i,job in enumerate(job_stream):
        if max_jobs is not None and i>=max_jobs:
            return None
        vote=majority_counts(sampler(job,shots),agreement)
        if vote['shots']!=shots:
            raise ValueError('sampler returned wrong shot count')
        if vote['bit'] is None:
            return None
        if vote['bit']==1:
            return 1
    return 0


def replicate_qasm(source, destination, copies=100):
    """Expand a V7 single-output QASM to copies computational-basis readouts.
    Adds copies-1 clean qubits. Does NOT correct upstream or correlated errors.
    Prefer fresh shots to keep the original 45-qubit width.
    """
    if type(copies) is not int or copies<1:
        raise ValueError('copies must be positive')
    text=Path(source).read_text()
    qpat=r'(?m)^qreg q\[(\d+)\];$'; cpat=r'(?m)^creg result\[1\];$'
    mpat=r'(?m)^measure q\[(\d+)\] -> result\[0\];$'
    q=re.findall(qpat,text); c=re.findall(cpat,text); m=re.findall(mpat,text)
    if len(q)!=1 or len(c)!=1 or len(m)!=1 or len(re.findall(r'(?m)^\s*measure\b',text))!=1:
        raise ValueError('expected the V7 single-readout QASM format')
    width,flag=int(q[0]),int(m[0]); new=width+copies-1
    if not 0<=flag<width:
        raise ValueError('invalid output flag')
    text=re.sub(qpat,f'qreg q[{new}];',text)
    text=re.sub(cpat,f'creg result[{copies}];',text)
    regs=[flag]+list(range(width,new))
    lines=[f'cx q[{flag}],q[{i}];' for i in regs[1:]]
    lines += [f'measure q[{i}] -> result[{j}];' for j,i in enumerate(regs)]
    text=re.sub(mpat,lambda _: '\n'.join(lines),text)
    Path(destination).write_text(text)
    return {'qubits':new,'readout_bits':copies,'additional_qubits':copies-1}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zeros',type=int,default=3)
    parser.add_argument('--ones',type=int,default=97)
    parser.add_argument('--p',default='3/100')
    parser.add_argument('--agreement',default='1/2')
    parser.add_argument('--replicate',nargs=2,metavar=('INPUT','OUTPUT'))
    parser.add_argument('--copies',type=int,default=100)
    args=parser.parse_args()
    if args.replicate:
        print(replicate_qasm(*args.replicate,args.copies)); return
    v=majority_counts({'0':args.zeros,'1':args.ones},Fraction(args.agreement))
    print(v)
    n=v['shots']; p=Fraction(args.p)
    print('Independent-flip model, strict majority:')
    print('wrong majority:',float(tail(n,p,n//2+1)))
    print('wrong majority or tie:',float(error_bound(n,p)))
    print('Observed agreement alone does not certify p or global correctness.')
if __name__=='__main__': main()
