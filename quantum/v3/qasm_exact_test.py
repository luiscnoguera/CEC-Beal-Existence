#!/usr/bin/env python3
"""Independent exact sparse simulation of emitted discrete OpenQASM 2 subset.
Amplitudes are integer numerators divided by sqrt(2)^h. X/CX/CCX/Z/CZ/H only.
No general QASM parser, rotation simulator, transpiler, or quantum hardware.
"""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import re, gzip, sys

def parse(path):
    qs=None;formal=None;inside=False;oracle=[];ops=[];measurement=None
    raw=gzip.open(path,"rt").read() if str(path).endswith(".gz") else Path(path).read_text()
    for line in raw.splitlines():
        l=line.strip().split('//',1)[0].strip()
        if not l or l.startswith(('OPENQASM','include','creg')):continue
        if l.startswith('gate oracle '):
            assert not inside and l.endswith('{');inside=True
            formal=l[len('gate oracle '):-1].strip().split(',');continue
        if l=='}':assert inside;inside=False;continue
        if l.startswith('qreg '):qs=int(re.fullmatch(r'qreg q\[(\d+)\];',l)[1]);continue
        if l.startswith('measure '):
            measurement=int(re.fullmatch(r'measure q\[(\d+)\] -> result\[0\];',l)[1]);continue
        op,arg=l[:-1].split(' ',1)
        assert l.endswith(';')
        if inside:
            ids=tuple(formal.index(x) for x in arg.split(','));oracle.append((op,*ids));continue
        ids=tuple(int(re.fullmatch(r'q\[(\d+)\]',x)[1]) for x in arg.split(','))
        assert all(0<=i<qs for i in ids)
        if op=='oracle':
            assert len(ids)==len(formal);ops.extend((g[0],*(ids[i] for i in g[1:])) for g in oracle)
        else:ops.append((op,*ids))
    assert qs is not None and not inside and measurement is not None
    assert len(formal)==qs and 0<=measurement<qs
    return qs,ops,measurement

def simulate(path):
    qs,ops,flag=parse(path);state={0:1};h=0
    for op,*r in ops:
        if op=='h':
            h+=1;out=defaultdict(int);m=1<<r[0]
            for i,a in state.items():
                out[i&~m]+=a;out[i|m]+=a if not i&m else -a
            state={i:a for i,a in out.items() if a}
        elif op in ('z','cz'):
            mask=sum(1<<i for i in r);state={i:(-a if i&mask==mask else a) for i,a in state.items()}
        elif op in ('x','cx','ccx'):
            mask=sum(1<<i for i in r[:-1]);target=1<<r[-1]
            state={i^(target if i&mask==mask else 0):a for i,a in state.items()}
        else:raise AssertionError(f'Unsupported op {op}')
    norm=Fraction(sum(a*a for a in state.values()),1<<h);assert norm==1
    p=Fraction(sum(a*a for i,a in state.items() if i&(1<<flag)),1<<h)
    print(f'{path}: {qs} qubits, {len(ops)} expanded gates, H count={h}, P(1)={p} EXACT, norm={norm}')
    return p
if __name__=='__main__':
    assert simulate('control_positive.qasm')==1
    assert simulate('beal_tile_negative.qasm')==0
    if '--large' in sys.argv:assert simulate('beal_large_tile_39q.qasm.gz')==0
