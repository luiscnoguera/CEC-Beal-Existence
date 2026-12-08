from fractions import Fraction as F
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from readout import (majority_counts, decode_word, tail, error_bound,
                     conservative_global_bound, global_vote, replicate_qasm)

assert majority_counts({'1':97,'0':3})['bit']==1
assert majority_counts({'1':3,'0':97})['bit']==0
assert majority_counts({'1':50,'0':50})['bit'] is None
assert majority_counts({'1':96,'0':4},F(97,100))['bit'] is None
assert majority_counts({'1':97,'0':3},F(97,100))['bit']==1
checks=0
for b in (0,1):
    for flips in product((0,1),repeat=8):
        word=''.join(str(b^x) for x in flips)
        if sum(flips)<4: assert decode_word(word)['bit']==b
        elif sum(flips)==4: assert decode_word(word)['bit'] is None
        else: assert decode_word(word)['bit']==1-b
        checks+=1
p=F(3,100)
assert F(49,10**51)<tail(100,p,51)<F(50,10**51)
assert F(16,10**49)<error_bound(100,p)<F(17,10**49)
B=17998**3*2**18000
assert conservative_global_bound(12001,p,B)<F(1,10**9)
assert conservative_global_bound(100,p,B)==1
assert global_vote([0,0],lambda j,n:{str(j):n})==0
assert global_vote([0,1],lambda j,n:{str(j):n})==1
assert global_vote([0,1],lambda j,n:{str(j):n},max_jobs=1) is None
assert global_vote([0],lambda j,n:{'0':50,'1':50}) is None
with TemporaryDirectory() as d:
    src=Path(d)/'in.qasm'; dst=Path(d)/'out.qasm'
    src.write_text('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[45];\ncreg result[1];\nmeasure q[29] -> result[0];\n')
    assert replicate_qasm(src,dst)=={'qubits':144,'readout_bits':100,'additional_qubits':99}
    txt=dst.read_text(); assert txt.count('cx q[29],')==99 and txt.count('measure ')==100
print(f'{checks} exhaustive 8-bit flip patterns verified; 97/3, tie, threshold, incomplete controller and QASM copy tests passed.')
print('100 independent shots at p=0.03: wrong majority =',float(tail(100,p,51)))
print('100 independent shots at p=0.03: wrong majority or tie =',float(error_bound(100,p)))
print('12001 independent shots per block suffice for the conservative global union bound < 1e-9 under the assumed model.')
print('No hardware noise model has been calibrated; no hardware run performed.')
