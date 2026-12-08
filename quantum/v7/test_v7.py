from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'v3'))
from qasm_exact_test import simulate
from global_decision import generate,plan
generate('positive.qasm',5,(2,2,2),(3,4,2))
generate('negative.qasm',7,(3,3,3),(2,3,2))
assert simulate('positive.qasm')==1
assert simulate('negative.qasm')==0
assert plan()['qubits']==45
print('Uniform 45-qubit layout verified. No full-domain or IBM hardware run.')
