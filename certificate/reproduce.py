#!/usr/bin/env python3
"""Run the archived calculation and supplementary checks."""
from pathlib import Path
import sys, subprocess
root=Path(__file__).resolve().parent
if sys.flags.optimize: raise SystemExit('Run without -O or -OO')
cmd=[sys.executable,str(root/'original/beal_35p_auditoria.py')]
result=subprocess.run(cmd,cwd=root,check=True,capture_output=True)
# Normalize only CRLF, to support Windows; on Linux raw bytes already match.
normalize=lambda b:b.replace(b'\r\n',b'\n')
expected=(root/'original/beal_35p_auditoria_resultados.txt').read_bytes()
if normalize(result.stdout)!=normalize(expected):
    raise SystemExit('Output differs from archived result')
print('Original calculation matches archived result:',flush=True)
print(normalize(result.stdout).decode().splitlines()[-4:],flush=True)
subprocess.run([sys.executable,str(root/'audit_details.py')],cwd=root,check=True)
