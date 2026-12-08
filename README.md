# CEC-Beal-Existence

**Quantum Existential Compaction (CEC)** / Compactación Existencial Cuántica  
*Existence without witness recovery — research draft v0.1, 8 December 2026*

This research project investigates whether arithmetic structure can reduce generalized Fermat equations to a quantum decision procedure with a one-bit output: `1` if a primitive solution exists; `0` if none exists. The objective is not to recover the witness. The proposed 90- and 400-qubit budgets are research targets, not certified circuit widths.

## Current result and its limits

The archived classical calculation excludes the 459 prime exponents from 263 through 3677 for the signature (3,5,p), conditional on the exact height, cubic and semistable inequalities documented in the manuscript and `certificate/MATHEMATICS.md`. It returns a conditional upper bound of 257, and the arithmetic was reproduced. In particular, the application of Zhou's semistable estimate (2.1) to an exponent-three signature needs review: its derivation from IUT has not been independently established. The work is not a proof of all of Beal's conjecture, not a proof of a quantum speedup, and not a peer-reviewed result. The existing code uses no quantum hardware. Alpöge's announced results are a research motivation, not used as premises in this particular computation.

## Research updates: V2–V5

- [V2: CRT mixed-radix compaction](quantum/v2/) — exact finite decoding and a small reversible arithmetic oracle.
- [V3: narrow circuit family](quantum/v3/) — at most 39 logical qubits per four-candidate block under the inherited bounds, not a feasible global search.
- [V4: temporal compaction](quantum/v4/) — arithmetic joins, dyadic projections and an exact seven-qubit structured quotient. See [reproduction instructions](quantum/v4/REPRODUCE.md) for regeneration of complete input tables and circuits.
- [V5: triangle-group descent research](quantum/v5/) — finite nonabelian representations, not yet a low-rank existential quotient for Beal.

All Beal coverage figures are conditional on the earlier mathematical inputs. The new demonstrations do not establish a hardware result, a quantum speedup or global nonexistence.

## V6 and V7: current submission

- [V6: projective covers and arithmetic lifting](quantum/v6/README.md). 437 inherited conditional signatures; geometric index at most 16 bits, not an arithmetic oracle. Reproduce via `python quantum/v6/reproduce.py` with SymPy installed.
- **[V7: conditional global exact decision theorem](quantum/v7/README.md)**. A uniform family of circuits using at most 45 logical qubits per block covers all ordered Beal signatures under the height bound of Zhou I, Theorem 4.4. No reliance on the extra H3 extension, the 437-signature reduction, or announced effective Mordell is needed for this fallback.
- [Generator](quantum/v7/global_decision.py), [resource plan](quantum/v7/plan.json), [exact control tests](quantum/v7/tests.txt). The algorithm has a classical block controller, an exact clean CRT oracle, a one-iteration Grover decision and a one-bit measured output. The full-prime-prefix 45-qubit oracles were verified on two blocks; the complete domain has not been executed. This is a conditional correctness and termination theorem, not a proof of Beal or a practical quantum speedup.

## Manuscript and reproducibility

- `paper/`: English research manuscript, with the conditional arithmetic result, quantum 1/0 architecture, CRT lemma, limitations and references. The LaTeX source can be compiled into a PDF.
- [`paper/main.tex`](paper/main.tex): editable LaTeX source.
- [`certificate/`](certificate/): preserved certificate archive, original code, independently cross-checked enumeration, exact margins, numerical inputs and mathematical audit notes.
- [`quantum/decision_demo.py`](quantum/decision_demo.py): exact rational-amplitude simulation demonstrating a deterministic 1/0 flag with zero or one marked candidate out of four. It also demonstrates failure of this exact rule without the promise. Not a Beal solver.

Run from the repository root with Python 3.9+ (no extra libraries):

```bash
python certificate/reproduce.py
python quantum/decision_demo.py
```

For the paper, run `pdflatex main.tex` twice in `paper/` (standard TeX Live packages). Run Python without `-O` because the archived code uses assertions. The certificate includes the archived computation and its expected output.

## Español

La idea de CEC es reducir matemáticamente el espacio de candidatos, codificar los casos restantes, implementar un predicado reversible y usar interferencia para decidir existencia sin medir ni recuperar las bases. El certificado clásico reproduce la cota condicional p <= 257 para (3,5,p); no la demuestra de forma incondicional. El ejemplo cuántico demuestra el principio 1/0 bajo una promesa concreta, no establecida para Beal. Aún no se ha construido un circuito completo que quepa en 90 o 400 qubits. La revisión matemática de las hipótesis y la cobertura de las restantes firmas son prioritarias.

## Review and attribution

AI-assisted research draft associated with GitHub account `luiscnoguera`. Independent review is invited, particularly of the explicit semistable input H3 and the numerical volume bounds. The exact-query lower bound for generic OR prevents claiming a general exact quantum shortcut from output compression alone. No originality claim is made. No license is imposed on behalf of the account owner; the owner may select a license before public distribution.

## V7.1 — Majority-protected output

[Redundant readout and error analysis](quantum/v7/READOUT.md) · [Decoder and QASM replication](quantum/v7/readout.py) · [Tests](quantum/v7/tests_readout.txt). Default: 100 independent shots per block without increasing the 45-logical-qubit width; optional 100 simultaneous output bits use up to 144 logical qubits. A strict majority determines 0 or 1; ties are inconclusive. The independent-flip model and global union bound are explicit assumptions, not hardware validation. The ideal decision theorem is unchanged. The updated manuscript source is [paper/CEC_V7.tex](paper/CEC_V7.tex).
