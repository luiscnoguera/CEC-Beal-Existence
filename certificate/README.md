# Reproducibility package: a conditional bound for (3,5,p)

Version 1.0 — 2026-12-08. Research material for independent review; not a peer-reviewed proof of Beal.

## Claim under review

Assuming the relevant IUT-derived estimates in Zhou, *The inter-universal Teichmüller theory and new Diophantine results over rational numbers. II*, arXiv:2510.05448v1, and the applicability of the semistable estimate detailed in MATHEMATICS.md, there is no primitive positive solution of

    ±x^5 ±y^p = z^3,   p prime, 263 <= p <= 3677.

Together with Proposition 4.4(i), this gives p <= 257 for prime exponents p >= 7 in this signature. All sign choices are included. No claim is made for all Beal signatures. Alpöge's results are not needed for this particular certificate. No quantum computing is used.

## Reproduce

Extract the ZIP and open a terminal in `beal_audit/`. Python 3.9+ (standard library only); tested with CPython 3.13.5. Do not run Python with `-O` or `-OO` (the recovered script uses assertions).

```sh
python reproduce.py
```

On Windows `py -3 reproduce.py` is an alternative. The runner checks the recovered program against the archived output byte for byte and executes the supplementary audit. The latter regenerates both CSV tables. The original files are preserved unchanged. No internet access, external libraries, LP solver, or quantum hardware is required. The original run took 6.69 seconds in the test environment; runtime varies.

Expected ending of the original script:

```text
Complete exclusions: 459
Unresolved: []
Largest unresolved in audited range: None
Max remaining exponent if all above excluded: 257
```

The supplementary audit found 918 positive case margins (odd y and even non-pure y for each prime), 76 retained exponents e for y^p=2^e, and one modular survivor for e=263, rejected by exact fifth-root testing.

## Files

- `original/beal_35p_auditoria.py`: recovered, unmodified certificate.
- `original/beal_35p_auditoria_resultados.txt`: recovered historical output.
- `reproduced.txt`: actual fresh run, identical to historical output.
- `audit_details.py`: additional prime enumeration, sign checks on weights, per-branch margins, coverage of pure powers, root tests, and independent terminal sieve for e=263 (not an independent proof of every inequality).
- `audit_details_results.txt`: actual supplementary run.
- `signatures.csv`: one row per prime, exact margins as rational numbers and retained pure exponents; weights indexed from zero in CUB.
- `pure_exponents.csv`: one row per retained e, semistable weight index in SEMI, bound on x^5 in bits, interval size, survivors, hits. Bits -1 means a direct contradiction, not a negative-sized interval.
- `MATHEMATICS.md`: derivation, dependency map and limitations for reviewers.
- `SHA256SUMS.txt`: integrity manifest for the released files. This verifies bytes, not mathematical truth.

## Status and limitations

The computation has been reproduced, and its arithmetic case coverage cross-checked. The mathematical implication depends on the cited estimates and their scope. In particular, Section 2 of Zhou is stated for all exponents at least four; the semistable step used here is an extension via Corollary 1.7 and the ramification data in Lemma 2.1, not an invocation of Lemma 2.6's conclusion about exponents. Review this extension and the volume inputs in MATHEMATICS.md. The upstream IUT results and their volume computations have not been independently proved or recomputed in this package. Novelty has not been established. No formal proof-assistant certification or external referee review has occurred.

## Español

Se recuperó y ejecutó el certificado original: coincidencia exacta con la salida histórica. La auditoría complementaria comprueba la enumeración de 459 primos, los 918 márgenes positivos de las ramas no puras y las 76 potencias de dos que requieren comprobación final. Para reproducir: `python reproduce.py`. El resultado p <= 257 es condicional al marco de IUT y a la aplicación de sus estimaciones explicada en MATHEMATICS.md. No demuestra la conjetura completa de Beal ni constituye una validación independiente por terceros.
