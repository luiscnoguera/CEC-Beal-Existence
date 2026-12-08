# CEC V3 — Global coverage by narrow reversible CRT circuits

**Research prototype, 8 December 2026. Not a solution of Beal, not a practical global quantum circuit, not a hardware result.** This is a *global circuit family and finite scheduling algorithm*, not a single coherent circuit over the entire domain. Its maximum ideal logical width is 39 qubits in the narrow discrete mode, or 48 qubits with up to two free bits in each of three bases. Width is an upper bound for this construction, not a proven minimum. The reduction in width is bought with an astronomically large outer loop. This does not satisfy the goal of avoiding a gigantic exhaustive search.

## Reproduce (Python 3.10+, standard library only)

Run in this directory:

```sh
python test_global.py
python qasm_exact_test.py
python qasm_exact_test.py --large  # additionally simulate 2,252,441 elementary gates
python global_cec.py plan --output global_plan.csv
python global_cec.py plan --without-257 --output fallback_plan.csv
python schedule.py --limit 3
```

`global_plan.csv` lists every admitted branch and its width allocation. `fallback_plan.csv` retains Zhou's larger set without accepting the proposed 257 reduction. The plan uses the inherited `coverage.py` canonical signatures and height bounds, not independently proven here. The SHA256 manifest covers the distributed files; use `sha256sum -c SHA256SUMS.txt` before regenerating anything. `test_results.txt`, `qasm_exact_results.txt`, `large_tile_results.txt` and JSON metadata record actual tests in this environment.

## Generate a circuit

Examples:

```sh
# A 13-qubit positive Pythagorean control. Four z candidates, fixed x=3, y=4.
python global_cec.py demo --exponents 2 2 2 --starts 3 4 2 --widths 0 0 2 --discrete --output control_positive.qasm
# A negative four-candidate Beal test (not a global negative result).
python global_cec.py demo --exponents 3 5 7 --starts 3 4 2 --widths 0 0 2 --discrete --output beal_tile_negative.qasm
# A full tile with three variable bases. Run all t=1..16 for ideal exact OR.
python global_cec.py demo --exponents 3 5 7 --starts 2 2 2 --widths 2 2 2 --t 1 --output beal_three_base_t1.qasm
# Any tile in an admitted global orientation, chosen by integer tile index.
python global_cec.py tile --signature 3 5 7 --rhs 2 --tile 0 --budget 90 --discrete --output tile.qasm
# Default cap of 2 free bits per base; all multiplicity tests required.
python global_cec.py tile --signature 3 5 7 --rhs 2 --tile 0 --budget 90 --cap 2 --t 1 --output tile_coherent.qasm
```

`--rhs` is a zero-based slot in the sorted signature; the equation is reordered so the RHS exponent is last. The CLI rejects oversized output and leaves no incomplete QASM. The 90/400 maximal-width plans are symbolic resource allocations: local residue and gcd table sizes, circuit generation caps, and amplification iterations can make them infeasible. Only the included example circuits and small tests were actually generated and checked. To inspect the included 39-qubit circuit, decompress `beal_large_tile_39q.qasm.gz` (e.g. `gzip -dk beal_large_tile_39q.qasm.gz`). Its metadata identifies the last tile of the padded rectangle for signature (3,4,11), RHS exponent 4. It has no marks; this is not evidence about any other tile. Reproduce generation with `python large_tile.py`.

These are OpenQASM 2 sources. A compatible Qiskit installation can attempt import using `QuantumCircuit.from_qasm_file('control_positive.qasm')`. Qiskit is not installed in the test environment: IBM-specific parsing, transpilation, coupling constraints, hardware shots and fault tolerance are **not verified**. The output is always a single classical register bit. On noisy hardware a zero or one can be erroneous; no finite number of noisy shots certifies exact global nonexistence.

## Mathematical construction

### 1. Conditional global coverage

Assume Zhou I/II height and canonical-signature results, and optionally the prior conditional `p<=257` result for (3,5,p), whose derivation still needs mathematical review. Every exponent >=3 has divisor 4 or an odd prime; reduction preserves the primitive equation. The inherited height bound is `ln(A B C)<=H`, where A=x^r, B=y^s, C=z^t are the terms of the reordered equation. With `L=floor(H/(693147/1000000))`, the log lower bound follows from the rational atanh series. Since A+B=C, C^2<=2ABC (C<=2 max(A,B), min(A,B)>=1), and each term is <=C. Thus every base satisfies `base^(2e)<2^(L+2)` and has binary length at most `B_e=floor((L+1)/(2e))+1`. If `2e>=L+2` for any exponent, bases >=2 are impossible under the bound and that orientation can be omitted. Bases equal to 1 are excluded for these signatures by Mihailescu's theorem.

Use a deliberately conservative padded rectangle `2 <= base <= 2^B_e+1`. It includes all possible positive primitive solutions. A padding record can never yield a false positive, because the oracle tests the original positive equation and coprimality, irrespective of whether it exceeds a height bound. The rectangle is larger than the V2 mixed-radix two-base domain: this is a width-first construction, not an improvement to its candidate count. For low-bit widths k_i<=B_i, split each index uniquely into high bits h_i and low bits j_i, so `base_i=2+2^k_i*h_i+j_i`. Exactly `2^sum(B_i-k_i)` disjoint tiles cover the padded rectangle. A lazy mixed-radix index recovers the classical starts. The optional interval-pruning test in `schedule.py` only removes a tile if its endpoint ranges make equality impossible. It does not evaluate a complete candidate equality for marking.

### 2. Reversible equality by CRT

For any tile compute a rigorous endpoint bound R on `|x^r+y^s-z^t|`. Take a prefix of distinct primes q with product >R. Then the residual is zero iff every modular equality holds. The prefix is computed using integer arithmetic. In the general mode the oracle loads individual modular powers (a local classical table, **not** a table of equation solutions), adds the three signed canonical residues into a register of `w=bit_length(3(qmax-1))`, and flags whether the sum is 0, q or 2q. It increments a counter on success, erases the modular accumulator and reuses it for the next q. The final equality test is `count==number_of_moduli`. The count register is `c=bit_length(number_of_moduli)`, so it does not wrap on valid inputs. Only one modular accumulator and one counter are allocated.

On equality, coprimality of any pair of bases implies pairwise coprimality. The code picks the pair with the fewest variable bits and synthesizes a local Euclidean gcd table. In discrete mode both members of that pair are fixed; in the general mode the table can be very large. This preprocessing is independent of the equality, but it is not a demonstrated efficient oracle for huge coherent tiles. No factoring or complete equation answer table is used. Gates are X, CX and CCX. After toggling the predicate flag the count and temporary data are uncomputed.

### 3. Exact discrete interference without arbitrary rotations

Fix two bases and vary the third over exactly four values (`k=(2,0,0)` or a permutation). Monotonicity of a positive integer power ensures at most one equality in that tile, whatever the variable position. For each modulus the variable power residue alone is loaded into `w=bit_length(qmax-1)` bits, and compared with the target determined by the two fixed residues. The ideal phase oracle and one Grover diffusion iteration take the uniform four-state vector to the unique mark if it exists. If it does not exist, the state remains in the unmarked space. Computing the predicate into the one measured bit gives P(1)=1 or P(1)=0 exactly. No arbitrary-angle rotations are needed in this mode. A single reusable clean Toffoli ladder needs at most `a=max(0,w-2,c-1)` ancillas. Total width is `2+w+c+3+a`; the worst admitted branch needs w=13, c=10, a=11, total 39. This is a finite, width-bounded circuit family, not one coherent global run.

### 4. Multi-base ideal exact decision

With n=sum(k_i), N=2^n, the number of marks is at most `K=2^(n-max(k_i))`, because any two bases determine at most one third. For every t=1..K use the V2 exact ideal amplification construction (see V2_CONTEXT.md): choose j=max(1,ceil(pi/(4 asin(sqrt(t/N)))-1/2)), gamma=N sin(pi/(4j+2))^2/t, prepare a dilution qubit with amplitude sqrt(gamma) on |1>, mark f=1 AND dilution=1, and reflect about the prepared state. If m=t, after j iterations f=1 with certainty. If m=0 every test gives f=0. We measure only f (not the dilution qubit); any positive ideal flag still certifies a mark. OR over all t is exact in the ideal real-rotation model. Actual emitted decimal angles approximate those rotations. No fault-tolerant exact synthesis for those angles is claimed. Width `n+w+c+4+max(0,w-2,c-1,n-2)`. The conservative plan uses <=48 qubits with k_i<=2, <=90 or <=400 under the larger symbolic layouts. Counts in the plan are tiles, **not** oracle calls or number of circuits for the full multiplicity schedule.

### 5. Global OR and cost

The schedule is generated lazily, and includes every signature, orientation, tile, and (if needed) t. In the ideal model the OR of certified flags is the existential bit: 1 can stop early, whereas 0 requires every admissible job to be exhausted. `run_ideal` illustrates this logic with an abstract exact evaluator and returns `None` on an incomplete execution. Its caller must supply a complete stream and certified ideal flags; it is not a hardware runner. The bounded CLI only prints a prefix and explicitly reports INCOMPLETE. No global answer has been computed.

The padded construction has 437 signatures and 1311 orientations if the conditional 257 reduction is accepted. With no 257 reduction there are 896 signatures and 2537 nonempty orientations after height feasibility. The maximum prime-prefix length is 959 and maximum prime is 7559. Total tile count before interval pruning has log10 approximately 2159.59 in the 39-qubit mode, 2150.86 in the maximal 90-qubit plan, and 2104.20 in the maximal 400-qubit plan. These are counts of this deliberately broad partition, not lower bounds on all algorithms. The number of jobs in multi-base modes is even greater because of the t schedule. The 400-qubit plan may require huge local tables and is not emitted as an executable hardware circuit. Even the explicitly generated 39-qubit tile uses 2,252,441 expanded elementary gates, with all-to-all logical connectivity. The generic exact-OR obstruction and the original need for far stronger arithmetic compaction remain. Merely reducing the number of physical or logical qubits does not solve this bottleneck.

References: Zhou I, https://arxiv.org/abs/2503.14510v1; Zhou II, https://arxiv.org/abs/2510.05448v1; Brassard et al., https://arxiv.org/abs/quant-ph/0005055; Beals et al., https://arxiv.org/abs/quant-ph/9802049. The accepted Alpöge results are not needed by this particular circuit construction. V2_CONTEXT.md records the earlier distinct two-base CRT encoding. No additional unproved mathematical conjecture is assumed by the circuit, conditional on the stated domain/height inputs.
