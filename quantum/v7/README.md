# CEC V7 — Conditional global exact quantum decision, with a uniform 45-logical-qubit bound

**Research note for an application, 8 December 2026.** This is a correctness and termination theorem for a circuit family, not a computed answer to Beal's conjecture, not an efficient quantum algorithm, and not a hardware experiment. The theorem assumes the global height bound in Zhou I, Theorem 4.4. It does not require V1's unverified H3 extension, the inherited 437-signature list, or the newly announced effective Mordell theorem. Those results are optional research routes.

## Theorem

Assume every positive primitive solution of x^r+y^s=z^t with r,s,t>=3 satisfies log(x^r y^s z^t)<=24626 (natural logarithm; Zhou I, arXiv:2503.14510v1, Theorem 4.4). Then there exists a finite, effectively generated sequence of ideal quantum circuits, each using at most **45 logical qubits**, which returns 1 iff a counterexample to Beal exists, and 0 iff none exists. The sequence need not be stored in memory. A classical controller enumerates blocks and ORs their measured flags; it does not first solve the integer equation. No witness is measured. The bound is on simultaneous logical qubits only, not physical qubits or execution time.

## Proof

1. Any counterexample is primitive (no common prime). A prime dividing two of the bases divides the third, so the bases are pairwise coprime. A base equal to one is impossible: if the RHS base is one the positive sum exceeds one; if an LHS base is one, consecutive positive perfect powers of exponents at least three contradict Mihailescu's theorem (the sole nontrivial consecutive pair is 8,9, involving a square and a cube). Thus all bases are at least two.
2. Put a=x^r, b=y^s, c=z^t=a+b. Since a,b>=8, ab>=a+b=c. Hence c^2<=abc<=exp(24626). The bound log(2)>56/81 follows from the first two terms of the positive series 2 sum_{j>=0}(1/3)^(2j+1)/(2j+1). Since 36000*(56/81)>24626, c<2^18000. Consequently a,b,c<=2^L with L=18000, each exponent is at most L, and each base with exponent e is at most B_e=floor((2^L)^(1/e)). The integer-root algorithm computes B_e exactly. Enumerate all ordered triples of exponents 3..L, including repetitions. The number is (L-2)^3=5,830,056,215,992. This deliberately loose enumeration has no need for signature classification or orientation assumptions.
3. For each exponent triple, enumerate x=2..B_r and y=2..B_s, skipping gcd(x,y)>1. For each pair use blocks z=z0+j, where z0=2+4k<=B_t and j=0,1,2,3. Every bounded z occurs. The last block may extend to B_t+3; these additional positive integers are safe: any equality on them is still a genuine counterexample, not a false positive. With fixed x,y there is at most one marked j because z^t is strictly increasing.
4. For each block define F(j)=x^r+y^s-(z0+j)^t. For B_t>=2, z0+3<=B_t+3<=(5/2)B_t. As t<=L and (5/2)^3<16, (z0+j)^t<2^(7L/3). The positive sum of the first two terms is at most 2^(L+1). Therefore |F|<2^b for b=ceil(7L/3)+1=42001. Choose the increasing prime prefix with product M>=2^b. The program computes the prefix using an integer sieve and verifies the product. The Chinese remainder theorem implies F=0 iff F=0 mod q for every prime q in the prefix, since |F|<M. No floating-point comparison is used.
5. Reversible predicate: initialize a residue register R, counter C, local comparison bit, primitive bit and work bits to zero. For each q, load (z0+j)^t mod q by controlled XOR of the corresponding *individual power residues* into R. Compare to the fixed residue (x^r+y^s) mod q, increment C iff equal, then uncompute the comparison and R. This is arithmetic-local synthesis; no final equality or solution lookup is synthesized. No overflow occurs as C counts at most the number of primes. Compute the primitive bit from the fixed pair gcd. Toggle the output iff C equals the prime count and the primitive bit is one. Undo the primitive computation and every modulus step in reverse order. All auxiliary registers return to zero and the index is unchanged. The clean oracle is |j,b,0> -> |j,b XOR f(j),0>. This uses X, CNOT and Toffoli gates. Two applications with a Z on the flag between them produce phase (-1)^f(j) and reset the flag.
6. Begin in |s>=(1/2)sum_j|j>. If no j is marked, the phase oracle does nothing. If exactly one j is marked, its amplitude becomes -1/2 and the other three remain 1/2, so the mean amplitude is 1/4. Reflection about |s> maps the marked amplitude to 1 and the others to 0. If no mark, reflection preserves |s>. The code implements reflection up to a global sign, which does not change probabilities. Evaluate the clean oracle into the output flag once more and measure only that flag. In the ideal model the result is deterministically 0 for an empty block and 1 for a nonempty block. No approximate rotations are required.
7. The controller returns 1 upon any positive flag. It returns 0 only after all blocks of all signatures have completed with certified zero flags. Each loop is finite; the per-block gate generator terminates. All genuine counterexamples lie in the enumerated domain by steps 1–3; each positive result corresponds to a genuine equality by steps 4–6. The global result is therefore correct and terminating under the stated height bound. A finite execution prefix with no positive flag is NOT evidence of global nonexistence. The provided controller returns None on an incomplete prefix.

## Uniform logical width

For b=42001 the prime prefix has 3184 primes, largest 29303, and product bit length 42015. The residue needs 15 bits; the counter needs 12 bits. The V3 controlled-X decomposition uses a shared clean ladder of max(15-2,12-1,2-2)=13 work bits. Add two index bits and three flags (local, primitive, output): 2+15+12+3+13=45. The ladder implements a k-controlled X with k-2 clean work bits by computing a chain of ANDs, applying the target Toffoli and reversing the chain. The width is uniform across all blocks because the moduli are fixed before knowing any candidate. It is a sufficient bound, not a proven minimum.

No guarantee is made about physical error rates, connectivity, fault tolerance, gate depth or number of shots on IBM hardware. The block count is bounded by (L-2)^3 times 2^L (since each base is at most 2^(L/3)), still astronomical. This is a correctness theorem, not a useful asymptotic speedup or an actual global execution.

## V6 descent and the separation of claims

The geometric branch of the research constructs connected projective permutation covers with ramification indices dividing the signature. Riemann existence and Belyi give number-field models. For a primitive parameter lambda=x^r/z^t, branch valuations at 0,1,infinity are divisible by r,s,t. Outside a fixed finite bad set S, specialization ramification in the Galois closure is trivial by Beckmann's theorem, because the branch ramification orders divide these valuations. A fiber point has residue field L/K of degree at most the covering degree d, unramified outside S. Hermite–Minkowski gives finitely many such K-isomorphism classes. Conversely a point over any such field whose image is rational, in (0,1), and whose reduced numerator, complementary numerator and denominator are perfect powers of the required exponents and roots >=2 yields a primitive solution.

This is an exact existential equivalence (standard Darmon–Granville descent), and effective Mordell would make the predicates decidable for genus>=2. The announced Alpöge theorem is accepted only as a hypothesis here: the public archive contained statements with proof placeholders as of this date. The number of sheets is not the number of arithmetic fields or a bound on their reversible arithmetic work. The 16-bit figure in V6 is only a geometric index. Explicit number-field models, bad sets, full field lists and an implemented quantum lifting oracle are still missing; they are not required for the direct 45-qubit fallback theorem.

## Reproduction

From this directory (Python 3.10+, assertions enabled):

    python global_decision.py
    python global_decision.py --L 5 --exponents 2 2 2 --starts 3 4 2 --output positive.qasm
    python global_decision.py --L 7 --exponents 3 3 3 --starts 2 3 2 --output negative.qasm
    python test_v7.py

The control is outside Beal's exponents and tests a true primitive equality; the negative block is not a global Beal decision. The exact sparse simulator uses integer amplitudes divided by powers of sqrt(2), not floating-point samples. A full 45-qubit block can be generated by passing L=18000 (large QASM). No full-domain run has been performed.

## Sources

- Zhong-Peng Zhou, The inter-universal Teichmüller theory and new Diophantine results over the rational numbers I, Theorem 4.4, https://arxiv.org/html/2503.14510v1
- Darmon and Granville (1995), Section 3, https://doi.org/10.1112/blms/27.6.513
- Conditional effective generalized Fermat exposition, https://amosturchet.github.io/0812-consequences/
- Announced theorem statements, https://alpo.ge/statements_only.tar.gz
- Grover (1996), https://arxiv.org/abs/quant-ph/9605043
- Beals et al., exact query lower bound, https://arxiv.org/abs/quant-ph/9802049

AI-assisted research draft, associated with luiscnoguera. Independent mathematical review invited. No priority, novelty, formal proof-assistant verification or peer-review claim.

## V7.1 — Redundant readout

See [READOUT.md](READOUT.md) for the proved majority decoder, optional 100-bit spatial readout (144 logical qubits at maximum V7 width), recommended 100 fresh shots (45 logical qubits), exact binomial analysis and global confidence budget. This is readout protection, not a fault-tolerant computation. Run `python test_readout.py`. The ideal theorem is unchanged.
