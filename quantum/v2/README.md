# CEC next: complete arithmetic domains and exact ideal binary decision

Research prototype, December 2026. **Not a proof of Beal, not an IBM Quantum execution, and not an unconditional certificate for the p <= 257 reduction.** The global enumeration accepts the cited results of Zhou and the earlier proposed conditional exclusion of (3,5,p), p >= 263. The latter still has a mathematical review obligation. No further unproved conjecture is used in the algorithms here.

## Run (Python 3.10+, standard library only)

```
python coverage.py
python crt_compact.py
python domain.py
python oracle.py --t 2
```

To generate every branch of the exact ideal decision schedule on the small 64-record demonstration:

```
for t in $(seq 1 16); do python oracle.py --t "$t"; done
```

The two included QASM files are the t=2 branches only. For arbitrary unknown counts in the demo one must execute all t=1..16 (or stop upon observing a 1). The final answer is OR of flag measurements, never a measured index. The QASM files have not been parsed/transpiled by Qiskit or run on a quantum computer. Exactness refers to the ideal mathematical circuit with exact real rotations, not the numerical angles or noisy hardware. The small reversible classical oracle gates were tested directly on all 64 indices and both target bits. The amplification formula was numerically tested for all 17 possible counts, and its ideal exactness is proved below. The code never synthesizes a lookup table of final Diophantine solutions; local modular permutations and a tiny gcd lookup are independent of the answer. Direct scans in test functions serve regression only.

## 1. Finite global domain

Every exponent >=3 has a divisor equal to 4 or an odd prime. Apply this to every base, then apply Zhou II, Theorem A to the resulting signature. The canonical exception set has 896 signatures, conservatively retaining repeated exponents (3,11,11) and (4,7,7). Accepting the earlier conditional 459 exclusions leaves 437. Positive primitive solutions with base 1 are excluded by Mihailescu's theorem for exponents >=3. A signature is handled in each of three orientations, even if this duplicates a repeated exponent. This covers all candidate signatures; it does not solve them.

Reference: Zhou II, https://arxiv.org/html/2510.05448v1, Theorem A. Zhou I, https://arxiv.org/html/2503.14510v1, Theorem 4.4/Table 1.

## 2. Orientation-aware dyadic encoding (corrected)

Write w^c = s1*u^a + s2*v^b, with c<=a<=b and u,v,w>=2. The signs are (+,+), (+,-), (-,+) depending on which base power is on the right of the original positive equation. Let H be the corresponding Zhou height bound log(u^a v^b w^c)<=H. Set L=floor(H/(693147/1000000)), with the denominator a rigorous lower bound for log 2 (checked by a rational series). Let i=floor(log2 u), j=floor(log2 v). Always ai+bj+c<=L. For any positive A+B=C, max(A,B)>=C/2 and min(A,B)>=1, so C^2<=2ABC. Thus 2ai,2bj<=L+1. If w^c is the right-hand term, additionally 2ai+bj<=L and ai+2bj<=L. If u^a is RHS, v^b<u^a gives bj<a(i+1), and at least one addend is at least u^a/2. If it is w^c, 2ai+bj<=L+1; if it is v^b, ai<=b(j+1). If v^b is RHS, similarly ai<b(j+1) and either ai+2bj<=L+1 or bj<=a(i+1). These are safe necessary integer inequalities. The code unions and merges the two disjunctive intervals without dropping candidates. The earlier draft incorrectly applied the stronger w^c-RHS bound to all three orientations; its bit estimates and 238 count are superseded by the corrected 213 figure in this package. The 437-signature count is unchanged.

Each allowed dyadic band consists of u in [2^i,2^(i+1)-1] and v in [2^l,2^(h+1)-1]. It can be encoded without storing w. The reference predicate checks gcd(u,v)=1 and whether the signed residual is a positive perfect c-th power, using an exact integer root. For a true equality, gcd(u,v)=1 implies pairwise coprimality. The decoder checks all padding. No root or base is measured or returned by a quantum decision. The reference decoder is classical code specifying the arithmetic function; it is not yet a compiled global quantum circuit.

## 3. Mixed-radix CRT

For fixed v and q prime, q=1 mod c, gcd(a,q-1)=1, raising to a is a bijection. The set of c-th powers modulo q has cardinality R_q=1+(q-1)/c (including zero). Translation and sign preserve cardinality, so precisely R_q values of u mod q are admissible. When (c,a)=(3,4), use a uniform maximum radix computed by exact cyclic bitset intersections of fourth and cubic residue sets. Both signs have the same maximum since cubic residues are closed under negation. Choose a product M of distinct q not exceeding 2^i, R the product of local radices. Every u in the dyadic block satisfying all local constraints appears once among ceil(2^i/M)*R index slots. Decode mixed-radix digits into residue lists, use CRT to find the representative of u modulo M, then add the appropriate multiple of M. Discard padding slots. No solution is lost, and the map is injective on valid slots for each v. Full equality still requires the exact power predicate; CRT local feasibility alone is not sufficient. If residual F has |F|<=H_F, a product of pairwise coprime moduli greater than H_F does suffice for equality to zero.

The CSV counts are upper bounds on sufficient index width for this encoding (worst orientation of a signature), not lower bounds on all possible encodings and not total circuit widths. 213 signatures have an index bound <=400, none <=90. The full decoder and work registers are not included in those width figures. The worst corrected bound is 3255 index bits for (3,4,11). In the (3,5,257) branch the worst bound falls from 979 to 815, and the omitted-RHS orientation falls from 468 to 380.

## 4. Reversible arithmetic oracle

`oracle.py` constructs a clean reversible oracle on inputs representing bases 2..5 (64 records), using only X, CX, CCX gates, local exponentiation residues, controlled modular permutations, and compute-copy-uncompute. For a fixed signature, choose moduli with product larger than the absolute residual bound. Evaluate every congruence sequentially, reuse the modular workspace, check gcd(x,y), toggle a target flag, and erase all work. This is not a table of the final answer. The (2,2,2) positive control uses 20 qubits and 24995 gates per oracle; (3,5,7) uses 24 and 150399. All 128 basis/target combinations per signature pass. A positive result in the toy Pythagorean control is not a Beal counterexample; the zero result on the tiny Beal domain says nothing about larger bases.

## 5. Exact ideal binary decision for unknown multiplicity

Let N=2^n, with invalid indices marked zero, and m the unknown number of marks. Suppose a proved bound m<=K is available; the unconditional fallback is K=N. For each integer t=1..K, choose j=max(1,ceil(pi/(4 asin(sqrt(t/N)))-1/2)), theta=pi/(4j+2), gamma=N sin^2(theta)/t<=1. Add one qubit prepared in sqrt(1-gamma)|0>+sqrt(gamma)|1>. Mark the intersection of its |1> subspace and f=1. The initial squared amplitude on this good subspace is m gamma/N. Perform j ordinary amplitude amplification iterations about the prepared state. If m=t then the good angle is theta and the final probability is sin^2((2j+1)theta)=1. If m=0, it is always zero. If m differs from t, a positive flag still implies a true mark. Test all t and OR the resulting flags. The final answer is exactly E in the ideal model, without measuring the index and without knowing m. For the toy domain K=16 follows directly from at most one z for each pair x,y; it is not an assumption. The work is O(sqrt(NK)) oracle uses, and K=N makes this linear in N, so this construction alone is not the desired efficient CEC breakthrough. This is an application of known exact amplitude amplification, not a novelty claim. Reference: Brassard et al., https://arxiv.org/abs/quant-ph/0005055. For unrestricted black-box OR, exact quantum query complexity is at least N/2 by the polynomial method (Beals et al., https://arxiv.org/abs/quant-ph/9802049).

## 6. Remaining research

The global exact finite decision has a formal specification and a classical reference predicate, but the full reversible arithmetic circuit is not built. No global multiplicity bound K small enough for practical exact interference is known here, nor a small enough global domain to make 90/400 qubits sufficient. Even 159 or 179 index bits alone imply an enormous worst-case generic search. A smaller exponent cap cannot by itself bound the number of base candidates adequately. A structural theorem permitting a much more compact representation or a non-black-box exact decision is required. The toy circuit is executable source, not a completed hardware solver. The package does not claim to prove or disprove Beal.
