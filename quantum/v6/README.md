# CEC V6 — Projective covers and the arithmetic lifting bridge

Research note, 8 December 2026. Conditional on the inherited 437-signature list and, for effective decidability, the announced effective Mordell theorem. No new Beal exclusion, practical global circuit, quantum advantage, or hardware run is claimed. The finite-field calculations are independent of effective Mordell.

## 1. What was actually computed

`projective_descent.py` takes the exact inherited V5 list of 437 signatures. For each, it chooses the smallest prime q within the earlier split-field bound with q ≡ ±1 mod 2e for each exponent e, at least one split generator, and projective covering genus at least 2. It constructs determinant-one matrices with the given exact projective orders, product identity, and no common eigenline for the selected split generator and its cyclic successor. For every signature it constructs all three actual permutations on P^1(F_q), checks the composition identity and permutation property, performs breadth-first orbit enumeration to prove transitivity, and counts the cycles independently of the formula. Thus the finite permutation cover is connected. The cycle counts are 2+(q-1)/e for a split element and (q+1)/e for a nonsplit element. The genus follows from Riemann–Hurwitz: g=1+(d-c0-c1-cinf)/2, d=q+1. Ramification indices are 1 or the respective exponent. The minimal genus among these constructed covers is 4. The 437 covers together have 2,031,274 sheets, maximum degree 55,530, maximum sheet label width 16 bits. These are not counts of arithmetic classes or candidate solutions. The two signatures with repeated exponents (3,11,11) and (4,7,7) are included; the previous trivial-abelianization argument was only for pairwise coprime exponents. This program does not rely on that argument or on proving the images equal the full ambient PSL2.

## 2. Exact arithmetic equivalence (standard descent, specialized to these covers)

For a signature e=(r,s,t), an admissible parameter a=u/v in lowest terms, 0<u<v, is one for which u, v-u, v are exact r-, s-, t-th powers respectively of positive integers >=2. This is equivalent to a positive primitive solution because gcd(u,v)=1. All RHS orientations are covered by permuting the three branch values, via rational fractional-linear transformations. The arithmetic result is separate from the inherited list of signatures, which is not independently reaudited here.

The Riemann existence theorem and Belyi's theorem produce a smooth projective curve C and finite map f:C→P1 over a number field K with the verified permutation monodromy. Here a permutation specification is NOT an explicit polynomial model: such a model has not been calculated. One can, in principle, enumerate algebraic models and maps with the verified genus, degree, branch values and ramification indices; the existence theorem guarantees termination for an adequate enumeration. Enlarge K, if necessary, to define the Galois closure with its group action. Choose a finite effectively obtainable set S of bad places including the exceptional places in specialization ramification (e.g. bad reduction of the Galois cover and primes dividing its group order). K, S have not been computed for these 437 models.

For any primitive solution, valuations of its reduced parameter at branch values 0,1,infinity are multiples of r,s,t. Every ramification index in the corresponding fiber divides the relevant exponent. By the specialization ramification theorem of Beckmann (as in Darmon–Granville, Prop. 3.2, applied to the Galois closure), the splitting field of the fiber is unramified away from S. Each residue field L of a geometric fiber point then has [L:K]≤d and is unramified away from S as a subextension. Let T(K,S,d) be the set of all K-isomorphism classes of extensions satisfying those two conditions. By Hermite–Minkowski and effective number-field enumeration this is finite and computable. It is not the sheet set; there is no bound of d on its cardinality. Enumerating extensions separately avoids taking their (potentially huge) compositum.

For L∈T define f_L=1 iff there exists P∈C(L) with f(P)∈Q and admissible in the exact power sense above; otherwise f_L=0. Then E=OR_{L∈T} f_L is exactly the primitive existence decision. Forward direction: lift the primitive parameter to a fiber point over an extension in T. Reverse direction: an admissible image reconstructs the primitive integer terms by exact roots. For other orientations apply the corresponding branch permutation. This is a reformulation of the Darmon–Granville method, not a claim of a new general descent theorem.

If the announced effective Mordell theorem is accepted, C(L) is effectively computable (genus≥2) and f_L is decidable. This gives conditional terminating arithmetic pseudocode, NOT an efficiently implemented predicate. The available route may internally compute rational points and test their images; it is not a witness-free quantum algorithm. The exact field index requires ceil(log2 |T|) bits, presently unknown, and the work and time to evaluate f_L are also unknown. The 16-bit sheet label cannot substitute for either. Local nonemptiness, a nonempty Selmer set or a mod-p point is not a substitute for f_L. No quantum circuit is generated here.

## 3. Degree-seven arithmetic case study (5,3,7)

The Dahmen–Siksek polynomial Φ(T)=15T^7−35T^6+21T^5 has derivative 105T^4(T−1)^2 and discriminant for Φ(T)−η equal to −3^6·5^6·7^7 η^4(η−1)^2. The program verifies these identities symbolically. The known classification of the irreducible septic sector used by Chocian and Jaswal gives six pure fields Q((3^a·5)^(1/7)), a=1,…,6, and the exceptional field with defining polynomial T^7−483T^2+3955T−3945. This classification is an imported literature result, not independently re-proved. It gives a 3-bit label for this sector only, not an existence oracle. Reducible sectors are not included in the seven fields.

`septic_sieve.py` reconstructs necessary good-prime splitting constraints via the four cases: all bases units, X divisible (cluster at 0), Y divisible (cluster at 1), Z divisible (cluster at infinity). In the first case compatible parameters are the fifth-power numerator divided by seventh-power denominator with cubic-power difference. In the other cases scaled cluster polynomials are respectively 21T^5−1/c, 35T^3+1/c and 15T^7−a, with unit residues c or a restricted by the remaining equality. Noncluster factors are the quadratic and quartic tails of Φ and Φ−1. Hensel lifting at a good prime, with tame cluster scaling, identifies the local splitting degrees. For the candidate field polynomial, reduction at primes not dividing its polynomial discriminant computes the splitting type by squarefree factorization. The program excludes bad or index primes. All 7 fields survive 30 good primes (210 field/prime tests). Six pure fields acquire forced divisors, the exceptional field does not in this test. No proof of emptiness results. The two September preprints report complete exclusions via substantially stronger global arithmetic; their proofs are not independently verified here. The degree-7 cover is genus zero and is not the genus-5 projective cover in section 1.

## 4. A local-only obstruction

For any M≥2 and any signature, x=M, y=M+1 and z=(x^r+y^s+1)M(M+1)+1 are pairwise coprime, >=2 and satisfy the equation modulo M, but not over the integers. Consequently any finite set of modular equality conditions (combine the moduli into M) alone admits nontrivial primitive false positives in the unbounded domain. This is not an impossibility theorem for other invariants or for congruences combined with certified height bounds. `local_barrier.py` verifies the construction for 2,622 signature/modulus combinations and records exact forced divisors from the septic sieve. It does not claim to enumerate all possible q-adic solutions.

## 5. Reproduce

Python 3.10+; SymPy is required only for the degree-seven example. Run without optimization (assertions enabled):

```
python projective_descent.py
python septic_sieve.py
python local_barrier.py
sha256sum -c SHA256SUMS.txt  # check archive before regenerating
```

The actual remaining research is to obtain explicit low-degree arithmetic models and complete local field lists, then prove emptiness of the admissible lifting locus by descent, Selmer/Mordell–Weil sieve, Chabauty or other certified arithmetic; only then estimate reversible work space and quantum query costs.

## Sources

- H. Darmon and A. Granville, On the equations z^m=F(x,y) and Ax^p+By^q=Cz^r, Bull. LMS 27 (1995), §3, Proposition 3.2. https://doi.org/10.1112/blms/27.6.513
- Effective generalized Fermat conditional on algorithmic Mordell: https://amosturchet.github.io/0812-consequences/ (8 December 2026, conditional exposition; not a substitute for verifying the announced theorem).
- P. Chocian, The Primitive Generalized Fermat Equation x^3+y^5=z^7: A computer-assisted proof, 22 September 2026, §§2,6. https://arxiv.org/html/2609.26996v1
- M. Jaswal, The generalized Fermat equation X^5+Y^3=Z^7, 25 September 2026. https://manvirjaswal.github.io/papers/x5-y3-z7/
- Putz's Magma local étale algebra package: https://github.com/CPutz/etale-algebra-family (not run here).
