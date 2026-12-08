# Mathematical audit notes

## 1. Scope and inputs

Source: https://arxiv.org/abs/2510.05448v1 (HTML: https://arxiv.org/html/2510.05448v1). Pin to v1, not a later revision. References below are equation, lemma and proposition numbers in that version. We accept the numerical inequalities as mathematical inputs, not as software outputs. Natural logarithms are used throughout.

Consider positive pairwise coprime x,y,z >= 2, a prime p >= 263 and either sign of each of x^5 and y^p in the equation ±x^5 ±y^p=z^3. A primitive solution has pairwise coprime bases, since a prime dividing two terms divides the third. Moving terms across the equality covers permutations. Proposition 4.4(i) gives p <= 3677 and 15 log x + p log y < 31000. The assertion x,y,z >= 2 also follows for these exponents from Mihăilescu's theorem. In particular the valuation bounds below are finite.

## 2. Cubic Frey estimates (original code: Cubic)

For the two orientations, Corollary 1.9 and Lemma 4.1 give denominators N=x^15 y^p/gcd(27,x^15 y^p) and N=x^5 y^(3p)/gcd(27,x^5 y^(3p)). At a prime q dividing x or y with valuation v, the exponent m in N is 15v or pv (orientation 0) or 5v or 3pv (orientation 1), minus 3 if q=3. Here m is positive. Each q belongs to at most one base.

For l in {17,19,23,29,31}, use (4.1) and (4.2), multiplied by 6, dropping their nonpositive radical subtraction terms. Denote the remaining log-radical coefficient by

    alpha(k,l)=6(l^2+5l)/(l^2+l-12)*(1-1/(d*l)),
    d=12 for k=1, d=4 for k=2.

The left side contribution of q is m log q if q != l, l does not divide m, and (k=1 or q != 2); otherwise zero. This follows from the definition of N_l and N'_l or N'_{2l}. The inequalities are also valid when the retained denominator is 1.

The numerical constants used are A=(978,1041,1178,1389,1475), B=(403,425,472,544,578) in the stated l order. A bounds 6 Vol(R1)+alpha(1,l) log(6l) (Lemma 4.6 proof). B bounds 6 Vol(R2)+alpha(2,l) log(6) (Lemma 4.5; Lemma 4.1 bounds the alternative R3 by R2). Only the dataset constants are taken from Lemmas 4.5 and 4.6, not their conclusions restricted to exponents >=7. Thus for k=1 the primes 2,3,l in the radical can be absorbed into A, and for k=2 only 2,3 are absorbed into B; q=l is charged explicitly in the code. Every remaining radical contribution is charged once. The resulting inequality is

    sum_{q|xy} f(q,v) log q <= C,

where f is the weighted sum of these retained m contributions minus the appropriate radical coefficients; C is the weighted sum of A or B. The code stores f and C scaled by a common positive denominator D. All weights are nonnegative. The supplementary script checks this explicitly. No LP solution is trusted without the finite valuation checks.

For x, v <= floor(31000/(15 log q)); for y, v <= floor(31000/(p log q)). The code enlarges these bounds using rational lower estimates for log q. All primes outside {2,3,l for l in L} have identical coefficient formulas, and q=5 supplies a lower bound for their logarithms (the sentinel q=0). For these generic primes the minimum coefficient for x is verified nonnegative, so they contribute no negative loss. For each exceptional prime, charge at most its maximum negative contribution using an upper log bound. If y is even, x cannot be even. The resulting RHS incorporates all possible losses from x.

For y, the code only uses a weight vector when every minimum coefficient is nonnegative. If y is odd, it has at least one odd prime factor; take the minimum over all odd prime classes. If y is even and not a power of two, it has both a factor 2 and at least one odd prime; add the two lower bounds. A strictly positive margin against the RHS rules out that branch. This accounts for 918 separate positive margins across the 459 primes.

For the pure branch y=2^k, write e=kp. Since e log 2 <31000, e <=44724 (using the rational lower log bound). The original code keeps an e only if both of its first two cubic weight inequalities permit it. The supplementary audit enumerates all multiples of every p separately, then forms the union, giving 76 retained e. This avoids assuming e=p or a particular parity of k.

## 3. Third Frey curve: semistable branch (original code: Semi)

This step deserves particular independent review because Section 2 of the paper is presented for exponents >=4, whereas our cube exponent is 3. We use the curve construction in Corollary 1.7, which is formulated for arbitrary coprime nonzero integer triples with a+b+c=0, a=-1 mod 4, 16|b. For the pure branch e>=263, x,z are odd. Put b=±2^e and a,c equal to the signed odd powers; multiply the triple by -1 if needed to make a=-1 mod 4. The corollary applies without an exponent restriction. Its j denominator is

    N=2^(2e-8) x^10 z^6.

In particular j has negative 2-adic valuation and does not belong to the exceptional set J listed in Lemma 2.1. The curve is semistable and has full rational 2-torsion. The intended justification of (2.1) here is the same initial-data construction and ramification estimates as Lemma 2.1(ii), using Corollary 1.7(ii), not the assertion of Lemma 2.1 for a signature outside its formal hypotheses. Confirm this step against the upstream IUT results, including the applicability of the initial-data construction and volume estimates; the program cannot establish it. The claim may alternatively be read as conditional on this explicit inequality for these semistable curves.

Divide (2.1) by the appropriate factor (multiply by 3), and discard the nonpositive term involving rad(N_l). The left-side retained contributions are (e-4) log 2 when l does not divide e-4, and 5v log q or 3v log q for x or z when q!=l and l does not divide v. Set

    alpha(l)=3(l^2+5l)/(l^2+l-12)*(1-1/(3l)).

The constants C_l=(156,164,182,210,219,248) for l=(17,19,23,29,31,37) come from the volume bounds displayed in Lemma 2.6: they cover 3 Vol(R1)+alpha(l) log 2 if l does not divide xyz, and 3 Vol(R2)+alpha(l) log(2l) otherwise. Thus subtract alpha(l) log q for each odd q!=l dividing x or z, regardless of whether it is retained on the left. Absorb the radical contributions of 2 and l into C_l. The bound on the ramification data is used here, **not** Lemma 2.6(ii), which is a statement about different signatures.

For every nonnegative weight vector in Semi, with a>=5b/3 and b>=0, let P(e)=sum_l w_l (e-4) 1_{l does not divide e-4}. For each q and each valuation the code computes the deficit of the weighted coefficient against a*v for x, or -b*v for z. Since 15 log x <31000 and 3 log z <=max(5 log x,e log 2)+log 2 <31000+log 2, and log q>1 for odd q, it suffices to check v<=2066 for x and v<=10334 for z. All generic q outside the auxiliary set and 3 share the same formula; verify zero positive deficit. For each exceptional q, take the maximum deficit from the two possible sides (x and z are coprime), multiply by a rational upper bound on log q, and add to the weighted C_l. This yields R. Consequently

    a log x - b log z + P(e) log 2 <= R.

If 5 log x >= e log 2, then 3 log z <=5 log x+log 2 and the left side is at least (a*e/5 + P(e)-b*(e+1)/3) log 2. A strict contradiction excludes the large-x branch. The code accepts only weight vectors with this strict test. Otherwise 5 log x <e log 2 and log z <=(e+1) log 2/3. Thus a log x <= R - P(e) log 2 + b*(e+1) log 2/3. Use rational lower/upper log bounds in the correct directions. Negative RHS is a contradiction; otherwise obtain integer bits B=ceil(5 log(x)_upper/log(2)_lower). Then x^5 <= 2^B.

## 4. Terminal integer search

With B<e, the equation and sign choices imply |z^3-2^e|=x^5. In particular z is odd and lies in the inclusive interval whose endpoints are computed by exact integer cube roots: floor_cuberoot(2^e-2^B-1)+1 and floor_cuberoot(2^e+2^B). No floating point arithmetic is used. Since the fifth power is odd degree, the set of fifth power residues is closed under negation. Therefore every candidate z must satisfy z^3-2^e being a fifth power residue modulo each sieve modulus. CRT enumerates precisely the intersection for the first moduli, and further filters preserve every solution. Exact fifth roots test survivors. Wide intervals are reported as unresolved (never discarded). The supplementary audit independently enumerates e=263 via progressions modulo 22 and direct residue tests. It finds the same single survivor, which is not an admissible fifth power.

## 5. Logarithm certification

For q>1 put t=(q-1)/(q+1). The positive series log(q)=2 sum_{j>=0} t^(2j+1)/(2j+1) has remainder after n terms at most 2 t^(2n+1)/((2n+1)(1-t^2)). With n=240, rounding the lower bound down and upper bound up to 1/100000 gives the rational enclosure used in the program. Fractions are exact. Every strict contradiction uses a rational lower bound; every loss uses a rational upper bound. Original results printed as integers and booleans are reproducible.

## 6. Review checklist and limitations

1. Verify Prop. 4.4(i) and its height bound as an accepted input. Its proof, and the underlying IUT computations, are not reproduced here.
2. Verify the applicability of Lemma 4.1 in both orientations, and the numerical dataset constants from Lemmas 4.5–4.6. The quoted constants are not recomputed from ramification theory here.
3. In particular verify the extension of (2.1) via Cor. 1.7 to this cube signature, as described above, and the volume bounds from Lemma 2.6. The program treats these as mathematical inputs; successful execution alone cannot certify them.
4. Check the weighted coefficient formulas and exceptional prime treatment against the code; the CSV files expose the resulting exact margins and selected weight indices.
5. Verify case coverage, terminal interval bounds and the modular filters. Run without optimization flags to retain assertions.
6. Distinguish a conditional result for prime p in signature (3,5,p) from a proof of the entire Beal conjecture. No other signatures, unconditional novelty claims, external peer review or quantum resource claims are certified by this archive.
