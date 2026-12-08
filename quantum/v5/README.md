# CEC V5 — Triangle-group descent research

This is a research construction, not a global Beal decision algorithm. It inherits the 437-signature conditional V3 list.

## Exact rational normalization

For positive pairwise coprime bases satisfying x^r + y^s = z^t, the reduced ratio u/v = x^r/z^t determines the primitive terms u, v-u, v. Conversely, if 0<u<v, gcd(u,v)=1, and these three integers are perfect powers with respective exponents r,s,t and roots at least 2, then they give a primitive solution. This equivalence was tested on 64 small signatures against direct enumeration.

## Why a direct abelian triangle quotient fails

For pairwise coprime r,s,t the abelianization of the triangle group <A,B,C | A^r=B^s=C^t=ABC=1> is trivial. Indeed in an additive abelian image, multiplying A+B+C=0 by st gives st A=0, while r A=0; coprimality gives A=0. Likewise B=C=0. Consequently a binary linear quotient of this particular monodromy group cannot retain nontrivial ramification. This is not an impossibility theorem for every other algebraic compression.

## Constructed nonabelian representations

Choose a prime q congruent to 1 modulo 2 lcm(r,s,t), and a generator g of F_q^*. Set alpha=g^((q-1)/(2r)), beta=g^((q-1)/(2s)), gamma=g^((q-1)/(2t)). Let A=diag(alpha,alpha^-1), B=[[x,1],[xy-1,y]], x+y=beta+beta^-1, alpha*x+alpha^-1*y=gamma+gamma^-1, and C=(AB)^-1. These trace equations have a unique solution because alpha != alpha^-1. Determinants are one. The eigenvalues of A,B,AB have exact orders 2r,2s,2t, so their projective orders are r,s,t. The matrices give an image in PSL(2,q). The code verifies determinant, exact orders, ABC=1 and noncommutativity for all 437 signatures. We do not assert that every image is the entire ambient group.

For (3,5,7), a separate small-field search over F_29 yields a generated group of order 12180 by explicit closure enumeration. Its regular complex branched cover has genus 1973 by Riemann-Hurwitz. A label needs 14 bits, but that is neither a 14-qubit existence circuit nor a bound on rational points, twists, or arithmetic work. The split-field construction has ambient label sizes of 18–56 bits.

## Missing arithmetic bridge

The monodromy representation is not an encoding of all rational parameters. A complete descent must construct an algebraic cover, control ramification and enumerate the relevant arithmetic twists, and provide an exact admissible rational-point lifting predicate. A finite group alone does not guarantee an efficient existence test. Classical Darmon–Granville descent and the following recent preprints are relevant, but we have not independently audited their proofs:

- Darmon–Granville (1995), https://doi.org/10.1112/blms/27.6.513
- Chocian (22 Sep 2026), https://arxiv.org/abs/2609.26996
- Jaswal (25 Sep 2026), https://manvirjaswal.github.io/papers/x5-y3-z7/

The two latter preprints claim exclusion of (3,5,7); retain the inherited signature until the result is accepted as an input or independently verified. The general algorithmic Mordell route conditional on Alpöge is https://amosturchet.github.io/0812-consequences/ ; effectivity does not imply feasible complexity.

## Reproduce

Python 3.10+ standard library. Run with assertions enabled. Generate the full 1311-row V3 plan from the V3 generator first (earlier CSV uploads may be truncated). Then run:
```
python triangle_quotient.py ../v3/global_plan.csv
```
The script regenerates triangle_plan.csv and results.json. No quantum hardware is used.
