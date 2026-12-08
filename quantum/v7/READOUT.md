# CEC V7.1 — Redundant readout and majority decoding

## Design

The V7 ideal circuit produces a deterministic logical block bit b and does not measure a witness. V7.1 adds an optional physical readout protocol, not a change to the ideal correctness theorem.

- Default: execute the same block circuit 100 fresh times (shots), reset/reprepare each time, and accumulate the 100 measured bits. This retains the V7 width of at most 45 logical qubits per shot.
- Optional spatial repetition: immediately before the final measurement, use 99 CNOTs from the output flag to 99 initially zero qubits, then measure all 100 output qubits. For a full-width block the resulting logical width is 144. The ideal flag is a computational-basis bit; no unknown quantum state or witness is copied. This mode protects only against suitable independent errors in the redundant outputs, not a common error on the source flag.
- Count n0 and n1 for a single block. Return 1 if n1>n0, 0 if n0>n1, and inconclusive if tied. An optional acceptance threshold (e.g. 97/100) abstains when observed agreement is below the threshold; it is not a confidence level. A global zero requires complete coverage and no unresolved blocks. Incomplete runs and abstentions are never interpreted as zero.

## Proposition and proof

If the ideal bit is b and strictly fewer than n/2 of n redundant readouts are inverted, strict majority returns b. Indeed more than n/2 readouts equal b. With n=100, up to 49 inversions are correctable by majority; 50 may tie.

For independent Bernoulli inversions of probability p<1/2, E ~ Binomial(n,p). The probability of a wrong strict majority is P(E>n/2); the probability of error or tie is P(E>=ceil(n/2)). These are exact binomial tails. At n=100 and **assumed** p=0.03, they are respectively 4.9326751442375485e-50 and 1.6287675753784278e-48. These figures are mathematical predictions under the noise model, not measured hardware error rates. Observing 97 ones and 3 zeros returns 1 with 97% observed agreement; it does not establish the true p or guarantee the ideal bit.

For p in (0,1/2), Markov's inequality applied to exp(t E), with exp(t)=(1-p)/p, gives P(E>=n/2) <= [2 sqrt(p(1-p))]^n. For p=0 the error vanishes. Thus a rational conservative bound for n>=2 is [4p(1-p)]^floor(n/2). The V7 global block count is bounded by B=(18000-2)^3 * 2^18000. A union bound across B decisions gives min(1, B*[4p(1-p)]^floor(n/2)); no independence between blocks is required if the per-block model also holds conditional on past controller history. For p<=0.03, n=12001 is sufficient for this bound to be below 1e-9, verified with exact integers. This is a sufficient illustrative shot budget, not a minimum or a feasible global schedule. One hundred shots alone do not establish a global error guarantee at V7's astronomical block count.

## Hardware boundary

The above probability calculation assumes a calibrated independent-shot error bound relative to the ideal logical bit. A 3% readout-only error estimate is not a bound on the errors of the millions of gates in the V7 circuit. Spatial copies share the computed flag, and correlated errors, coherent errors, systematic bias and leakage are not removed by majority. Gate errors require a separate validated logical error model, error mitigation or fault-tolerant implementation. The 45 and 144 counts are logical circuit widths, not physical fault-tolerant resource estimates. No IBM hardware execution or noise calibration has been performed. The exact mathematical decision remains an ideal-model theorem; a finite noisy run gives a statistical decision, not a proof.

## Reproduction

From quantum/v7 (Python 3.10+, standard library):
```bash
python readout.py --zeros 3 --ones 97 --p 3/100
python readout.py --zeros 97 --ones 3
python test_readout.py
python global_decision.py --L 5 --exponents 2 2 2 --starts 3 4 2 --output positive.qasm
python readout.py --replicate positive.qasm positive_100.qasm --copies 100
```

Integrate a hardware sampler with `global_vote(jobs(L), sampler, shots=100)`, where sampler(job, shots) returns the counts for the circuit generated from that job. The caller is responsible for a complete job stream and independently justified noise assumptions. The controller is a generic classical adapter, not an IBM runtime submission. See tests_readout.txt for exact arithmetic and exhaustive 8-bit inversion-pattern tests.
