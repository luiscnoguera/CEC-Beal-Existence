#!/usr/bin/env python3
"""Exact state-vector simulation of one Grover iteration, four candidates.
Only the output flag is reported. This verifies a promise example, not Beal.
No quantum device, floating-point arithmetic, or dependencies are used.
"""
from fractions import Fraction as F
from itertools import product


def decision_probabilities(predicate):
    # Initial H tensor H |00> has four amplitudes exactly 1/2.
    state = [F(1, 2)] * 4
    # Phase kickback: apply (-1)**f(j) to the amplitude of j.
    state = [(-a if predicate(j) else a) for j, a in enumerate(state)]
    # Diffusion: reflection about the uniform state.
    mean = sum(state) / len(state)
    state = [2 * mean - a for a in state]
    # Clean predicate oracle computes the flag. Measuring only the flag
    # has probabilities given by summing squared amplitudes in each subspace.
    return tuple(sum((a*a for j, a in enumerate(state) if int(predicate(j)) == b), F(0)) for b in (0, 1))


def main():
    for values in product((False, True), repeat=4):
        m = sum(values)
        if m not in (0, 1):
            continue
        p0, p1 = decision_probabilities(lambda j: values[j])
        assert (p0, p1) == (1-bool(m), bool(m))
    print('Promise cases tested: 5 (zero or one marked record out of four).')
    print('Existence flag is deterministic for all five ideal cases.')
    # Counterexample showing that no promise-free exact OR is claimed.
    p0, p1 = decision_probabilities(lambda j: j < 2)
    assert (p0,p1) == (F(1,2),F(1,2))
    print('Outside the promise, two marked records: P(0)=1/2, P(1)=1/2.')
    print('No witness was returned; no Beal instance or hardware was tested.')


if __name__ == '__main__':
    main()
