# kairn-divisor-sum
[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/gateof21th/kairn-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/gateof21th/kairn-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of divisors sigma(X) for up to 128 integers X up to 2^62 - 1,
in pure Python 3.13 standard library (`main.py`).

Algorithm: all numbers are factored together. Small prime factors up to
251 are stripped by trial division (resolving smooth numbers and small
prime powers), remaining cofactors are proved prime or composite with
deterministic Miller-Rabin (tiered base sets below known strong-pseudoprime
thresholds, Sinclair's seven bases for the full 64-bit range, so strong
pseudoprimes and Carmichael numbers are rejected), perfect squares are
split with an exact integer square root, and the remaining composites are
factored with Brent's Pollard rho with batched gcd.

The Pollard search is packed across numbers by the Chinese remainder
theorem: one Brent iteration modulo the product of a group's numbers
advances the iteration modulo every number in the group at once, sharing
the Python loop overhead that dominates a per-number search. Groups start
at eight lanes so easy lanes factor almost for free while hard lanes run,
found lanes are removed so the packed modulus shrinks, and groups split
to four lanes for the long haul once the stage length shows the remaining
lanes are genuinely hard. A lane whose polynomial cycles without a factor
is retried alone with a different polynomial. Sigma is then computed
exactly from the prime factorisation, with duplicates and repeated
cofactors cached.
