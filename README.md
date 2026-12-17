# Divisor Sum Sprint — fastest Python

Entry for the make.fun bounty
[u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
print the exact sum of all positive divisors sigma(X) for up to 128
integers X with 2 <= X <= 2^62 - 1, least CPU time wins.

## How it runs

The grader runs `python3 -P -s main.py` (Python 3.13, standard library
only, no network). The program reads the single file `/input/<id>.in`
(first line N, then N lines each holding one X) and writes one exact
sigma(X) per line to `/output/<id>.out`, in input order. Duplicate X
values are answered from a cache. Output is deterministic: two runs on
the same input write identical bytes.

## Method

- **Primorial-gcd strip:** one `gcd(n, primorial)` against the product
  of the primes up to 200 replaces trial division by each prime; only
  primes actually dividing n are then divided out with exponents.
- **Perfect-square shortcut:** `isqrt` detects squares (including
  squares of primes and of semiprimes) and factors the root once,
  doubling exponents.
- **Deterministic Miller-Rabin:** the seven bases
  2, 325, 9375, 28178, 450775, 9780504, 1795265022, proven exact for
  every n < 2^64, so strong pseudoprimes to small prime bases and
  Carmichael numbers are judged correctly.
- **Pollard-Brent rho:** Brent cycle search with batched gcd every 256
  steps, the batch product reduced mod n every 4 steps to save modular
  reductions. If a batch catches both factors at once it is replayed
  step by step; if a polynomial cycles without splitting n (the
  x^2 + 1 failure mode), it retries with the next constant.
- **Exact sigma:** product over prime powers of (p^(e+1) - 1)/(p - 1)
  in arbitrary-precision integers, so sums past 2^64 stay exact.

## Validation

Checked locally against an independent reference (trial division by
primes below 1000, same deterministic Miller-Rabin, plain Pollard-Brent
with gcd every 128 steps — the house reference described in the rules)
and against brute-force divisor enumeration for small X: public-example
numbers and answers from the brief, the named edge numbers (2^62 - 1,
2^62 - 57, 2^61, 3^39, prime squares, strong pseudoprimes, Carmichael
561, the rho-failure product 2789 x 1277), and synthetic hidden-style
suites mixing hard semiprimes, large primes, smooth numbers, squares
and uniform draws all agree exactly, at roughly half the reference
implementation's CPU time on the same synthetic suite.

## License

MIT — see LICENSE.
