# DivisorSum128

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/nonicon/DivisorSum128/rank.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/nonicon/DivisorSum128/reward.svg)](https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Exact sum of all positive divisors, sigma(X), for up to 128 integers up to
2^62 - 1, in pure standard-library Python.

## How it works

- Trial division by the primes below 1000 strips small factors.
- A deterministic Miller-Rabin test with the seven bases that decide every
  integer below 2^64 recognises prime leftovers (strong pseudoprimes and
  Carmichael numbers included).
- Pollard's rho with Brent's cycle search and a gcd every 128 steps splits
  the remaining composites, restarting with the next polynomial constant
  whenever a cycle closes without a factor.
- Perfect squares (and fourth powers) factor through their square root.
- Sigma is the product of (p^(e+1) - 1) / (p - 1) over the factorization,
  in exact Python integers, so sums past 2^64 stay correct. Repeated inputs
  are answered from a cache.

## Run

`main.py` reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default
`/input`): a count N followed by N integers. It writes one sigma value per
line to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default
`/output`).
