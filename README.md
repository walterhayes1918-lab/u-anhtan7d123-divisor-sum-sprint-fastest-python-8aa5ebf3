# Divisor Sum Sprint — Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/walterhayes1918-lab/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/walterhayes1918-lab/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Computes sigma(X), the sum of all positive divisors, for up to 128
integers X with 2 <= X < 2^62, exactly (results may exceed 2^64).

## Contract

- Entry point: `main.py` at the repository root, run with
  `python3 -P -s main.py`, Python 3.13, standard library only.
- Reads the single `<id>.in` file in `/input` and writes
  `/output/<id>.out`. With no input file present it falls back to
  stdin -> stdout for local testing.
  `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override the directories.
- Input: first line N (1..128), then N integers (repeats allowed).
- Output: one sigma(X) per line, in input order.

## Method

Standard optimal pipeline with deterministic parameters only, so two
runs over the same input are byte-identical:

1. Primorial-GCD extraction of small prime factors (primes <= 100):
   one C-speed `gcd` against the primorial decides whether any small
   factor exists at all.
2. Perfect-square fast path via `isqrt` (prime squares and squared
   composites never reach rho).
3. Deterministic Miller-Rabin for < 2^64 using Sinclair's seven bases
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022), with the
   2/7/61 set below its proven bound of 4,759,123,141. Strong
   pseudoprimes and Carmichael numbers are classified correctly.
4. Pollard-Brent rho with batched gcd for the remaining composites;
   a collapsed run retries with the next deterministic
   (start, constant) pair, which also defeats inputs where
   x^2 + 1 from 2 cycles without exposing a factor.
5. Repeated inputs are served from a cache; the whole output is
   assembled in memory and written in a single write.

## License

MIT — see `LICENSE`.
