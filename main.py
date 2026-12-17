#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Divisor-sum sprint: sigma(X) for up to 128 integers X < 2^62.

Contract: read the single <id>.in file in /input, write /output/<id>.out.
With no input file present, fall back to stdin -> stdout (local testing).
MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR override the directories.

Method (standard optimal pipeline, deterministic parameters only):
  1. primorial-GCD extraction of small prime factors (primes <= 100),
  2. perfect-square fast path via isqrt,
  3. deterministic Miller-Rabin for < 2^64 (Sinclair's seven bases;
     the 2/7/61 set below its proven bound),
  4. Pollard-Brent rho with batched gcd, retrying with the next
     deterministic (start, constant) pair whenever a run collapses.
Repeated inputs are cached. Output is assembled once and written once,
so two runs over the same input are byte-identical.
"""

import os
import sys
from math import gcd, isqrt

_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p

# Deterministic for n < 2^64 (Jim Sinclair's base set).
_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Deterministic for n < 4_759_123_141 (Jaeschke).
_MR_BASES_SMALL = (2, 7, 61)
_MR_SMALL_BOUND = 4759123141

_RHO_BATCH = 128


def _is_prime(n):
    """Deterministic primality for n < 2^64.

    Caller guarantees n is coprime to every prime <= 100 (or n itself is
    one of them, handled before the call), so no small-factor screen here.
    """
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    bases = _MR_BASES_SMALL if n < _MR_SMALL_BOUND else _MR_BASES_64
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite n.

    Deterministic parameter ladder: attempt k starts from y = 2 + k with
    polynomial x^2 + (1 + k). A run whose batched gcd collapses to n and
    cannot be rescued by backtracking falls through to the next attempt,
    which also defeats inputs where x^2 + 1 from 2 cycles factor-free.
    """
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        y = 2 + attempt
        c = 1 + attempt
        attempt += 1
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = _RHO_BATCH if r - k > _RHO_BATCH else r - k
                for _ in range(take):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += take
            r <<= 1
        if g == n:
            # Backtrack one step at a time through the final batch.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Collapsed run: retry with the next deterministic parameters.


def _factor_into(n, mult, out):
    """Add the prime factorization of n to dict out, exponents scaled
    by mult (used by the perfect-square path)."""
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # g holds each distinct small prime factor of n exactly once;
        # shrink it as factors are consumed and stop as soon as it is
        # exhausted instead of probing all 25 primes every time.
        for p in _SMALL_PRIMES:
            if g == 1:
                break
            if p * p > g:
                # What remains of g is a single prime factor.
                p = g
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e * mult
                break
            if g % p == 0:
                g //= p
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e * mult
        if n == 1:
            return
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        _factor_into(r, mult * 2, out)
        return
    if _is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    d = _pollard_brent(n)
    _factor_into(d, mult, out)
    _factor_into(n // d, mult, out)


def _sigma(n, cache):
    hit = cache.get(n)
    if hit is not None:
        return hit
    factors = {}
    _factor_into(n, 1, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[n] = total
    return total


def _solve(data):
    nums = data.split()
    if not nums:
        return b""
    count = int(nums[0])
    values = [int(tok) for tok in nums[1:1 + count]]
    cache = {}
    lines = [str(_sigma(v, cache)) for v in values]
    return ("\n".join(lines) + "\n").encode()


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    in_name = None
    try:
        for name in sorted(os.listdir(input_dir)):
            if name.endswith(".in"):
                in_name = name
                break
    except OSError:
        in_name = None
    if in_name is not None:
        with open(os.path.join(input_dir, in_name), "rb") as fh:
            data = fh.read()
        result = _solve(data)
        os.makedirs(output_dir, exist_ok=True)
        out_path = os.path.join(output_dir, in_name[:-3] + ".out")
        with open(out_path, "wb") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(_solve(data))


if __name__ == "__main__":
    main()
