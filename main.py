"""Crack 128 Big Numbers: Fastest Python Factorer.

Reads /input/<id>.in: line 1 is N (1..128), then N integers X with
2 <= X <= 2**62 - 1. Writes /output/<id>.out with N lines, line i
listing the prime factors of X in non-decreasing order separated by
single spaces. With no /input files present it falls back to reading
stdin and writing stdout, which is how the public sample is checked.

Method, cheapest first:
  * trial division by every prime up to 1000 (most random inputs shed
    their small factors here and never reach the heavy machinery),
  * a deterministic Miller-Rabin test that is exact below 2**64,
  * Brent's variant of Pollard's rho with gcd batching for the hard
    composite cores that remain.
Everything is exact integer arithmetic; nothing is probabilistic in
its answer, only in how quickly rho happens to land a factor.
"""

import math
import os
import random
import sys


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i, is_p in enumerate(sieve) if is_p]


SMALL_PRIMES = _small_primes()

# Deterministic Miller-Rabin witness set, exact for every n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho_brent(n, rng):
    """One nontrivial factor of an odd composite n, Brent-style."""
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 256
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # The batched product collapsed mod n; walk the last block
            # one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(x - ys, n)
            if g == n:
                continue  # unlucky polynomial; retry with fresh values
        return g


def _factor_into(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _rho_brent(n, random.Random(n))
    _factor_into(d, out)
    _factor_into(n // d, out)


def factor_line(x):
    """The output line for one X: its prime factors, ascending."""
    out = []
    n = x
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        _factor_into(n, out)
        out.sort()
    return " ".join(map(str, out))


def solve_text(text):
    nums = text.split()
    if not nums:
        return ""
    count = int(nums[0])
    values = [int(v) for v in nums[1:1 + count]]
    return "".join(factor_line(v) + "\n" for v in values)


def main():
    in_dir, out_dir = "/input", "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name)) as fh:
                result = solve_text(fh.read())
            stem = name[:-3]
            with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
