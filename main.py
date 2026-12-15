#!/usr/bin/env python3
"""Prime factorisation of up to 128 integers below 2^62, as fast as Python allows.

Contract
--------
Grading mode: the batch is read from /input/<id>.in (the only file in
/input) and the answers go to /output/<id>.out, one line per input
number, prime factors in non-decreasing order separated by single
spaces.  Local mode (no /input directory): read stdin, write stdout.

Input: line 1 is N (1..128), then N integers X with 2 <= X < 2^62.

Method
------
Three stages, cheapest first, so most numbers never reach the expensive
one:

1. Small-factor strip.  The primes up to 1000 are packed into primorial
   chunks (each chunk product below 2^62).  One C-level gcd per chunk
   tells whether any prime in that chunk divides the number; only then
   are those primes tried individually, dividing out every copy.  A
   remainder below 1009^2 with no factor up to 1000 is prime outright.
2. Deterministic Miller-Rabin for the remainder, with the seven bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022 (Sinclair's set),
   proven exact for every n below 2^64.  Small prime bases would not
   do: 341550071728321 is a strong pseudoprime to all of 2..17, and
   numbers like it are exactly what weak primality tests misjudge.
   The modular exponentiations run in C.
3. Pollard's rho with Brent's cycle search for the composites that
   remain, with gcd batching: differences are multiplied into one
   accumulator and a single gcd is taken per batch of 128 steps, and
   the inner loop is unrolled.  Perfect squares and cubes are caught
   before rho (an integer square root is far cheaper than a rho run
   against a squared large prime).  Seeds are fixed constants, so the
   output is byte-identical between runs.

Repeated input values are answered from a cache.  Standard library
only, no network.
"""

import os
import sys
from math import gcd, isqrt


def _small_prime_chunks(limit=1000):
    """Primes up to `limit`, packed into (product, primes) chunks.

    Each chunk product stays below 2^62 so a gcd against an input
    number is a small, fast C operation.
    """
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    chunks = []
    product = 1
    primes = []
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        if product > (1 << 62) // p:
            chunks.append((product, tuple(primes)))
            product = 1
            primes = []
        product *= p
        primes.append(p)
    if primes:
        chunks.append((product, tuple(primes)))
    return tuple(chunks)


_CHUNKS = _small_prime_chunks()
# A survivor of the strip with no factor <= 1000 and value below this
# bound has no room for two factors above 1000, so it is prime.
_PRIME_BELOW = 1009 * 1009

# Sinclair's deterministic Miller-Rabin bases, exact below 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Exact primality for n < 2^62 with no prime factor <= 1000."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """One nontrivial factor of composite n (no prime factor <= 1000).

    Brent's variant of Pollard's rho: the anchor x teleports to y at
    doubling intervals, differences y - x are folded into one product
    accumulator, and one gcd per 128 steps replaces a gcd per step.
    Differences are folded into the accumulator four at a time, so the
    modular reduction of the accumulator also runs once per four
    steps.  The polynomial is y -> y^2 + c with fixed seeds; c
    advances only in the rare case a whole run collapses onto n
    itself.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                batch = r - k
                if batch > 128:
                    batch = 128
                for _ in range(batch // 4):
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * (x - y) % n
                for _ in range(batch & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # Both factors landed in the last batch: replay it step by
            # step to separate them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 2


def _factor_rest(n, out):
    """Append the prime factors of n (no prime factor <= 1000) to out."""
    if n == 1:
        return
    if n < _PRIME_BELOW or _is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        _factor_rest(root, out)
        _factor_rest(root, out)
        return
    # Cube check: float cube root is within a couple of units at this
    # size; verify candidates exactly before trusting one.
    guess = round(n ** (1.0 / 3.0))
    for cand in (guess - 1, guess, guess + 1):
        if cand > 1 and cand * cand * cand == n:
            _factor_rest(cand, out)
            _factor_rest(cand, out)
            _factor_rest(cand, out)
            return
    d = _rho(n)
    _factor_rest(d, out)
    _factor_rest(n // d, out)


def factor_line(x):
    """The answer line for one input number: factors, space separated."""
    out = []
    n = x
    for product, primes in _CHUNKS:
        if n == 1:
            break
        if gcd(n, product) > 1:
            for p in primes:
                if n % p == 0:
                    while n % p == 0:
                        n //= p
                        out.append(p)
                    if n == 1:
                        break
    if n > 1:
        _factor_rest(n, out)
    out.sort()
    return " ".join(map(str, out))


def solve(data):
    """Answer bytes for one batch: N, then N integers."""
    values = data.split()
    if not values:
        return b""
    count = int(values[0])
    numbers = [int(v) for v in values[1:1 + count]]
    cache = {}
    lines = []
    for x in numbers:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    names = []
    if os.path.isdir("/input"):
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join("/input", name), "rb") as handle:
                answer = solve(handle.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "wb") as handle:
                handle.write(answer)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
