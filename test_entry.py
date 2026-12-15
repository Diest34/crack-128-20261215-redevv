#!/usr/bin/env python3
"""Local test suite for main.py.  Run: python3 test_entry.py

Counts every check and prints the exact pass count.  Kit examples are
checked when the kit directory sits next to this repo (../*-kit);
otherwise that part is skipped and reported.
"""

import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main as entry

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKS = 0


def check(condition, label):
    global CHECKS
    CHECKS += 1
    if not condition:
        raise AssertionError(label)


def run_stdin(text):
    proc = subprocess.run([sys.executable, os.path.join(HERE, "main.py")],
                          input=text.encode(), capture_output=True)
    check(proc.returncode == 0, f"exit code {proc.returncode}: {proc.stderr!r}")
    return proc.stdout.decode()


def naive_factor(x):
    out = []
    d = 2
    while d * d <= x:
        while x % d == 0:
            out.append(d)
            x //= d
        d += 1 if d == 2 else 2
    if x > 1:
        out.append(x)
    return out


def is_prime_reference(n):
    """Independent deterministic Miller-Rabin (first 12 prime bases)."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime(start):
    n = start if start % 2 else start + 1
    while not is_prime_reference(n):
        n += 2
    return n


def verify_line(x, line):
    factors = [int(v) for v in line.split()]
    product = 1
    for f in factors:
        product *= f
    check(product == x, f"product of {line!r} != {x}")
    check(factors == sorted(factors), f"not sorted: {line!r}")
    check(all(is_prime_reference(f) for f in factors),
          f"composite factor in {line!r}")


def main():
    # 1. Brief sample, exact bytes through stdin.
    out = run_stdin("3\n360\n999999937\n1000000016000000063\n")
    check(out == "2 2 2 3 3 5\n999999937\n1000000007 1000000009\n",
          f"sample mismatch: {out!r}")

    # 2. Known-answer edge cases.
    known = {
        2: "2",
        3: "3",
        4: "2 2",
        360: "2 2 2 3 3 5",
        561: "3 11 17",                      # Carmichael
        1105: "5 13 17",                     # Carmichael
        2047: "23 89",                       # spsp base 2
        3215031751: "151 751 28351",         # spsp bases 2,3,5,7
        2152302898747: None,                 # spsp bases 2..11
        3474749660383: None,                 # spsp bases 2..13
        341550071728321: "10670053 32010157",  # spsp bases 2..17
        3825123056546413051: None,           # spsp bases 2..23
        4611686018427387903: "3 715827883 2147483647",   # 2^62 - 1
        4611686018427387847: "4611686018427387847",       # prime, 2^62 - 57
        2305843009213693951: "2305843009213693951",       # prime, 2^61 - 1
        2305843009213693952: " ".join(["2"] * 61),        # 2^61
        4052555153018976267: " ".join(["3"] * 39),        # 3^39
        999999874000003969: "999999937 999999937",        # prime square
        4294967297: "641 6700417",           # Fermat F5
        1000000016000000063: "1000000007 1000000009",
    }
    for x, expected in known.items():
        line = entry.factor_line(x)
        if expected is not None:
            check(line == expected, f"factor({x}) = {line!r}, want {expected!r}")
        verify_line(x, line)

    # Prime powers and p^2 q with large primes.
    p = next_prime(1 << 28)
    q = next_prime((1 << 31) - 100000)
    for x in (p * p, p ** 3, p * p * q, q * q, next_prime(10 ** 6) ** 2 * q):
        if x < (1 << 62):
            verify_line(x, entry.factor_line(x))

    # 3. Random small/medium values against naive trial division.
    rng = random.Random(20261215)
    for _ in range(400):
        x = rng.randrange(2, 10 ** 7)
        check(entry.factor_line(x) == " ".join(map(str, naive_factor(x))),
              f"naive mismatch at {x}")
    for _ in range(120):
        x = rng.randrange(2, 10 ** 12)
        check(entry.factor_line(x) == " ".join(map(str, naive_factor(x))),
              f"naive mismatch at {x}")

    # 4. Random constructed values across the full range: product of
    # known primes must come back as exactly those primes.
    for _ in range(160):
        factors = []
        x = 1
        for _ in range(rng.randrange(1, 5)):
            bits = rng.choice((10, 16, 20, 24, 28, 31))
            prime = next_prime(rng.randrange(1 << (bits - 1), 1 << bits))
            if x * prime >= (1 << 62):
                break
            x *= prime
            factors.append(prime)
        if x < 2:
            continue
        check(entry.factor_line(x) == " ".join(map(str, sorted(factors))),
              f"constructed mismatch at {x}")

    # Uniform draws: verify product, order, primality of every factor.
    for _ in range(80):
        x = rng.randrange(2, 1 << 62)
        verify_line(x, entry.factor_line(x))

    # Duplicates and N=1 through solve().
    check(entry.solve(b"1\n2\n") == b"2\n", "N=1")
    check(entry.solve(b"3\n360\n360\n7\n") == b"2 2 2 3 3 5\n2 2 2 3 3 5\n7\n",
          "duplicates")

    # 5. Public kit examples, exact bytes, when the kit is present.
    kit_examples = None
    parent = os.path.dirname(HERE)
    for name in sorted(os.listdir(parent)):
        candidate = os.path.join(parent, name)
        if name.endswith("-kit") and os.path.isdir(candidate):
            for root, _dirs, files in os.walk(candidate):
                if "p2-full.in" in files:
                    kit_examples = os.path.dirname(root)
    if kit_examples:
        for case in ("ex1-brief", "ex2-edges", "p1-practice", "p2-full"):
            with open(os.path.join(kit_examples, "input", case + ".in"), "rb") as fh:
                data = fh.read()
            with open(os.path.join(kit_examples, "reference", case + ".out"), "rb") as fh:
                expected = fh.read()
            start = time.perf_counter()
            got = entry.solve(data)
            elapsed = time.perf_counter() - start
            check(got == expected, f"kit example {case} mismatch")
            print(f"kit {case}: exact, solve {elapsed * 1000:.1f} ms")
    else:
        print("kit examples not found next to repo; skipped")

    # 6. Benchmarks.  Hidden-like mix per the kit rules: at most about
    # 5 numbers with two prime factors above 2^28 and at most about 11
    # with two above 2^24; the rest primes, smooth numbers and
    # small-times-large products with the small factor at most 2^24.
    def semiprime(bits):
        a = next_prime(rng.randrange(1 << (bits - 1), 1 << bits))
        b = next_prime(rng.randrange(1 << (bits - 1), 1 << bits))
        return a * b

    hidden_like = [semiprime(31) for _ in range(5)]
    hidden_like += [semiprime(27) for _ in range(6)]
    hidden_like += [next_prime(rng.randrange(1 << 60, 1 << 62))
                    for _ in range(40)]
    hidden_like += [next_prime(int(10 ** rng.uniform(3, 7)))
                    * next_prime(rng.randrange(1 << 40, 1 << 52))
                    for _ in range(40)]
    while len(hidden_like) < 128:
        x = 1
        for _ in range(rng.randrange(3, 9)):
            x *= rng.choice((2, 3, 5, 7, 11, 13, 17, 19, 23, 29))
            if x >= (1 << 61):
                break
        hidden_like.append(x)
    batch = ("\n".join([str(len(hidden_like))]
                       + [str(x) for x in hidden_like]) + "\n").encode()
    times = []
    for _ in range(3):
        start = time.perf_counter()
        entry.solve(batch)
        times.append(time.perf_counter() - start)
    print(f"hidden-like 128 batch: min {min(times) * 1000:.1f} ms "
          f"(cap 750 ms incl. interpreter start)")
    check(min(times) < 0.75, "hidden-like batch over cap")

    # Stress only (far beyond the hidden mix): 32 hard semiprimes.
    stress = [semiprime(31) for _ in range(32)]
    batch = ("\n".join([str(len(stress))] + [str(x) for x in stress])
             + "\n").encode()
    start = time.perf_counter()
    entry.solve(batch)
    elapsed = time.perf_counter() - start
    print(f"stress 32 hard semiprimes: {elapsed * 1000:.1f} ms "
          f"({elapsed / 32 * 1000:.1f} ms each)")

    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
