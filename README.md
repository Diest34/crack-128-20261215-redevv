# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Diest34/crack-128-20261215-redevv/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Diest34/crack-128-20261215-redevv/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A prime factorer for up to 128 integers below 2^62, written for the
[make.fun bounty of the same name](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).
Every hidden case must finish under 0.75 s and the lowest CPU time
wins, so the program is built to be fast as well as exact.

## How it works

`main.py` (Python 3, standard library only, no network, deterministic)
reads the batch from `/input/<id>.in` — line 1 is N, then N integers
X with 2 <= X < 2^62 — and writes one line per number to
`/output/<id>.out`: its prime factors in non-decreasing order,
separated by single spaces. With no `/input` directory it falls back
to stdin → stdout for local use. Repeated values are answered from a
cache.

Three stages, cheapest first:

1. **Small-factor strip.** The primes up to 1000 are packed into
   primorial chunks (each chunk product below 2^62). One C-level gcd
   per chunk tells whether any prime in that chunk divides the
   number; only then are those primes tried individually, dividing
   out every copy. A remainder below 1009^2 with no factor up to 1000
   is prime outright.
2. **Deterministic Miller-Rabin.** The seven bases 2, 325, 9375,
   28178, 450775, 9780504, 1795265022 (Sinclair's set) are proven
   exact for every n below 2^64. Small prime bases would not do:
   341550071728321 is a strong pseudoprime to all of 2..17, and
   numbers like it are exactly what weak primality tests misjudge.
3. **Pollard-Brent rho.** The composites that remain are split with
   Brent's cycle search and gcd batching: differences are folded into
   one accumulator four at a time and a single gcd is taken per 128
   steps. Perfect squares and cubes are caught before rho, since an
   integer root is far cheaper than a rho run against a squared large
   prime. Seeds are fixed constants, so output is byte-identical
   between runs.

## Run it

```sh
python3 main.py < sample.txt   # local stdin/stdout fallback
python3 test_entry.py          # local test suite
```

In grading, the program is run once per test case and reads
`/input/<id>.in`, writing `/output/<id>.out`.

## Verification

- Brief sample reproduced exactly:
  `2 2 2 3 3 5` / `999999937` / `1000000007 1000000009`.
- All four public kit examples (ex1-brief, ex2-edges, p1-practice,
  p2-full) reproduced byte-for-byte, each solving in roughly
  15–55 ms locally.
- `test_entry.py`: 1012 checks — known-answer edges (2, prime powers
  2^61 and 3^39, 2^62 − 1, the largest prime below 2^62, Carmichael
  numbers, and the published strong pseudoprimes to bases 2..11,
  2..13, 2..17 and 2..23), 520 random values cross-checked against
  naive trial division, 160 constructed products of known primes,
  80 uniform draws below 2^62 verified factor by factor, plus a
  hidden-like 128-number batch (5 hard semiprimes, 6 medium, primes,
  small-times-large products and smooth numbers) solving in about
  130 ms locally, well inside the 0.75 s cap.

## Referral

Built with [make.fun](https://make.fun) — referral code `y12bs3e6`.

## License

MIT — see [LICENSE](LICENSE).
