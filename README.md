# Divisor Sum Sprint — primorial strip, p-1 stages, resumable Brent rho

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Samot72/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Samot72/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-entry/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python entry: given N (1–128) and N integers X with
2 ≤ X ≤ 2^62 − 1, print σ(X), the sum of all positive divisors of X,
one per line.

## How it works

Factorisation is the whole game, so `main.py` layers cheap screens
before expensive ones:

1. **Primorial gcd strip** — four gcds against primorial chunks screen
   every prime up to 181 at once; only primes actually dividing the
   gcd are trial-divided out with their exponents.
2. **Square shortcut + deterministic Miller–Rabin** — a perfect square
   recurses on its root (doubled multiplicity); primality uses tiered
   base sets, ending in the 7-base set that is deterministic for the
   full 64-bit range, so primes cost only a few C-level `pow` calls.
3. **Pollard p−1 stage 1** (B = 1000) — one modular exponentiation
   with exponent lcm(1..1000) splits any factor whose p−1 is
   1000-smooth.
4. **Bounded Brent rho** — phases up to length 8192 with batched gcd
   (block 128, unrolled inner loops) catch factors up to about 2^26.
   The rho state is resumable, so nothing is repeated later.
5. **Pollard p−1 stage 2** — reusing the stage-1 value, it tests
   a^r for every prime r in (1000, 30000] by walking prime gaps with
   precomputed gap powers and batched gcds, splitting factors whose
   p−1 is 1000-smooth times one prime up to 30000.
6. **Resume Brent rho** to completion for whatever is left, retrying
   with fresh polynomials only if both factors collide together.

Duplicate inputs are answered from a cache. All arithmetic is exact
Python integers, so σ(X) values beyond 2^64 are printed correctly.

## Run

The grader runs `python3 -P -s main.py`; the program reads the only
file in `/input` (`<id>.in`: N, then N lines) and writes
`/output/<id>.out`. With no `/input` directory it falls back to
stdin/stdout for local testing:

```sh
printf '3\n2\n12\n999999937\n' | python3 main.py
# 3
# 28
# 999999938
```

Verified against all four kit examples (including the 128-number
full example, ~92 ms wall including interpreter start on the build
machine) and against brute force / symbolic σ on random, prime,
semiprime, prime-power and boundary cases.

## License

MIT — see [LICENSE](LICENSE).
