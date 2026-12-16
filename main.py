"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Pipeline per number:
  1. Strip small prime factors with primorial gcds (primes up to 181).
  2. Perfect-square shortcut, then deterministic Miller-Rabin for < 2^64
     (tiered base sets; the 7-base set valid for all of 64-bit range).
  3. For a hard composite: Pollard p-1 stage 1 (B=1000, one C-level pow),
     a bounded Brent rho run (phases up to 8192, catches factors to ~2^26),
     Pollard p-1 stage 2 over primes 1000..30000 reusing the stage-1 value,
     then resume the same Brent rho sequence to completion.

Reads /input/<id>.in, writes /output/<id>.out (falls back to stdin/stdout
when /input is absent, for local runs).
"""

import os
from math import gcd, isqrt

# Primorial chunks: (product of the primes, the primes). Each product fits
# in 62 bits so one gcd screens a whole chunk.
CHUNKS = (
    (614889782588491410, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)),
    (3749562977351496827, (53, 59, 61, 67, 71, 73, 79, 83, 89, 97)),
    (4343678784233766587, (101, 103, 107, 109, 113, 127, 131, 137, 139)),
    (538945254996352681, (149, 151, 157, 163, 167, 173, 179, 181)),
)
NEXT_PRIME = 191  # first prime after the last chunk

BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_E1000 = None   # lcm(1..1000) exponent for p-1 stage 1
_GAPS = None    # half-gaps between consecutive primes in (1000, 30000]


def _init_pm1():
    """Build the p-1 stage-1 exponent and stage-2 prime gaps (once)."""
    global _E1000, _GAPS
    bound = 30000
    sieve = bytearray(b"\x01") * (bound + 1)
    sieve[:2] = b"\x00\x00"
    for i in range(2, 174):
        if sieve[i]:
            sieve[i * i:bound + 1:i] = b"\x00" * ((bound - i * i) // i + 1)
    primes = [i for i in range(3, bound + 1, 2) if sieve[i]]
    exp = 2 ** 9  # 2^9 <= 1000 < 2^10
    for p in primes:
        if p > 1000:
            break
        pe = p
        while pe * p <= 1000:
            pe *= p
        exp *= pe
    _E1000 = exp
    stage2 = [p for p in primes if p > 1000]
    _GAPS = bytes((b - a) // 2 for a, b in zip(stage2, stage2[1:]))


def is_prime(m):
    """Deterministic Miller-Rabin for m < 2^64 (m odd, no small factors)."""
    if m >= 2152302898747:
        bases = BASES_64
    elif m >= 4759123141:
        bases = (2, 3, 5, 7, 11)
    elif m >= 3215031751:
        bases = (2, 7, 61)
    else:
        bases = (2, 3, 5, 7)
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= m:
            a %= m
            if a == 0:
                continue
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def rho_phases(n, c, y, r, q, cap):
    """Brent rho phases with phase length at most cap.

    Returns (g, y, r, q): g is a proper factor, 0 if this polynomial
    failed (both factors collided together), or None if the cap was
    reached first -- in that case (y, r, q) is resumable state.
    """
    g = 1
    x = ys = y
    while g == 1:
        if r > cap:
            return None, y, r, q
        x = y
        i = r
        while i >= 8:
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            y = (y * y + c) % n; y = (y * y + c) % n
            i -= 8
        while i:
            y = (y * y + c) % n
            i -= 1
        k = 0
        while k < r:
            ys = y
            lim = 128 if r - k > 128 else r - k
            i = lim
            while i >= 8:
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                y = (y * y + c) % n; q = q * (x - y) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                q = q * (x - y) % n
                i -= 1
            g = gcd(q, n)
            if g > 1:
                break
            k += 128
        r <<= 1
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    return (g if 1 < g < n else 0), y, r, q


def rho_full(n, first_c=1):
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if c < first_c:
            continue
        g, _, _, _ = rho_phases(n, c, 2 + c, 1, 1, 1 << 62)
        if g:
            return g
    raise ArithmeticError("rho exhausted")


def pm1_stage2(n, a):
    """a = 2^(lcm 1..1000) mod n. Test a^r for primes r in (1000, 30000]."""
    cur = pow(a, 1009, n)  # first prime above 1000
    # Precompute a^(2k) for every half-gap k that occurs.
    a2 = a * a % n
    gap_pow = [1] * (max(_GAPS) + 1)
    v = 1
    for k in range(1, len(gap_pow)):
        v = v * a2 % n
        gap_pow[k] = v
    q = cur - 1
    cnt = 0
    for half_gap in _GAPS:
        cur = cur * gap_pow[half_gap] % n
        q = q * (cur - 1) % n
        cnt += 1
        if cnt == 512:
            g = gcd(q, n)
            if 1 < g < n:
                return g
            if g == n:
                return None
            q = 1
            cnt = 0
    g = gcd(q, n)
    return g if 1 < g < n else None


def split_hard(m):
    """Return a proper factor of composite m (no prime factor <= 181)."""
    if m < 1 << 40:
        return rho_full(m)
    if _E1000 is None:
        _init_pm1()
    a = pow(2, _E1000, m)
    g = gcd(a - 1, m)
    if 1 < g < m:
        return g
    pm1_full = g == m  # both factors p-1-smooth: stage 2 cannot separate
    # Bounded Brent rho: cheaply catches factors up to about 2^26.
    g, y, r, q = rho_phases(m, 1, 3, 1, 1, 8192)
    if g:
        return g
    if g is None:
        # Cap reached with resumable state; try p-1 stage 2 first when
        # m is large enough that both factors may be big.
        if m > 1 << 52 and not pm1_full:
            d = pm1_stage2(m, a)
            if d:
                return d
        g, _, _, _ = rho_phases(m, 1, y, r, q, 1 << 62)
        if g:
            return g
    return rho_full(m, 2)


def sigma(x):
    n = x
    fac = {}
    for primorial, primes in CHUNKS:
        if n == 1:
            break
        g = gcd(n, primorial)
        if g > 1:
            for p in primes:
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    fac[p] = e
                    if n == 1:
                        break
    if n > 1 and n < NEXT_PRIME * NEXT_PRIME:
        fac[n] = fac.get(n, 0) + 1
        n = 1
    stack = [(n, 1)] if n > 1 else []
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        if is_prime(m):
            fac[m] = fac.get(m, 0) + mult
            continue
        d = split_hard(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    total = 1
    for p, e in fac.items():
        total *= p + 1 if e == 1 else (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        name = os.listdir("/input")[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out_path = "/output/" + name[:-3] + ".out" if name.endswith(".in") \
            else "/output/" + name + ".out"
    except OSError:
        data = os.read(0, 1 << 20)
        out_path = None
    nums = list(map(int, data.split()))
    cache = {}
    answers = []
    for x in nums[1:1 + nums[0]] if nums else []:
        ans = cache.get(x)
        if ans is None:
            ans = cache[x] = str(sigma(x))
        answers.append(ans)
    text = "\n".join(answers) + ("\n" if answers else "")
    if out_path is None:
        os.write(1, text.encode())
    else:
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
