#!/usr/bin/env python3
"""Fast deterministic prime factorer for integers < 2**62.

Reads the single .in file in $MAKEFUN_INPUT_DIR (fallback /input),
writes the .out file to $MAKEFUN_OUTPUT_DIR (fallback /output).
Stdlib only, no network, fully deterministic.
"""
import math
import os
import sys

# ---------------------------------------------------------------- sieve
def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, v in enumerate(bs) if v]


_SMALL = _sieve(10000)
# Bulk small-factor stripping: gcd against primorials, then divide out.
_P1 = 1  # product of primes <= 1000
_P2 = 1  # product of primes in (1000, 10000]
for _p in _SMALL:
    if _p <= 1000:
        _P1 *= _p
    else:
        _P2 *= _p

# Deterministic Miller-Rabin bases proven correct for every n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in _SMALL[:25]:  # primes up to 97
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


# ------------------------------------------------------- Pollard rho (Brent)
def _rho_once(n, c, y):
    """One Brent run; returns a factor 1 < d < n, or 0 if this run failed."""
    m = 128
    chunk = 16
    g = 1
    r_ = 1
    while g == 1 and r_ <= (1 << 20):
        x = y
        for _ in range(r_):
            y = (y * y + c) % n
        k = 0
        while k < r_ and g == 1:
            ys = y
            lim = m if r_ - k > m else r_ - k
            q = 1
            i = 0
            while i < lim:
                cl = chunk if lim - i > chunk else lim - i
                diffs = [0] * cl
                for j in range(cl):
                    y = (y * y + c) % n
                    diffs[j] = x - y
                q = q * (math.prod(diffs) % n) % n
                i += cl
            g = math.gcd(q, n)
            k += m
        r_ <<= 1
    if g == n:
        # Backtrack one step at a time from the last checkpoint.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = math.gcd(x - ys, n)
            if ys == y:  # full cycle without a split: this run failed
                return 0
    if 1 < g < n:
        return g
    return 0


def _rho(n):
    """Return a non-trivial factor of composite odd n (n not prime)."""
    # Perfect square: cheap and catches p**2 semiprimes instantly.
    r = math.isqrt(n)
    if r * r == n:
        return r
    # Bounded Fermat: catches semiprimes whose factors are close.
    a = r + 1
    for _ in range(64):
        b2 = a * a - n
        b = math.isqrt(b2)
        if b * b == b2 and a - b > 1:
            return a - b
        a += 1
    # Deterministic seeds derived from n only (splitmix64-style mixing).
    z = n + 0x9E3779B97F4A7C15
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    z ^= z >> 31
    for attempt in range(64):
        zz = z + attempt * 0x9E3779B97F4A7C15
        c = 1 + (zz % (n - 1))
        y = 2 + ((zz >> 16) % (n - 2))
        d = _rho_once(n, c, y)
        if d:
            return d
    # Extremely unlikely fallback: trial division (slow but correct).
    d = 10007
    while d * d <= n:
        if n % d == 0:
            return d
        d += 2
    return n  # n is prime (should not happen: caller checks primality)


def _factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _rho(n)
    if d <= 1 or d >= n:  # degenerate split (cannot happen for composites)
        out.append(n)
        return
    _factor(d, out)
    _factor(n // d, out)


def factor_one(n):
    out = []
    if n < 2:
        return out
    # Strip factor 2 with bit ops.
    while n & 1 == 0:
        out.append(2)
        n >>= 1
    if n == 1:
        return out
    # Bulk strip of small primes via gcd with primorials.
    for prim in (_P1, _P2):
        g = math.gcd(n, prim)
        if g > 1:
            for p in _SMALL:
                if g == 1:
                    break
                if g % p == 0:
                    while g % p == 0:
                        out.append(p)
                        g //= p
                        n //= p
            if n == 1:
                return out
    if n == 1:
        return out
    _factor(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    ins = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not ins:
        sys.exit("no .in file in %s" % in_dir)
    in_name = ins[0]
    in_path = os.path.join(in_dir, in_name)
    with open(in_path, "r") as fh:
        lines = fh.read().split()
    n = int(lines[0])
    nums = [int(t) for t in lines[1:1 + n]]
    out_lines = []
    for x in nums:
        out_lines.append(" ".join(str(f) for f in factor_one(x)))
    base = in_name[:-3]
    out_path = os.path.join(out_dir, base + ".out")
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write("\n".join(out_lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
