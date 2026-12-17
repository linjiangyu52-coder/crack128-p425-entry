"""Factor up to 128 integers below 2^62, fast.

Pipeline, cheapest first:
  1. One gcd against the primorial of all primes <= 2000 strips every
     small factor at C speed; only the smooth part is trial-divided.
  2. Perfect squares and cubes are peeled with isqrt / cube root, so
     prime powers never reach the cycle search.
  3. Deterministic Miller-Rabin (tiered by size, Sinclair's seven
     bases at the top end) certifies primes below 2^64.
  4. A short Fermat window catches semiprimes whose factors sit close
     together, and one Pollard p-1 probe (a single C powmod with the
     lcm-style exponent up to 128) catches smooth p-1 factors.
  5. Whatever survives goes to Brent's Pollard rho with batched gcd
     and an unrolled inner loop.

Reads /input/<id>.in and writes /output/<id>.out when those exist
(the grader layout); otherwise reads stdin and writes stdout, which
is how the brief's sample is tried locally.
"""

import os
import sys
from math import gcd, isqrt

# --- sieve of Eratosthenes up to 2000, primorial, p-1 exponent -------
_LIMIT = 2000
_sieve = bytearray(b"\x01") * (_LIMIT + 1)
_sieve[0:2] = b"\x00\x00"
for _i in range(2, isqrt(_LIMIT) + 1):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((_LIMIT - _i * _i) // _i + 1)
PRIMES = [i for i in range(2, _LIMIT + 1) if _sieve[i]]

PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Exponent for the p-1 probe: product of p**e <= 128 over primes p,
# i.e. lcm(1..128) in prime-power form.  Kept small on purpose: the
# powmod cost grows with the exponent's bit length, and a longer
# probe costs more on every hard number than it ever saves.
P_MINUS_1_EXP = 1
for _p in PRIMES:
    if _p > 128:
        break
    _q = _p
    while _q * _p <= 128:
        _q *= _p
    P_MINUS_1_EXP *= _q

# Quadratic residues mod 64, used to skip most Fermat candidates
# before paying for an isqrt.
_SQUARES_MOD_64 = frozenset((i * i) & 63 for i in range(64))

# Sinclair's bases: deterministic Miller-Rabin below 2^64.
_SINCLAIR = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64; n is odd and > 2000 here
    on the main path, but the small cases are handled anyway."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = _SINCLAIR
    for a in bases:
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


def fermat_window(n, steps=96):
    """Look for factors close to sqrt(n): a^2 - n = b^2 gives
    n = (a-b)(a+b).  A few hundred steps cover factor gaps of a
    couple of million near 2^31, which rho would need far longer for.
    Returns a nontrivial factor or None."""
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    b2 = a * a - n
    squares = _SQUARES_MOD_64
    for _ in range(steps):
        if (b2 & 63) in squares:
            b = isqrt(b2)
            if b * b == b2:
                return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def p_minus_1_probe(n):
    """One powmod: if a prime factor p of n has p-1 dividing the
    exponent (all prime powers <= 128), gcd(2**E - 1, n) reveals it."""
    g = gcd(pow(2, P_MINUS_1_EXP, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        g = gcd(pow(3, P_MINUS_1_EXP, n) - 1, n)
        if 1 < g < n:
            return g
    return None


def brent_rho(n):
    """Brent's cycle search on x -> x*x + c (mod n), batching 128
    differences into one product per gcd, inner loop unrolled by 4.
    Deterministic restarts with the next c if a batch collapses."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                block = r - k
                if block > 128:
                    block = 128
                # Unrolled batched product of (x - y) differences.
                for _ in range(block >> 2):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(block & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += block
            r <<= 1
        if g == n:
            # Batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def split_factor(n):
    """One nontrivial factor of composite n (no factor <= 2000)."""
    d = fermat_window(n)
    if d is not None and 1 < d < n:
        return d
    d = p_minus_1_probe(n)
    if d is not None:
        return d
    return brent_rho(n)


def factor_into(n, out):
    """Append the prime factors of n (no factor <= 2000) to out."""
    if n == 1:
        return
    # Perfect-power peel before primality: squares first (cheap),
    # then cubes via a float seed corrected by a step or two.
    r = isqrt(n)
    if r * r == n:
        factor_into(r, out)
        factor_into(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    c = round(n ** (1.0 / 3.0))
    for cand in (c - 1, c, c + 1):
        if cand > 1 and cand * cand * cand == n:
            factor_into(cand, out)
            factor_into(cand, out)
            factor_into(cand, out)
            return
    d = split_factor(n)
    factor_into(d, out)
    factor_into(n // d, out)


def solve_one(n):
    """Sorted prime factors of n as one space-separated line."""
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # Trial-divide only the smooth part g; each prime found is
        # then divided out of n completely.
        rest = g
        for p in PRIMES:
            if rest == 1:
                break
            if rest % p == 0:
                while rest % p == 0:
                    rest //= p
                while n % p == 0:
                    out.append(p)
                    n //= p
        if rest > 1:  # a prime <= 2000 the loop somehow left behind
            while n % rest == 0:
                out.append(rest)
                n //= rest
    if n > 1:
        if n < 2003 * 2003:
            # No factor <= 2000 left, so a composite would exceed this.
            out.append(n)
        else:
            factor_into(n, out)
            out.sort()
    return " ".join(map(str, out))


def main():
    data = None
    out_path = None
    if os.path.isdir("/input"):
        for name in sorted(os.listdir("/input")):
            if name.endswith(".in"):
                with open(os.path.join("/input", name), "rb") as f:
                    data = f.read()
                out_path = os.path.join("/output", name[:-3] + ".out")
                break
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    cache = {}
    lines = []
    for v in nums[1 : 1 + nums[0]]:
        line = cache.get(v)
        if line is None:
            line = solve_one(v)
            cache[v] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
