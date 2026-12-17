"""Fastest exact divisor sum sigma(X) for up to 128 integers below 2^62.

Strategy, cheapest test first:
  * strip small prime factors by gcd against primorial chunks (primes to
    1000 grouped so each chunk product stays below 2^62) -- one C-level
    gcd per chunk replaces dozens of trial divisions;
  * deterministic Miller-Rabin for n < 2^64 (the known 7-base set), with
    fewer bases for smaller n via published thresholds;
  * perfect square / cube shortcuts before Pollard-Brent, whose batched
    gcd (every 128 steps) and fallback constants split the rest.
Sigma is assembled from the prime factorisation, in exact integers.
"""

import os
from math import cbrt, gcd, isqrt

# --- small primes to 1000, grouped into primorial chunks -------------------
def _chunks():
    sieve = bytearray(b"\x01") * 1001
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    groups, group, prod = [], [], 1
    for p in range(2, 1001):
        if not sieve[p]:
            continue
        if prod * p >= 1 << 62:
            groups.append((prod, group))
            group, prod = [], 1
        group.append(p)
        prod *= p
    if group:
        groups.append((prod, group))
    return groups


_CHUNKS = _chunks()

# Miller-Rabin base sets, deterministic below the stated bound.
_MR_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (9080191, (31, 73)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
    (3825123056546413051, (2, 3, 5, 7, 11, 13, 17, 19, 23)),
    (1 << 64, (2, 325, 9375, 28178, 450775, 9780504, 1795265022)),
)


def _is_prime(n):
    for bound, bases in _MR_TIERS:
        if n < bound:
            break
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def _rho(n):
    """Pollard-Brent: return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        attempt += 1
        y = attempt + 1
        c = attempt
        m = 128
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
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # this constant closed without a factor; try the next one


def _factor_into(n, out):
    """Add the prime factorisation of n (>1, no factor <= 1000) to out."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        if _is_prime(n):
            out[n] = out.get(n, 0) + 1
            continue
        r = isqrt(n)
        if r * r == n:
            # factor r once, then double every exponent it contributed
            sub = {}
            _factor_into(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 2 * e
            continue
        # cube shortcut: float seed, then exact adjustment
        t = round(cbrt(n))
        for cand in (t - 1, t, t + 1):
            if cand > 1 and cand * cand * cand == n:
                sub = {}
                _factor_into(cand, sub)
                for p, e in sub.items():
                    out[p] = out.get(p, 0) + 3 * e
                break
        else:
            d = _rho(n)
            stack.append(d)
            stack.append(n // d)


def sigma(x):
    factors = {}
    n = x
    for prod, primes in _CHUNKS:
        if n == 1 or primes[0] * primes[0] > n:
            break
        if gcd(n, prod) == 1:
            continue
        for p in primes:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                factors[p] = e
                if n == 1:
                    break
    if n > 1:
        if _is_prime(n):
            factors[n] = factors.get(n, 0) + 1
        else:
            _factor_into(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for tok in data[1 : 1 + count]:
        x = int(tok)
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
