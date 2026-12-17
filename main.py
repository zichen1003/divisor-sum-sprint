"""Sum of divisors for up to 128 integers below 2**62.

Pipeline, applied to all numbers together:

1. Strip prime factors up to 1000 with one gcd against their primorial
   (the gcd itself is then factored by trial division, which stops at
   its square root, so this is far cheaper than dividing by 168 primes).
2. Perfect squares (isqrt) and cubes are reduced to their root with
   doubled/tripled exponent, so a squared large prime never reaches rho.
3. Primality is decided exactly by the deterministic 7-base
   Miller-Rabin set for 64-bit integers.
4. Remaining composites are split by Pollard's rho in Brent's form.
   Up to six composites at a time share one run: iterating
   y = y*y + c modulo the product of the six moduli advances the
   iteration modulo each of them at once (Chinese remainder theorem),
   so one Python loop does the work of six while the big-integer
   arithmetic stays in C.  A batched gcd against the product tells
   which moduli have yielded a factor; those leave the group and the
   product is rebuilt from the rest.
5. A short Fermat search first catches products of two close primes.

Sigma is then the product of (p**(e+1) - 1) / (p - 1) over prime powers.
"""
import os
from math import gcd, isqrt, prod


def _primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _primes(1000)
_PRIMORIAL = prod(_SMALL)
# Deterministic Miller-Rabin bases for every integer below 2**64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_prime_cache = {}


def _is_prime(n):
    """Exact primality for n < 2**64 (n odd, no factor <= 1000)."""
    cached = _prime_cache.get(n)
    if cached is not None:
        return cached
    if n < 1000000:
        # A composite here would have a prime factor <= 1000.
        result = n > 1
    else:
        bases = (2, 7, 61) if n < 4294967296 else _BASES
        d = n - 1
        s = (d & -d).bit_length() - 1
        d >>= s
        result = True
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
                result = False
                break
    _prime_cache[n] = result
    return result


def _fermat(m):
    """Factor of m if it is a product of two close primes, else None.

    24 steps catch prime pairs differing by up to about 2**19 at the
    top of the range, at a cost of 24 isqrt calls per composite.
    """
    a = isqrt(m) + 1
    b2 = a * a - m
    for _ in range(24):
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def _batch_rho(moduli):
    """One nontrivial factor for each composite in moduli (len <= 6).

    All moduli share a Brent rho run modulo their product.  Returns a
    dict mapping each modulus to a factor.
    """
    found = {}
    pending = list(moduli)
    c = 1
    while pending:
        group = pending
        pending = []
        mod = prod(group)
        y = 2
        r = 1
        q = 1
        while group:
            x = y
            for _ in range(r):
                y = (y * y + c) % mod
            k = 0
            while k < r and group:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                for _ in range(step):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                k += step
                if gcd(q, mod) == 1:
                    continue
                # At least one modulus yielded; find which, and how.
                rest = []
                for m in group:
                    g = gcd(q, m)
                    if g == 1:
                        rest.append(m)
                    elif g < m:
                        found[m] = g
                    else:
                        # Both factors in one batch: replay it singly.
                        yy = ys % m
                        xx = x % m
                        g = 1
                        while g == 1:
                            yy = (yy * yy + c) % m
                            g = gcd(xx - yy, m)
                        if g < m:
                            found[m] = g
                        else:
                            pending.append(m)  # polynomial cycled; retry
                if len(rest) != len(group):
                    group = rest
                    if group:
                        mod = prod(group)
                        y %= mod
                        x %= mod
                        q %= mod
            r <<= 1
            if r > 1 << 19 and group:
                # Far past the expected cycle length; a fresh polynomial
                # is cheaper than riding out an unlucky tail.
                pending.extend(group)
                group = []
        c += 1
    return found


def _strip_small(n, factors):
    """Move prime factors <= 1000 of n into factors; return the rest."""
    g = gcd(n, _PRIMORIAL)
    if g == 1:
        return n
    # Factor g (1000-smooth) by trial division up to its square root;
    # a leftover above 1 is itself prime.
    small = []
    rest = g
    for p in _SMALL:
        if p * p > rest:
            break
        if rest % p == 0:
            small.append(p)
            while rest % p == 0:
                rest //= p
    if rest > 1:
        small.append(rest)
    for p in small:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        factors[p] = e
    return n


def sigma_all(nums):
    """Sigma for each value in nums (assumed distinct)."""
    all_factors = []
    # Work items: (value, exponent multiplier, factor dict of its origin)
    pending = []
    for n in nums:
        factors = {}
        all_factors.append(factors)
        pending.append((_strip_small(n, factors), 1, factors))
    while pending:
        rho_tasks = []
        following = []
        for m, mult, factors in pending:
            if m == 1:
                continue
            root = isqrt(m)
            if root * root == m:
                following.append((root, mult * 2, factors))
                continue
            if _is_prime(m):
                factors[m] = factors.get(m, 0) + mult
                continue
            if m > 1000000000:
                cube = round(m ** (1 / 3))
                for cand in (cube - 2, cube - 1, cube, cube + 1, cube + 2):
                    if cand > 1 and cand * cand * cand == m:
                        following.append((cand, mult * 3, factors))
                        break
                else:
                    rho_tasks.append((m, mult, factors))
                continue
            rho_tasks.append((m, mult, factors))
        if rho_tasks:
            # Fermat first (cheap), batch rho for the rest.
            todo = []
            for m, mult, factors in rho_tasks:
                d = _fermat(m) if m > 1 << 40 else None
                if d is not None and 1 < d < m:
                    following.append((d, mult, factors))
                    following.append((m // d, mult, factors))
                else:
                    todo.append((m, mult, factors))
            if todo:
                unique = sorted({m for m, _, _ in todo}, reverse=True)
                splits = {}
                for i in range(0, len(unique), 6):
                    splits.update(_batch_rho(unique[i:i + 6]))
                for m, mult, factors in todo:
                    d = splits[m]
                    following.append((d, mult, factors))
                    following.append((m // d, mult, factors))
        pending = following
    answers = []
    for factors in all_factors:
        result = 1
        for p, e in factors.items():
            result *= (pow(p, e + 1) - 1) // (p - 1)
        answers.append(result)
    return answers


def sigma(n):
    return sigma_all([n])[0]


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    nums = nums[1:1 + nums[0]]
    unique = list(dict.fromkeys(nums))
    answers = dict(zip(unique, sigma_all(unique)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(str(answers[x]) for x in nums) + "\n")


if __name__ == "__main__":
    main()
