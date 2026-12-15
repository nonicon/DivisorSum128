"""DivisorSum128: exact sum of positive divisors for up to 128 integers.

Trial division by the primes below 1000, a deterministic Miller-Rabin test
for 64-bit integers, and Pollard's rho with Brent's cycle search (restarting
with a new constant whenever a cycle closes without a factor).
"""
import os
from math import gcd, isqrt

# Primes below 1000 by a tiny sieve.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((999 - _i * _i) // _i + 1)
PRIMES = [i for i in range(1000) if _sieve[i]]
del _sieve, _i


def is_prime(n):
    """Deterministic for n < 2**64 (the seven bases below decide it)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def pollard(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n  # sign is irrelevant to the gcd
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:  # batch overshot: replay it one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1  # this constant's cycle closed empty; try the next


def factor(n, out, mult=1):
    """Add the prime factorization of n into dict out, scaled by mult."""
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    root = isqrt(n)
    if root * root == n:  # squares and fourth powers factor via the root
        factor(root, out, mult * 2)
        return
    d = pollard(n)
    factor(d, out, mult)
    factor(n // d, out, mult)


def sigma(x):
    """Sum of all positive divisors of x, from its factorization."""
    factors = {}
    n = x
    for p in PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
        if n == 1:
            break
    factor(n, factors)
    total = 1
    for p, e in factors.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name)) as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
