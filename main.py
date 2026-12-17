"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Reads /input/<id>.in (N, then N lines each holding one X) and writes
/output/<id>.out with one exact sigma(X) per line.

Method: primorial-gcd strip of the primes up to 200, perfect-square
shortcut, deterministic Miller-Rabin (the seven bases proven for every
n < 2^64), and Pollard's rho with Brent's cycle search, batched gcd
every 256 steps and the batch product reduced every 4 steps. A rho run
that closes without a factor retries with the next polynomial constant.
Standard library only, deterministic, no network.
"""

import os
from math import gcd, isqrt

# Primes up to 200 and their product (primorial). One gcd against the
# primorial tells whether any of them divides n, replacing trial
# division by every prime.
SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64 (caller stripped small factors)."""
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    for a in BASES:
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


def rho(n):
    """A proper factor of composite n via Pollard-Brent."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                m = r - k
                if m > 256:
                    m = 256
                # Accumulate prod(x - y); reduce mod n every 4 steps so
                # q stays a few limbs while saving most reductions.
                full, rem = divmod(m, 4)
                for _ in range(full):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(rem):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q % n, n)
                k += m
            r <<= 1
        if g == n:
            # Both factors landed in one batch: replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                # This polynomial cycles without splitting n; retry.
                c += 1
                continue
        return g


def factor(n, out):
    """Add the prime factorisation of n into dict out (prime -> exp)."""
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                while n % p == 0:
                    out[p] = out.get(p, 0) + 1
                    n //= p
                if n == 1:
                    return
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        tmp = {}
        factor(r, tmp)
        for p, e in tmp.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    out = {}
    factor(x, out)
    s = 1
    for p, e in out.items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read().split()
    nums = [int(tok) for tok in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
