import os
from math import gcd, isqrt

# Small primes up to 1000 by sieve, for cheap trial division.
_lim = 1000
_sieve = bytearray(b"\x01") * (_lim + 1)
_sieve[0:2] = b"\x00\x00"
for _i in range(2, isqrt(_lim) + 1):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * ((_lim - _i * _i) // _i + 1)
SMALL = [i for i in range(_lim + 1) if _sieve[i]]

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    """Brent's variant of Pollard rho; returns a nontrivial factor of n."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = c + 1
        r = 1
        q = 1
        g = 1
        m = 256
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    s = isqrt(n)
    if s * s == n:
        sub = {}
        factor(s, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
        if n == 1:
            break
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        s = 1
        t = 1
        for _ in range(e):
            t *= p
            s += t
        total *= s
    return total


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as f:
        data = f.read().split()
    nums = [int(t) for t in data[1:]]
    cache = {}
    lines = []
    for x in nums:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    os.makedirs("/output", exist_ok=True)
    out = "/output/" + name.rsplit(".", 1)[0] + ".out"
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    os.chmod(out, 0o644)


if __name__ == "__main__":
    main()
