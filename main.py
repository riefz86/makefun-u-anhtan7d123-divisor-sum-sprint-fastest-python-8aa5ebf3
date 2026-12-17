import os
from math import gcd, isqrt

# Primes below 1000, sieved once at start (cheap, and strips every small
# factor before the expensive machinery runs).
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
SMALL = [i for i in range(1000) if _sieve[i]]
del _sieve, _i

# Deterministic Miller-Rabin bases for every n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES32 = (2, 7, 61)  # deterministic below 2^32


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES32 if n < 4294967296 else BASES:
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


def pollard(n):
    """One nontrivial factor of composite n (Brent's rho, batched gcd)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial cycled without a factor; try the next


def factor(n, out):
    """Append the prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = []
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            n //= p
            e = 1
            while n % p == 0:
                n //= p
                e += 1
            fac.append((p, e))
            if n == 1:
                break
    if n > 1:
        rest = []
        factor(n, rest)
        rest.sort()
        i = 0
        while i < len(rest):
            j = i + 1
            while j < len(rest) and rest[j] == rest[i]:
                j += 1
            fac.append((rest[i], j - i))
            i = j
    total = 1
    for p, e in fac:
        # e == 1 is by far the common case; skip pow and the division.
        if e == 1:
            total *= p + 1
        elif e == 2:
            total *= 1 + p + p * p
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read().split()
    nums = [int(t) for t in data[1:]]
    cache = {}
    get = cache.get
    lines = []
    append = lines.append
    for x in nums:
        v = get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        append(str(v))
    out = "/output/" + name.rsplit(".", 1)[0] + ".out"
    with open(out, "w") as f:
        f.write("\n".join(lines))
        if lines:
            f.write("\n")


if __name__ == "__main__":
    main()
