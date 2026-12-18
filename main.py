# Sigma(X) for up to 128 integers below 2^62, factored exactly:
# primorial-gcd screen, deterministic Miller-Rabin below 2^64,
# isqrt square splitting and Pollard-Brent with batched gcds.
from math import gcd, isqrt
from os import listdir
from sys import stdin, stdout

flags = bytearray(b"\x01") * 1000
SMALL = []
PRIMORIAL = 1
for i in range(2, 1000):
    if flags[i]:
        SMALL.append(i)
        PRIMORIAL *= i
        flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if not a:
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
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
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
    r = isqrt(n)
    if r * r == n:
        sub = []
        factor(r, sub)
        out += sub
        out += sub
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(n):
    factors = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                while n % p == 0:
                    factors.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
    if n > 1:
        factor(n, factors)
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        e = 0
        while i < len(factors) and factors[i] == p:
            e += 1
            i += 1
        total *= (p ** (e + 1) - 1) // (p - 1)
    return str(total)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    cache = {}
    lines = []
    sigma_of = sigma
    for n in nums[1 : 1 + nums[0]]:
        if n not in cache:
            cache[n] = sigma_of(n)
        lines.append(cache[n])
    return ("\n".join(lines) + "\n").encode()


try:
    name = [f for f in listdir("/input") if f.endswith(".in")][0]
except (OSError, IndexError):
    name = None
if name is None:
    stdout.buffer.write(solve(stdin.buffer.read()))
else:
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    with open("/output/" + name[:-3] + ".out", "wb") as fh:
        fh.write(solve(data))
