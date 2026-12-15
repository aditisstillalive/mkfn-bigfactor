"""Factor up to 128 integers below 2^62 (make.fun bounty entry).

Reads the single <id>.in file from $MAKEFUN_INPUT_DIR (default /input) and
writes <id>.out to $MAKEFUN_OUTPUT_DIR (default /output).
"""
import os
from math import gcd

# Small primes for trial division.
SMALL_LIMIT = 1000
_sieve = bytearray([1]) * SMALL_LIMIT
_sieve[0] = _sieve[1] = 0
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i::_i] = bytearray(len(range(_i * _i, SMALL_LIMIT, _i)))
SMALL_PRIMES = [i for i in range(SMALL_LIMIT) if _sieve[i]]

# Miller-Rabin bases proven to decide every n < 2^64 (Jim Sinclair).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic for n < 2^64; n is odd and has no factor below SMALL_LIMIT."""
    if n < SMALL_LIMIT * SMALL_LIMIT:
        return True
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in MR_BASES:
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
    """Return a nontrivial factor of the odd composite n (Pollard-Brent)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        x = ys = y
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
            # Batch overshot: step one at a time from the saved point.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_large(n, out):
    """Append the prime factors of n (no factor below SMALL_LIMIT) to out."""
    stack = [n]
    while stack:
        m = stack.pop()
        if is_prime(m):
            out.append(m)
            continue
        r = int(m ** 0.5)
        while r * r > m:
            r -= 1
        while (r + 1) * (r + 1) <= m:
            r += 1
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = rho(m)
        stack.append(d)
        stack.append(m // d)


def factor(n):
    out = []
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        if n < SMALL_LIMIT * SMALL_LIMIT:
            out.append(n)
        else:
            factor_large(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    cache = {}
    lines = []
    for tok in tokens[1:count + 1]:
        line = cache.get(tok)
        if line is None:
            line = " ".join(map(str, factor(int(tok))))
            cache[tok] = line
        lines.append(line)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
