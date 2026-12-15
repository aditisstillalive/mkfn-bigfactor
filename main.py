"""Factor up to 128 integers below 2^62 (make.fun bounty entry).

Reads the single <id>.in file from $MAKEFUN_INPUT_DIR (default /input) and
writes <id>.out to $MAKEFUN_OUTPUT_DIR (default /output).
"""
import os
from math import gcd, isqrt

# Small primes for trial division.
SMALL_LIMIT = 1000
_sieve = bytearray([1]) * SMALL_LIMIT
_sieve[0] = _sieve[1] = 0
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i::_i] = bytearray(len(range(_i * _i, SMALL_LIMIT, _i)))
SMALL_PRIMES = [i for i in range(SMALL_LIMIT) if _sieve[i]]
# One gcd with their product says whether n has any small factor at all.
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p
# Rho walks run together, this many numbers to one product modulus.
GROUP = 8
# Multipliers Hart's one-line factoring tries before rho, up to 32. For odd n
# no i = 2 mod 4 can work (a difference of squares is never 2 mod 4), and
# i = 4 finds only what i = 1 does.
HART_MULTS = tuple(i for i in range(1, 33) if i % 4 != 2 and i != 4)

# Miller-Rabin bases proven to decide every n < 2^64 (Jim Sinclair).
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
MR_SMALL = (2, 3, 5, 7)


def is_prime(n):
    """Deterministic for n < 2^64; n is odd and has no factor below SMALL_LIMIT."""
    if n < SMALL_LIMIT * SMALL_LIMIT:
        return True
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    # Bases 2, 3, 5, 7 decide every n below 3,215,031,751 (and n > 10^6 here).
    for a in (MR_SMALL if n < 3215031751 else MR_BASES):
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


def rho(n, c=1):
    """Return a nontrivial factor of the odd composite n (Pollard-Brent)."""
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


def hart(n):
    """A divisor of n if its primes are near a small ratio a:b (else 0).

    s = ceil(sqrt(i*n)); if s^2 - i*n is a square t^2 then gcd(s - t, n)
    splits n. This finds close primes at i = 1 and the (k+1)(2k+1),
    (k+1)(3k+1) shapes of strong pseudoprimes at i = 8, 12 in one step each,
    where rho would walk tens of thousands of steps.
    """
    for i in HART_MULTS:
        ni = n * i
        s = isqrt(ni - 1) + 1  # ceil(sqrt(ni)), one square fewer
        m = s * s - ni
        t = isqrt(m)
        if t * t == m:
            g = gcd(s - t, n)
            if 1 < g < n:
                return g
    return 0


def rho_group(ns, found):
    """Pollard-Brent on every odd composite in ns at once, modulo their product.

    By the Chinese remainder theorem one walk mod M = prod(ns) is every
    number's own walk, so each big-int step advances all of them. A batch's
    gcd with M names the numbers that split; they leave M. Sets found[n] to a
    nontrivial divisor of n for each n in ns.
    """
    c = 1
    active = ns
    M = 1
    for n in active:
        M *= n
    y = 2
    r = 64
    q = 1
    for _ in range(64):
        y = (y * y + c) % M
    while active:
        x = y
        for _ in range(r):
            y = (y * y + c) % M
        k = 0
        while k < r:
            ys = y
            # 64 steps, two per product so q takes one reduction per pair.
            for _ in range(32):
                y1 = (y * y + c) % M
                y = (y1 * y1 + c) % M
                q = q * (x - y1) * (x - y) % M
            k += 64
            g = gcd(q, M)
            if g == 1:
                continue
            keep = []
            for n in active:
                d = gcd(g, n)
                if d == 1:
                    keep.append(n)
                    continue
                if d == n:
                    # Both primes met inside this batch: step it alone.
                    xn = x % n
                    yn = ys % n
                    for _ in range(64):
                        yn = (yn * yn + c) % n
                        d = gcd(xn - yn, n)
                        if d != 1:
                            break
                    if d == n or d == 1:
                        d = rho(n, c + 1)
                found[n] = d
            active = keep
            if not active:
                return
            M = 1
            for n in active:
                M *= n
            y %= M
            x %= M
            q %= M
        r <<= 1


def split_all(comps, found):
    """Split each odd composite (no factor below SMALL_LIMIT) into primes.

    found maps each composite to its sorted prime factors when done.
    """
    divisor = {}
    todo = []
    for n in comps:
        r = isqrt(n)
        if r * r == n:
            divisor[n] = r
            continue
        d = hart(n)
        if d:
            divisor[n] = d
        else:
            todo.append(n)
    for i in range(0, len(todo), GROUP):
        rho_group(todo[i:i + GROUP], divisor)
    nxt = set()
    for n in comps:
        d = divisor[n]
        for m in (d, n // d):
            if m not in found and m not in nxt and not is_prime(m):
                nxt.add(m)
    if nxt:
        split_all(sorted(nxt), found)
    for n in comps:
        d = divisor[n]
        fs = []
        for m in (d, n // d):
            fs.extend(found[m] if m in found else (m,))
        fs.sort()
        found[n] = fs


def strip_small(n, out):
    """Move n's prime factors below SMALL_LIMIT to out; return what is left."""
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL_PRIMES:
            if g % p == 0:
                n //= p
                out.append(p)
                while n % p == 0:
                    n //= p
                    out.append(p)
                g //= p
                if g == 1:
                    break
    return n


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    xs = tokens[1:count + 1]
    small = {}  # token -> (small prime factors, cofactor left)
    comps = set()
    for tok in xs:
        if tok in small:
            continue
        out = []
        n = strip_small(int(tok), out)
        if n >= SMALL_LIMIT * SMALL_LIMIT and not is_prime(n):
            comps.add(n)
        small[tok] = (out, n)
    found = {}
    if comps:
        split_all(sorted(comps), found)
    cache = {}
    lines = []
    for tok in xs:
        line = cache.get(tok)
        if line is None:
            out, n = small[tok]
            if n in found:
                out = out + found[n]
            elif n > 1:
                out = out + [n]
            line = " ".join(map(str, out))
            cache[tok] = line
        lines.append(line)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
