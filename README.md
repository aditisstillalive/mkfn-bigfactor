# mkfn-bigfactor

[![bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aditisstillalive/mkfn-bigfactor/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aditisstillalive/mkfn-bigfactor/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python Factorer".
It factors up to 128 integers below 2^62 per run, using only the Python 3.13
standard library.

## How it works

`main.py` reads `$MAKEFUN_INPUT_DIR/<id>.in` (default `/input`) and writes
`$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output`). Each distinct number goes through:

1. trial division by the primes below 1,000, run only when one gcd with their
   product shows such a factor;
2. a deterministic Miller–Rabin test: bases 2, 3, 5, 7 below 3,215,031,751, else
   the seven-base set proven for every n < 2^64;
3. a perfect-square check, then Hart's one-line factoring with the 23 multipliers
   up to 32 that can work for odd n (none that is 2 mod 4, and not 4),
   which splits close primes and the (k+1)(ck+1) shapes of strong pseudoprimes
   in a few `isqrt` calls;
4. Pollard's rho with Brent's cycle search for what is left, **batched across
   numbers**: the composites of the test walk together, 8 to one product modulus,
   so by the Chinese remainder theorem each big-integer step advances all their
   walks. A gcd with the product names the numbers that split; they leave it.

Every piece a split produces is tested again, and split again until all are prime.
Nothing is random, so two runs write the same bytes.

## Run locally

```
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3.13 -P -s main.py
```

License: MIT.
