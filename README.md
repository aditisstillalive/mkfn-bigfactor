# mkfn-bigfactor

[![bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aditisstillalive/mkfn-bigfactor/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aditisstillalive/mkfn-bigfactor/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

An entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python Factorer".
It factors up to 128 integers below 2^62 per run, using only the Python 3.13
standard library.

## How it works

`main.py` reads `$MAKEFUN_INPUT_DIR/<id>.in` (default `/input`) and writes
`$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output`). Each number goes through:

1. trial division by the small primes;
2. a deterministic Miller–Rabin test (the seven-base set proven for every n < 2^64);
3. Pollard's rho with Brent's cycle search and batched gcds for whatever composite is left,
   with every split checked again for primality.

## Run locally

```
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3.13 -P -s main.py
```

License: MIT.
