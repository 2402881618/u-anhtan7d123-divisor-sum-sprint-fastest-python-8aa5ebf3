# Divisor Sum Sprint: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=makefun)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/2402881618/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=makefun)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/2402881618/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=makefun)

Exact sum of divisors sigma(X) for up to 128 integers below 2^62, as fast
as possible in Python 3.13: small factors stripped by gcd against
primorial chunks, tiered deterministic Miller-Rabin, square/cube
shortcuts, and Pollard-Brent with batched gcd and fallback constants.

Run it with:

```sh
python3 -P -s main.py
```

It reads the only file in `MAKEFUN_INPUT_DIR` (fallback `/input`) and
writes the same basename with a `.out` extension into
`MAKEFUN_OUTPUT_DIR` (fallback `/output`).
