# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/quintana111/crack-128-big-numbers-factorer/rank.svg?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/quintana111/crack-128-big-numbers-factorer/reward.svg?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Pure-Python (3.13, stdlib only) deterministic factorer for batches of up to 128
integers below 2^62, built for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

Strategy: strip factor 2, bulk small-factor strip via primorial gcds (≤ 10,000),
deterministic Miller–Rabin for < 2^64, Brent Pollard rho with deterministic
splitmix seeds and batched gcds, recursion, sorted output.

Usage (grader contract): `python3 -P -s main.py` reads the single `.in` file
from `$MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the `.out` file to
`$MAKEFUN_OUTPUT_DIR` (fallback `/output`). One line per input integer, prime
factors in non-decreasing order, space separated.

All 4 public kit examples pass byte-identical, well under the 0.75 s wall cap.
