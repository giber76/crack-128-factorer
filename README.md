# crack-128-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/giber76/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/giber76/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast Python prime factorer for up to 128 integers below 2^62. It reads
`/input/<id>.in` and writes each number's prime factors, in non-decreasing
order, to `/output/<id>.out`.

How it stays fast:

- One gcd against the primorial of the primes below 1000 finds every small
  prime factor at once, instead of 168 trial divisions per number.
- Deterministic Miller-Rabin with size-tiered base sets, ending with the
  seven bases proven for every n < 2^64, so strong pseudoprimes and
  Carmichael numbers are still judged composite.
- Pollard's rho with Brent's cycle search and batch gcd, the difference
  product accumulated eight steps at a time between reductions.
- Pollard p-1 stages interrupt a long rho walk: built-in `pow` does the
  exponentiation in C, cracking any factor p whose p-1 is 2000-smooth
  (later 8000-smooth) for a fraction of a millisecond, and the walk
  resumes if a stage fails.

Run: `python3 -P -s main.py` (honours `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR`, defaulting to `/input` and `/output`).
