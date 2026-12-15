# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/YunobiAirdrop/makefun-crack-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/YunobiAirdrop/makefun-crack-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers below 2^62, least CPU wins.

## Approach

- **Primorial-gcd strip**: one `gcd(x, product of primes < 1000)` per number
  finds every small prime factor; multiplicities are divided out directly.
- **Deterministic Miller-Rabin** with tiered proven base sets (3 bases below
  4.76e9, 5 below 1.15e12, the 7-base set proven for all n < 2^64 above
  that), so strong pseudoprimes and Carmichael numbers are judged exactly.
- **Square/cube checks** (`isqrt`, integer cube root) before rho, so prime
  powers never enter the rho pool.
- **CRT-packed Pollard-Brent**: six moduli share one big-int iteration
  `y -> y^2 + 1 (mod M)`, `M` the product of the lane moduli, so one C-level
  multiply advances six rho walks at once. Batch gcd of the accumulated
  difference product detects collisions; lanes that split shrink the pack,
  and a pack runs to completion without refilling (refilling resets the
  Brent block size the hard lanes have built up, which measured far slower).
  Lanes whose two factors collide in one batch are backtracked step by step,
  with a solo-rho fallback on a different polynomial.
- Bulk input parsing, deduplication of repeated X, minimal imports, and
  `os._exit` after writing the answer.

`main.py` is the whole entry (Python 3.13, standard library only). It reads
the single file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes the factors,
one line per number in non-decreasing order with multiplicity, to
`/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`).
