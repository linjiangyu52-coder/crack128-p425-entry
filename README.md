# crack128-p425-entry

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/linjiangyu52-coder/crack128-p425-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/linjiangyu52-coder/crack128-p425-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Close-factor window and p-1 probe before Brent rho: a Python factorer
for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer". It reads up to 128 integers below 2^62 and writes each
number's prime factors in non-decreasing order, one line per number.

## How it works

Cheapest test first, so most numbers never reach the cycle search:

1. **Primorial gcd strip.** One `gcd` against the product of every
   prime up to 2000 reveals all small factors at C speed; only the
   smooth part is trial-divided to name them.
2. **Perfect-power peel.** Squares (via `isqrt`) and cubes (float seed,
   corrected) are split directly, so prime powers skip rho entirely.
3. **Deterministic Miller-Rabin**, tiered by size with Sinclair's
   seven bases at the top end — exact for every integer below 2^64.
4. **Fermat window.** A short scan around `sqrt(n)` catches
   semiprimes whose factors sit close together.
5. **Pollard p-1 probe.** One C-speed `powmod` with the lcm(1..128)
   exponent catches factors whose p-1 is smooth.
6. **Brent's Pollard rho** with batched gcd and an unrolled inner
   loop handles whatever survives, with deterministic restarts.

Duplicate inputs are answered from a cache. The program reads
`/input/<id>.in` and writes `/output/<id>.out` in the grader layout,
and falls back to stdin/stdout locally.

## Run it

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
