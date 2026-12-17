# big-number-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ItzSudhan/big-number-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ItzSudhan/big-number-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A pure Python 3.13 factorer for up to 128 integers below 2^62. It strips the primes below 1000 with one gcd against their product, proves what is left prime with a Miller-Rabin test whose bases are deterministic for every number in range (so strong pseudoprimes and Carmichael numbers are caught), and checks for squares. Every composite left in the file is then split by Pollard's rho with Brent's cycle search, walked on three numbers at once modulo their product: by the Chinese remainder theorem that is the same walk modulo each, at well under three times the cost of one. All walks keep one schedule, so packs that lose a number are merged again, and numbers still left after the early rounds get one try of Pollard's p-1 (stage 1 to 2,000, stage 2 to 30,000). It reads `/input/<id>.in` and writes one line of sorted prime factors per number to `/output/<id>.out`.

## Run it

```sh
MAKEFUN_INPUT_DIR=./examples MAKEFUN_OUTPUT_DIR=./out python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=1pww8frk&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
