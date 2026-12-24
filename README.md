# exact-set-cover-benchmark-python-1efc1918

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/keinnxbt-glitch/exact-set-cover-benchmark-python-1efc1918/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/keinnxbt-glitch/exact-set-cover-benchmark-python-1efc1918/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover for a batch of instances, as fast as possible in Python. Subsets are bitmask integers; dominated subsets are dropped and elements relabeled by degree. A fractional packing dual bound (coordinate ascent plus local improvement) gives a strong lower bound, then an iterative-deepening depth-first search branches on a rare uncovered element with exclusion branches, packing bounds, dual re-ascent in shallow nodes, and reduced-cost fixing.

## Run it

```sh
python3 -P -s main.py
```

It reads the one file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`): one line per instance, the fewest subsets covering the universe, or -1 if there is no cover.

---

<sub>Entered on [make.fun](https://make.fun/?ref=egxj9drf&utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
