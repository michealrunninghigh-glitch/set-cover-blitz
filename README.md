# Set Cover Blitz

[![make.fun bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/michealrunninghigh-glitch/set-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/michealrunninghigh-glitch/set-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover in pure Python (standard library only), tuned
for least CPU time. For every instance in the input batch it prints the
size of a smallest cover of the universe, or `-1` when some element is
in no subset.

## How it works

- Subsets are Python `int` bitmasks; duplicates, empty subsets and
  subsets contained in another subset are dropped.
- Elements are relabelled by increasing degree, so the least
  significant uncovered bit is always a minimum-degree element.
- A greedy cover gives an upper bound; the lower bound is the larger
  of `ceil(U / largest subset)` and a greedy packing bound (elements
  no two of which share a subset each need a different subset).
- Iterative deepening: a depth-first decision search checks whether a
  cover with `k` subsets exists, for `k` from the lower bound upwards.
  It branches on a minimum-degree uncovered element, prunes with the
  packing bound and the capacity slack (each chosen subset must cover
  at least `largest - slack` new elements), and memoises failed
  uncovered masks. When the slack is tiny, an eligible-subset variant
  forward-checks that every uncovered element still lies in a subset
  that could be chosen.

## Run

The program reads the single `.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) and writes the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`):

```sh
python3 -P -s main.py
```

## Verification

Checked against all four public examples (exact match, deterministic
across repeated runs), against brute-force enumeration on thousands of
random small instances, and against an independent MILP oracle on
random medium instances.
