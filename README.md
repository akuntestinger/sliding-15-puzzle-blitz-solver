# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/akuntestinger/sliding-15-puzzle-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/akuntestinger/sliding-15-puzzle-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

An exact solver for the 4x4 sliding 15-puzzle: given a file holding
1-14 boards back to back (four lines of four integers per board, 0 is
the blank), it writes the minimum number of single-tile slides for
each board, one integer per line, in the same order.

## Method

The heuristic is the maximum of three additive (disjoint)
pattern-database partitions. Each partition splits the 15 tiles into
three groups of five. For a group, `tables.txt` (zlib-deflated
base64 text, unpacked once per run) stores, for every placement of
the group's five tiles, `k = (d - m) / 2`, where `m` is the group's
Manhattan sum and `d` is the minimum over all blank positions of the
fewest moves of group tiles that bring them home while other tiles
move for free in the abstraction. A partition bound is
`Manhattan_total + 2 * (k1 + k2 + k3)`. It never overshoots the true
optimum: every move of a solution moves a tile of exactly one group,
and each group's table value is at most the number of moves of that
group's tiles in the solution. The three partitions use different
groupings, and the bound is the maximum of the three, raised by
pathmax along each search path (still admissible, and it makes
`f = g + h` non-decreasing along a path).

The search is exact bucket A* over `f` (Dial buckets keyed by
`(f, g)`, largest `g` first inside an `f` bucket) with a best-`g`
table per board. It stops only with a proof: a goal generated with
`g` at most the current bucket `f`, or a known goal length once
every frontier board has `f` at least that length. No bound is
guessed, no beam is used, and the output is deterministic.

## Run

```
python3 -P -s main.py
```

The program reads the single `.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) and writes the matching `.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`). With no input file
present, it reads boards from stdin and writes answers to stdout,
so the brief's sample works as `python3 main.py < sample.txt`
(printing `9`). Python 3.13, standard library only, no network.
