# Futoshiki Queue-MRV Solver

[![make.fun competition](https://img.shields.io/badge/make.fun-competition-C41C83)](https://make.fun/competitions/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![make.fun bounty](https://img.shields.io/badge/make.fun-bounty%20entry-orange)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![Built for make.fun](https://img.shields.io/badge/built%20for-make.fun-blue)](https://make.fun)

Fast exact solver for batches of Futoshiki puzzles (Latin-square grids with
inequality clues), written in pure Python 3 (standard library only) as a
make.fun bounty entry.

## How it works

- Each cell's candidate set is a bitmask integer (bit `v-1` = value `v`).
- A work stack propagates every domain shrink: a singleton removes its value
  from row/column peers, and each inequality `a < b` trims `b` to values above
  `min(a)` and `a` to values below `max(b)` — bounds travel through empty
  cells, so chains of inequalities tighten the whole grid.
- Hidden singles in each row/column are detected with a seen-once/seen-twice
  bit trick and propagated to a fixed point.
- Search branches on the minimum-remaining-values cell (degree tie-break),
  copying the small domain list per branch.

## Usage

Grading mode: reads the batch from `/input/<id>.in` and writes the solved
grids to `/output/<id>.out`.

Local mode: with no `/input/*.in` present, reads stdin and writes stdout.

```sh
python3 main.py < sample.txt
```

Input: `T`, then per puzzle `N K`, `N` lines of givens (`0` = empty), then
`K` lines `r1 c1 r2 c2` meaning `grid[r1][c1] < grid[r2][c2]`.
Output: each solved grid, `N` lines of space-separated integers.
