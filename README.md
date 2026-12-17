# Futoshiki Blitz Solver

[![make.fun competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![make.fun rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/verrydimah-cpu/futoshiki-blitz-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![make.fun reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/verrydimah-cpu/futoshiki-blitz-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Futoshiki solver in a single Python file (`main.py`, standard
library only). It solves batches of 4x4 to 8x8 Futoshiki puzzles:
fill each grid with 1..N so every row and column holds each number
once, every given number is kept, and every inequality holds.

## How it works

- Each cell keeps its possible values as a bitmask domain.
- Queue-driven constraint propagation: a settled cell removes its
  value from its row and column, and each inequality pushes its
  bound through empty cells (the smaller cell stays below the
  larger cell's largest possible value, and vice versa). A cell is
  only re-queued when it settles or one of its bounds actually moves.
- Hidden singles: before branching, every row and column is scanned
  for a value that fits in only one cell, which is then forced.
- Branching picks a cell with the fewest values left (MRV, found via
  a `bytes.translate` popcount table), tie-broken by how many
  unsettled peers and inequalities it constrains.

## Input / output

In grading, the program reads the batch from the single `.in` file
in the input directory (`MAKEFUN_INPUT_DIR`, else `/input`) and
writes the solved grids to the matching `.out` file in the output
directory (`MAKEFUN_OUTPUT_DIR`, else `/output`).

Run by hand with no input directory present, it reads standard input
and writes standard output instead, so the brief's sample works:

```text
1
4 6
0 0 0 0
3 0 0 0
4 0 0 0
0 0 0 0
0 0 0 1
0 1 0 2
0 2 0 3
1 2 1 3
2 3 2 2
3 1 3 0
```

```console
$ python3 main.py < sample.txt
1 2 3 4
3 4 1 2
4 3 2 1
2 1 4 3
```

Input format: line 1 is `T`, the number of puzzles. Each puzzle
starts with `N K` (grid size and inequality count), then N lines of
N integers (0 for empty), then K lines `r1 c1 r2 c2` (0-based)
meaning `grid[r1][c1] < grid[r2][c2]`. Output is each solved grid,
N lines of N space-separated integers, in input order.

## License

MIT — see [LICENSE](LICENSE).
