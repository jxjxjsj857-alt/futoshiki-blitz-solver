# futoshiki-blitz-solver

![futoshiki-blitz-solver](https://img.shields.io/badge/futoshiki--blitz--solver-live-brightgreen)
![runtime](https://img.shields.io/badge/runtime-Python%203.13-blue)
![license](https://img.shields.io/badge/license-MIT-lightgrey)

Fast Futoshiki solver for the make.fun bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989):
solve batches of N×N (4–8) Latin-square grids with inequality clues in the
least CPU time.

## Algorithm

- Every cell keeps a bitmask of its still-possible values.
- A work stack propagates to a fixed point: a settled cell clears its value
  from its row and column; an inequality `a < b` trims `a` below `b`'s
  largest possibility and `b` above `a`'s smallest, so bounds travel through
  chains of empty cells; a value with a single home in a row or column (a
  hidden single) is placed there, rescanning only units touched since the
  last scan.
- Search branches on the fewest-values cell (ties toward the most
  inequality-touched cell), trying values from the end the inequalities
  point to first.

## Run

The grader runs `python3 -P -s main.py`; the program reads the batch from
`/input/<id>.in` and writes the solved grids to `/output/<id>.out`. With no
`/input` file it reads standard input and writes standard output, so the
brief's sample works by hand:

```sh
python3 main.py < sample.txt
```
