# Set Cover Blitz solver

[![make.fun bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/maulanaf85-hub/set-cover-blitz-solver-20261226/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/maulanaf85-hub/set-cover-blitz-solver-20261226/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover for batches of instances (U <= 40, M <= 64,
T <= 64), written for the make.fun bounty above. `main.py` reads the
batch file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes the
answers to `MAKEFUN_OUTPUT_DIR` (default `/output`), one integer per
instance: the minimum number of subsets covering the universe, or -1
when some element is in no subset.

## Method

- Elements are renumbered rarest-first, so the lowest set bit of an
  uncovered mask is the hardest element to cover; subsets are bitmasks.
- Upper bound: rarest-element greedy plus a width-64 beam search over
  uncovered masks.
- Lower bounds: largest-sizes sum, a greedy packing of elements no two
  of which share a subset, and dual weights from progressive filling
  (a feasible packing-LP solution: each subset's total weight <= 1, so
  the uncovered weight lower-bounds any cover of it).
- Exact decision search for k = lower bound, lower bound + 1, ... :
  branch on the rarest uncovered element, skip dominated candidates,
  memoize failed uncovered masks, and prune with the packing bound,
  the dual-weight bound, and a packed-gain bound (per-subset gain
  counters packed into bytes of one big integer, updated in parallel
  for each newly covered element; the largest `budget` gains must
  reach the uncovered count).

## Local checks

- All 4 public examples from the competition kit pass exactly
  (brief, edges, practice batch of 62, large batch of 49).
- Exactness verified against brute force on 3,309 generated small
  instances (random densities, duplicates, empty subsets, impossible
  instances, structured cases) plus hand-written edge cases
  (U = 1, U = 40 singletons, full-universe subset, all-empty subsets).
- The decision search visits 46,916 nodes over the 151 public
  instances; a generated T = 64 batch (U 30-40, M 42-64, mixed
  makers) solves in roughly 80-100 ms of CPU locally (Python 3.12).
