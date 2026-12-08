# 0/1 Knapsack Blitz — Fastest Solver (v2)

[![0/1 Knapsack Blitz](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/haidildariell/knapsack-blitz-v2/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/haidildariell/knapsack-blitz-v2/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Bounty: https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313

Solves 0/1 knapsack instances fast. Reads one `<id>.in` file from the input
directory and writes the optimal answers to `<id>.out` in the output
directory.

## Run

```sh
python3 main.py
```

For local testing, set `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR`
(defaults: `/input` and `/output`).

## Input / output

- Input: `T` test cases; each case is `N W` followed by `N` lines
  `weight value`.
- Output: one optimal integer per case, in the same order.

## Solver

Per case, after filtering to usable items (`weight <= W`, `value > 0`):

1. **All-fit:** if total weight `<= W`, the answer is the sum of values.
   Checked first on flat slices (C-speed max/sum).
2. **Top-k per weight class:** at most `floor(W/w)` items of weight `w`
   can ever be used, so only the highest-value ones are kept. This
   collapses e.g. 20,000 items at `W = 60` down to ~260.
3. **Branch and bound (primary solver):** items in value/weight order,
   fractional-knapsack upper bound from prefix sums (bisect, exact
   integer comparison, no floats in the bound), greedy incumbent, node
   budget. Proves optimality at the root on tiny-value shapes.
4. **SWAR packed-int DP (fallback):** the whole DP array lives in one
   big integer, one field per capacity/value with a guard bit; per item
   a handful of C-speed big-int ops replaces thousands of per-cell list
   operations. Capacity DP and value DP both, picked by the cheaper bound.
5. **`n <= 30`:** branch and bound first; if the budget runs out, meet
   in the middle with an incrementally pruned Pareto frontier.
6. A Pareto-frontier DP is kept only as a last-resort fallback.

Pure Python 3 standard library, no network access.
