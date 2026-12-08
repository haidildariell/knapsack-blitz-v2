#!/usr/bin/env python3
"""0/1 Knapsack Blitz — fastest solver (v2).

Reads one <id>.in file from the input directory (default /input, or
MAKEFUN_INPUT_DIR), writes the optimal answers to <id>.out in the output
directory (default /output, or MAKEFUN_OUTPUT_DIR).

Input format: T test cases; each case: "N W" then N lines "weight value".
Output: one optimal integer per case, in order. Every answer is exact.

Solver design (per case, after filtering to usable items only):
  - all-fit: total weight of usable items <= W -> sum of values. Checked
    first on flat slices (C-speed max/sum), so huge all-fit batches cost
    almost nothing.
  - top-k per weight class: when many items share a small capacity, only
    the floor(W/w) highest-value items of weight w can ever be used
    (any feasible set holds at most floor(W/w) of them, and swapping in
    a higher-value same-weight item never hurts). This collapses e.g.
    20,000 items at W=60 down to ~260 before the solver even starts.
  - branch and bound (primary solver): items in value/weight order,
    fractional-knapsack upper bound from prefix sums (bisect, exact
    integer comparison, no floats anywhere in the bound), greedy
    incumbent, node budget. Proves optimality at the root on the
    tiny-value and all-fit-like shapes; falls back when the budget
    runs out.
  - SWAR packed-int DP (fallback): the whole DP array lives in one big
    integer, one field per capacity/value, with a guard bit per field;
    per item a handful of C-speed big-int ops (shift/add/mask) replace
    thousands of per-cell list operations. Capacity DP and value DP
    both, picked by whichever bound is cheaper.
  - meet in the middle (n <= 30, only if branch and bound runs out of
    budget): Pareto frontier built incrementally, pruning after every
    item, so the frontier stays tiny on random data.
  - a Pareto-frontier DP is kept as a last-resort fallback for inputs
    that meet none of the four bounds (the contract says this never
    happens).
"""

import bisect
import os
import sys
from itertools import accumulate

BB_BUDGET_SMALL = 30000  # node budget, n <= 30 branch
BB_BUDGET = 10000  # node budget, larger branches


def branch_and_bound(items, W, budget):
    """Exact branch and bound. Returns (best, finished).

    items: list of (weight, value), all usable. Sorted by value/weight
    ratio; prefix sums give the fractional-knapsack upper bound in
    O(log n) via bisect. The bound is compared with exact integer
    arithmetic only, so pruning can never drop the optimum. `finished`
    is False when the node budget ran out (caller falls back).
    """
    order = sorted(items, key=lambda p: p[1] / p[0], reverse=True)
    n = len(order)
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i, (w, v) in enumerate(order):
        pw[i + 1] = pw[i] + w
        pv[i + 1] = pv[i] + v
    best = 0
    rem = W
    for w, v in order:
        if w <= rem:
            rem -= w
            best += v
    nodes = 0
    stack = [(0, W, 0)]
    while stack:
        i, cap, val = stack.pop()
        nodes += 1
        if nodes > budget:
            return best, False
        if i >= n or cap <= 0:
            if val > best:
                best = val
            continue
        j = bisect.bisect_right(pw, pw[i] + cap, i, n + 1) - 1
        base = val + (pv[j] - pv[i])
        if j >= n:
            if base < best + 1:
                continue
        elif base < best + 1:
            left = cap - (pw[j] - pw[i])
            wj, vj = order[j]
            # prune iff base + vj*left/wj < best + 1 (exact integers)
            if vj * left < (best + 1 - base) * wj:
                continue
        w, v = order[i]
        if w <= cap:
            stack.append((i + 1, cap, val))
            stack.append((i + 1, cap - w, val + v))
        else:
            stack.append((i + 1, cap, val))
    return best, True


def solve_capacity_swar(items, W, total_v):
    """Capacity DP with the whole dp array packed into one big int.

    One field per capacity (F bits, top bit is a guard). Per item the
    candidate array is a shift plus a constant added to every field,
    and the per-field max uses the guard-bit compare trick. All field
    values stay below 2**(F-1), so no borrow ever crosses a field.
    """
    F = total_v.bit_length() + 1
    if F < 2:
        F = 2
    NF = W + 1
    ALL = (1 << (NF * F)) - 1
    UNIT = ALL // ((1 << F) - 1)  # value 1 in every field
    H = UNIT << (F - 1)  # guard bit of every field
    P = 0
    for w, v in items:
        if w > W or v == 0:
            continue
        s = w * F
        Q = P << s
        LOW = (1 << s) - 1
        S = UNIT ^ (UNIT & LOW)  # value 1 in fields w..W only
        C = Q + v * S
        G = ((P | H) - (C & ~H)) & H  # guard set where P >= C
        M2 = G - (G >> (F - 1))  # expand guard bits to full fields
        P = (C ^ ((P ^ C) & M2)) & ALL
    return (P >> (W * F)) & ((1 << F) - 1)


def solve_value_swar(items, W, total_w, total_v):
    """Value DP (min weight per value) packed into one big int.

    Same guard-bit machinery, per-field min instead of max. INFV is
    larger than any reachable weight; F is sized so INFV + max weight
    still fits below the guard bit.
    """
    maxw = 0
    for w, _ in items:
        if w > maxw:
            maxw = w
    INFV = total_w + 1
    F = (total_w + maxw + 1).bit_length() + 1
    NF = total_v + 1
    ALL = (1 << (NF * F)) - 1
    UNIT = ALL // ((1 << F) - 1)
    H = UNIT << (F - 1)
    P = (INFV * UNIT) & ~((1 << F) - 1)  # field 0 = 0, rest INFV
    for w, v in items:
        if w > W or v == 0:
            continue
        s = v * F
        LOWMASK = (1 << s) - 1
        S_low = UNIT & LOWMASK
        S_high = UNIT ^ S_low
        Q = P << s
        Q |= INFV * S_low  # low fields stay unreachable
        C = Q + w * S_high
        G = ((P | H) - (C & ~H)) & H  # guard set where P >= C
        M2 = G - (G >> (F - 1))
        P = (P ^ ((P ^ C) & M2)) & ALL  # per-field min
    mask = (1 << F) - 1
    for v in range(total_v, -1, -1):
        if ((P >> (v * F)) & mask) <= W:
            return v
    return 0


def _pareto_inc(half, W):
    """Pareto frontier of one half, pruned after every item.

    Kept as (weight, -value) sorted by weight; the frontier stays
    small because dominated subsets are dropped as soon as they
    appear. sorted() merges the two sorted runs in C speed.
    """
    subs = [(0, 0)]
    for w, v in half:
        new = [(sw + w, sv - v) for sw, sv in subs if sw + w <= W]
        if not new:
            continue
        merged = sorted(subs + new)
        acc = list(accumulate((nv for _, nv in merged), min))
        pruned = []
        prev_w = -1
        for (ww, nv), a in zip(merged, acc):
            if nv == a and ww != prev_w:
                pruned.append((ww, nv))
                prev_w = ww
        subs = pruned
    return subs


def solve_mitm(items, W):
    """Meet in the middle for n <= 30 (fallback path)."""
    mid = len(items) // 2
    left = _pareto_inc(items[:mid], W)
    right = _pareto_inc(items[mid:], W)
    right_w = [w for w, _ in right]
    right_nv = [nv for _, nv in right]
    best = 0
    for w, nv in left:
        if w > W:
            continue
        i = bisect.bisect_right(right_w, W - w) - 1
        if i >= 0 and -nv - right_nv[i] > best:
            best = -nv - right_nv[i]
    return best


def solve_pareto(items, W):
    """Pareto-frontier DP (last resort; contract says unused)."""
    frontier = [(0, 0)]
    for w, v in items:
        merged = frontier + [(fw + w, fv + v) for fw, fv in frontier
                             if fw + w <= W]
        merged.sort(key=lambda p: (p[0], -p[1]))
        pruned = []
        best_v = -1
        last_w = -1
        for mw, mv in merged:
            if mw == last_w or mv <= best_v:
                continue
            pruned.append((mw, mv))
            best_v = mv
            last_w = mw
        frontier = pruned
    return frontier[-1][1] if frontier else 0


def topk_reduce(items, W):
    """Keep the top floor(W/w) values per weight class.

    At most floor(W/w) items of weight w fit in any feasible set, and
    among same-weight items the highest values dominate, so an optimum
    survives on the reduced set. Only worth it when n >> W.
    """
    buckets = {}
    for w, v in items:
        b = buckets.get(w)
        if b is None:
            buckets[w] = [v]
        else:
            b.append(v)
    out = []
    for w, vals in buckets.items():
        k = W // w
        if len(vals) > k:
            vals.sort(reverse=True)
            vals = vals[:k]
        out.extend((w, v) for v in vals)
    return out


def solve_case(usable, W):
    """usable: filtered list of (weight, value). Returns optimum."""
    if not usable:
        return 0
    total_w = sum(w for w, _ in usable)
    total_v = sum(v for _, v in usable)
    if total_w <= W:
        return total_v
    n = len(usable)
    if n <= 30:
        best, ok = branch_and_bound(usable, W, BB_BUDGET_SMALL)
        if ok:
            return best
        return solve_mitm(usable, W)
    if n > 1000 and n > 20 * W:
        usable = topk_reduce(usable, W)
        n = len(usable)
        total_w = sum(w for w, _ in usable)
        total_v = sum(v for _, v in usable)
    best, ok = branch_and_bound(usable, W, BB_BUDGET)
    if ok:
        return best
    if W <= total_v:
        if (W + 1) * (total_v.bit_length() + 1) > 100_000_000:
            return solve_pareto(usable, W)
        return solve_capacity_swar(usable, W, total_v)
    if (total_v + 1) * ((total_w + 1).bit_length() + 2) > 100_000_000:
        return solve_pareto(usable, W)
    return solve_value_swar(usable, W, total_w, total_v)


def solve_flat(nums, p, n, W):
    """Solve one case from the master number list at offset p.

    Strides directly out of nums (no intermediate flat copy): weights
    are nums[p::2], values nums[p+1::2] over the case's 2*n numbers.
    """
    end = p + 2 * n
    ws = nums[p:end:2]
    vs = nums[p + 1:end:2]
    if ws and max(ws) <= W and sum(ws) <= W:
        return sum(vs)
    usable = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
    return solve_case(usable, W)


def solve_all(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n = nums[p]
        W = nums[p + 1]
        p += 2
        if n == 0 or W == 0:
            p += 2 * n
            out.append("0")
            continue
        out.append(str(solve_flat(nums, p, n, W)))
        p += 2 * n
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    if not names:
        return 0
    name = names[0]
    stem = name[:-3]
    with open(os.path.join(in_dir, name), "r") as fh:
        data = fh.read()
    answers = solve_all(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
