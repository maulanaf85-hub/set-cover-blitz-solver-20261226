import os
from math import ceil

BITLEN = int.bit_length
BITCOUNT = int.bit_count


def solve_one(u, subsets, freq):
    bitlen = BITLEN
    bitcount = BITCOUNT
    if 0 in freq:
        return -1
    full = (1 << u) - 1
    # Renumber elements rarest-first: the lowest set bit of any uncovered
    # mask is then the hardest element to cover, which drives branching,
    # the packing bound and the beam expansion below.
    order = sorted(range(u), key=freq.__getitem__)
    rank = [0] * u
    for r, e in enumerate(order):
        rank[e] = r
    mask_set = set()
    for elems in subsets:
        mask = 0
        for e in elems:
            mask |= 1 << rank[e]
        if mask:
            mask_set.add(mask)
    if full in mask_set:
        return 1
    masks = sorted(mask_set, key=int.bit_count, reverse=True)
    # cand[e]: masks covering e (largest first); cand_idx[e]: their indices;
    # elems[i]: elements of masks[i]; neigh[e]: union of cand[e].
    cand = [[] for _ in range(u)]
    cand_idx = [[] for _ in range(u)]
    elems_of = []
    expanded = [0] * u
    gv0 = 0
    for i, mask in enumerate(masks):
        es = []
        bit = 1 << (8 * i)
        gv0 += bitcount(mask) << (8 * i)
        m = mask
        while m:
            lsb = m & -m
            e = bitlen(lsb) - 1
            es.append(e)
            cand[e].append(mask)
            cand_idx[e].append(i)
            expanded[e] |= bit
            m ^= lsb
        elems_of.append(es)
    neigh = []
    for c in cand:
        nb = 0
        for mask in c:
            nb |= mask
        neigh.append(nb)
    sizes = [bitcount(mask) for mask in masks]
    pref = [0]
    for s in sizes:
        pref.append(pref[-1] + s)

    # Lower bound: largest-sizes sum and a greedy packing of elements no
    # two of which share a subset (rarest first).
    total = 0
    lb = 0
    for s in sizes:
        total += s
        lb += 1
        if total >= u:
            break
    rem = full
    pack = 0
    while rem:
        e = bitlen(rem & -rem) - 1
        pack += 1
        rem &= ~neigh[e]
    if pack > lb:
        lb = pack

    # Upper bound: rarest-element greedy, then a width-64 beam search over
    # uncovered masks (expand on the rarest uncovered element, keep the
    # states with fewest elements left).
    uncovered = full
    ub = 0
    while uncovered:
        e = bitlen(uncovered & -uncovered) - 1
        best = 0
        best_gain = -1
        for mask in cand[e]:
            gain = bitcount(mask & uncovered)
            if gain > best_gain:
                best_gain = gain
                best = mask
        uncovered &= ~best
        ub += 1
    if ub > lb:
        states = {full}
        depth = 0
        while depth < ub - 1:
            nxt = set()
            add = nxt.add
            for unc in states:
                e = bitlen(unc & -unc) - 1
                for mask in cand[e]:
                    add(unc & ~mask)
            depth += 1
            if 0 in nxt:
                ub = depth
                break
            if len(nxt) > 64:
                states = sorted(nxt, key=int.bit_count)[:64]
            else:
                states = nxt
    if lb >= ub:
        return ub

    # Dual weights by progressive filling: every still-active element's
    # weight grows at unit rate until some subset's total weight reaches
    # 1, then that subset's elements freeze.  The result is feasible for
    # the packing LP (each subset's weight <= 1), so the weight of the
    # uncovered elements lower-bounds any cover of them.
    # An element's weight is the clock time at which it freezes; a subset
    # with frozen weight f and r active elements fills at time
    # (1 - f) / r, so only the minimum over subsets is needed per round.
    w = [0.0] * u
    active = [True] * u
    frozen = [0.0] * len(masks)
    rate = sizes[:]
    clock = 0.0
    left = u
    while left:
        best_t = None
        best_i = -1
        for i, r in enumerate(rate):
            if r:
                t = (1.0 - frozen[i]) / r
                if best_t is None or t < best_t:
                    best_t = t
                    best_i = i
        clock = best_t
        for e in elems_of[best_i]:
            if active[e]:
                active[e] = False
                w[e] = clock
                left -= 1
                for i in cand_idx[e]:
                    rate[i] -= 1
                    frozen[i] += clock
    wsum = sum(w)
    dual_lb = ceil(wsum - 1e-7)
    if dual_lb > lb:
        lb = dual_lb
    if lb >= ub:
        return ub

    # Packed gain counters: byte i of gv is the number of uncovered
    # elements in masks[i].  Subtracting expanded[e] for each newly
    # covered element e updates every counter at once, and threshold
    # counts on the packed bytes give the sum of the largest `budget`
    # gains (a cover needs that sum to reach the uncovered count).
    ones = ((1 << (8 * len(masks))) - 1) // 255
    high = ones * 0x80
    tones = [t * ones for t in range(sizes[0] + 2)]

    memo = {}

    def feasible(unc, budget, ws, gv, memo=memo, pref=pref, cand=cand,
                 neigh=neigh, w=w, expanded=expanded, high=high,
                 tones=tones, bitlen=BITLEN, bitcount=BITCOUNT):
        if not unc:
            return True
        if budget <= 0:
            return False
        if memo.get(unc, -1) >= budget:
            return False
        pc = bitcount(unc)
        if pc > pref[budget] or ws > budget + 1e-7:
            memo[unc] = budget
            return False
        e = bitlen(unc & -unc) - 1
        if budget == 1:
            for mask in cand[e]:
                if mask & unc == unc:
                    return True
            memo[unc] = budget
            return False
        # Packing bound on the uncovered elements.
        rem = unc & ~neigh[e]
        need = 1
        while rem:
            ee = bitlen(rem & -rem) - 1
            need += 1
            if need > budget:
                memo[unc] = budget
                return False
            rem &= ~neigh[ee]
        # Sum of the largest `budget` gains must reach pc.
        s = 0
        t = 1
        gv_high = gv | high
        while s < pc:
            cnt = bitcount((gv_high - tones[t]) & high)
            if not cnt:
                break
            s += budget if cnt > budget else cnt
            t += 1
        if s < pc:
            memo[unc] = budget
            return False
        # Branch on the rarest uncovered element, skipping subsets whose
        # newly covered part is dominated by an earlier candidate.
        kept = []
        for mask in cand[e]:
            cov = mask & unc
            dominated = False
            for other in kept:
                if cov | other == other:
                    dominated = True
                    break
            if dominated:
                continue
            kept.append(cov)
            child_ws = ws
            child_gv = gv
            mm = cov
            while mm:
                lsb = mm & -mm
                ee = bitlen(lsb) - 1
                child_ws -= w[ee]
                child_gv -= expanded[ee]
                mm ^= lsb
            if child_ws > budget - 1 + 1e-7:
                continue
            if feasible(unc & ~mask, budget - 1, child_ws, child_gv):
                return True
        memo[unc] = budget
        return False

    for k in range(lb, ub):
        if feasible(full, k, wsum, gv0):
            return k
    return ub


def solve_batch(data):
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    t = ints[0]
    p = 1
    out = []
    for _ in range(t):
        u = ints[p]
        m = ints[p + 1]
        p += 2
        subsets = []
        freq = [0] * u
        for _ in range(m):
            k = ints[p]
            elems = ints[p + 1:p + 1 + k]
            p += 1 + k
            subsets.append(elems)
            for e in elems:
                freq[e] += 1
        out.append(str(solve_one(u, subsets, freq)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if not names:
        import sys
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    result = solve_batch(data)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    try:
        with open(out_path, "w") as f:
            f.write(result)
    except OSError:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w") as f:
            f.write(result)


if __name__ == "__main__":
    main()
