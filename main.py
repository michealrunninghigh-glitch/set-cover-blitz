"""Exact minimum set cover, tuned for speed.

For each instance (universe size U <= 40, M <= 64 subsets) print the
size of a smallest cover, or -1 when some element is in no subset.

Method
------
* Subsets become Python int bitmasks; duplicates, empty subsets and
  subsets contained in another subset are dropped.
* Elements are relabelled by increasing degree, so the least significant
  uncovered bit is always a minimum-degree element to branch on.
* A greedy cover gives an upper bound.  A lower bound is the larger of
  ceil(U / largest subset) and a greedy packing bound (elements no two
  of which share a subset each need a different subset).
* Iterative deepening: a depth-first decision search asks whether a
  cover with k subsets exists, for k from the lower bound upwards.
  The search branches on a minimum-degree uncovered element over the
  subsets containing it, prunes with the packing bound and with the
  capacity slack (every chosen subset must cover at least
  largest - slack new elements), and memoises failed uncovered masks.
  When the slack is tiny, an eligible-subset variant additionally
  forward-checks that every uncovered element still lies in some
  subset that could be chosen.
"""

import os


def solve_instance(u, masks):
    if u == 0:
        return 0
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1

    # Essential subsets: an element lying in exactly one subset forces
    # that subset into every cover.  Take it, drop the elements it
    # covers, compactly relabel the rest, and solve the smaller
    # instance.  Dedupe first so copies cannot hide an essential
    # element; empty subsets are useless.
    masks = [m for m in dict.fromkeys(masks) if m]
    deg = [0] * u
    sole = [-1] * u
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            deg[e] += 1
            sole[e] = i
            mm ^= b
    pick = -1
    for e in range(u):
        if deg[e] == 1:
            pick = sole[e]
            break
    if pick >= 0:
        covered = masks[pick]
        remap = [-1] * u
        new_u = 0
        for e in range(u):
            if not (covered >> e) & 1:
                remap[e] = new_u
                new_u += 1
        if new_u == 0:
            return 1
        rest = []
        for i, m in enumerate(masks):
            if i == pick:
                continue
            nm = 0
            mm = m & ~covered
            while mm:
                b = mm & -mm
                nm |= 1 << remap[b.bit_length() - 1]
                mm ^= b
            if nm:
                rest.append(nm)
        return 1 + solve_instance(new_u, rest)

    # Drop duplicates / empty subsets, sort by size descending, and drop
    # any subset contained in a larger one.
    uniq = sorted({m for m in masks if m}, key=lambda m: -m.bit_count())
    ms = []
    for m in uniq:
        size = m.bit_count()
        dominated = False
        for kept in ms:
            if kept.bit_count() == size:
                break
            if m & ~kept == 0:
                dominated = True
                break
        if not dominated:
            ms.append(m)

    # Relabel elements by increasing degree.
    deg = [0] * u
    for m in ms:
        mm = m
        while mm:
            b = mm & -mm
            deg[b.bit_length() - 1] += 1
            mm ^= b
    order = sorted(range(u), key=lambda e: deg[e])
    pos = [0] * u
    for new, old in enumerate(order):
        pos[old] = new
    relabelled = []
    for m in ms:
        nm = 0
        mm = m
        while mm:
            b = mm & -mm
            nm |= 1 << pos[b.bit_length() - 1]
            mm ^= b
        relabelled.append(nm)
    ms = relabelled

    maxsz = max(m.bit_count() for m in ms)
    elem = [[] for _ in range(u)]
    for m in ms:
        mm = m
        while mm:
            b = mm & -mm
            elem[b.bit_length() - 1].append(m)
            mm ^= b
    elem = [tuple(x) for x in elem]
    neigh = [0] * u
    for e in range(u):
        acc = 0
        for m in elem[e]:
            acc |= m
        neigh[e] = acc
    neigh = tuple(neigh)

    # Greedy upper bound.
    unc = full
    ub = 0
    while unc:
        pc = unc.bit_count()
        cap = maxsz if maxsz < pc else pc
        best = 0
        bestv = -1
        for m in ms:
            v = (m & unc).bit_count()
            if v > bestv:
                bestv = v
                best = m
                if v >= cap:
                    break
        unc &= ~best
        ub += 1

    def packing(x):
        c = 0
        while x:
            b = x & -x
            c += 1
            x &= ~neigh[b.bit_length() - 1]
        return c

    lb = (u + maxsz - 1) // maxsz
    p = packing(full)
    if p > lb:
        lb = p
    if lb >= ub:
        return ub

    memo = {}

    def can(unc, k):
        if unc == 0:
            return True
        if k <= 0:
            return False
        slack = k * maxsz - unc.bit_count()
        if slack < 0:
            return False
        if k <= memo.get(unc, -1):
            return False
        e = (unc & -unc).bit_length() - 1
        if k == 1:
            for m in elem[e]:
                if m & unc == unc:
                    return True
            memo[unc] = k
            return False
        # Packing bound.
        c = 0
        x = unc
        while x:
            b = x & -x
            c += 1
            if c > k:
                memo[unc] = k
                return False
            x &= ~neigh[b.bit_length() - 1]
        need = maxsz - slack
        for m in elem[e]:
            c = m & unc
            if c.bit_count() >= need and can(unc & ~c, k - 1):
                return True
        memo[unc] = k
        return False

    def can_eligible(unc, k, elig):
        # Like can(), but elig holds only subsets that could still be
        # chosen; used when the capacity slack is tiny.
        if unc == 0:
            return True
        if k <= 0:
            return False
        slack = k * maxsz - unc.bit_count()
        if slack < 0:
            return False
        if k <= memo.get(unc, -1):
            return False
        e = (unc & -unc).bit_length() - 1
        bit = 1 << e
        if k == 1:
            # A single subset either covers everything or not; the
            # packing loop below cannot change that verdict.
            for m in elig:
                if m & bit and m & unc == unc:
                    return True
            memo[unc] = k
            return False
        c = 0
        x = unc
        while x:
            b = x & -x
            c += 1
            if c > k:
                memo[unc] = k
                return False
            x &= ~neigh[b.bit_length() - 1]
        for m in elig:
            if not m & bit:
                continue
            new_unc = unc & ~m
            if new_unc == 0:
                return True
            slack_child = (k - 1) * maxsz - new_unc.bit_count()
            if slack_child < 0:
                continue
            need = maxsz - slack_child
            new_elig = []
            covered = 0
            for other in elig:
                if other is m:
                    continue
                mg = other & new_unc
                if mg.bit_count() >= need:
                    new_elig.append(other)
                    covered |= mg
            if covered != new_unc:
                continue
            if can_eligible(new_unc, k - 1, tuple(new_elig)):
                return True
        memo[unc] = k
        return False

    for k in range(lb, ub):
        slack = k * maxsz - u
        if slack <= 1:
            need = maxsz - slack
            elig = tuple(m for m in ms if m.bit_count() >= need)
            covered = 0
            for m in elig:
                covered |= m
            ok = covered == full and can_eligible(full, k, elig)
        else:
            ok = can(full, k)
        if ok:
            return k
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    names.sort()
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = list(map(int, fh.read().split()))
        answers = []
        if data:
            t = data[0]
            idx = 1
            for _ in range(t):
                u = data[idx]
                mcount = data[idx + 1]
                idx += 2
                masks = []
                for _ in range(mcount):
                    k = data[idx]
                    idx += 1
                    mask = 0
                    for _ in range(k):
                        mask |= 1 << data[idx]
                        idx += 1
                    masks.append(mask)
                answers.append(str(solve_instance(u, masks)))
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            if answers:
                fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
