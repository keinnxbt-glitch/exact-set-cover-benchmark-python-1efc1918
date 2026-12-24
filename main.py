import os
import random
import sys
from math import ceil

sys.setrecursionlimit(10000)


def solve_one(U, masks_in):
    full = (1 << U) - 1
    union = 0
    for m in masks_in:
        union |= m
    if union != full:
        return -1
    masks = list({m for m in masks_in if m})
    if full in masks:
        return 1
    masks.sort(key=int.bit_count, reverse=True)
    # Drop dominated subsets (a subset of another is never needed).
    kept = []
    for m in masks:
        for k in kept:
            if m | k == k:
                break
        else:
            kept.append(m)
    masks = kept
    # Relabel elements by increasing degree: the lowest set bit of the
    # uncovered mask is then a rarest uncovered element, and a greedy
    # packing read off the lowest bits tries rare elements first.
    deg0 = [0] * U
    for m in masks:
        x = m
        while x:
            b = x & -x
            deg0[b.bit_length() - 1] += 1
            x ^= b
    newpos = [0] * U
    for np_, e in enumerate(sorted(range(U), key=deg0.__getitem__)):
        newpos[e] = np_
    relabeled = []
    for m in masks:
        nm = 0
        x = m
        while x:
            b = x & -x
            nm |= 1 << newpos[b.bit_length() - 1]
            x ^= b
        relabeled.append(nm)
    masks = relabeled
    M = len(masks)
    sizes = [m.bit_count() for m in masks]
    pref = [0]
    for s in sizes:
        pref.append(pref[-1] + s)
    BIT = [1 << i for i in range(M)]
    sets_of = [[] for _ in range(U)]    # element -> subset indices
    elems_of = []                       # subset -> elements
    cov = [0] * U                       # element -> bitmask of subsets
    conflict = [0] * U                  # element -> union of its subsets
    for si, m in enumerate(masks):
        es = []
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            es.append(e)
            sets_of[e].append(si)
            cov[e] |= BIT[si]
            conflict[e] |= m
        elems_of.append(es)
    deg = [len(s) for s in sets_of]
    # Fractional packing (dual) weights: w[e] >= 0 with the weights of
    # every subset summing to at most 1, so sum(w) lower-bounds any
    # cover, and the weight of the still-uncovered elements lower-
    # bounds any completion. Start from 1/degree, scale to feasibility,
    # then coordinate-ascent each weight until a containing subset is
    # tight.
    w = [1.0 / d for d in deg]
    loads = [0.0] * M
    for si, es in enumerate(elems_of):
        t = 0.0
        for e in es:
            t += w[e]
        loads[si] = t
    sc = 0.999999999 / max(loads)
    w = [x * sc for x in w]
    loads = [x * sc for x in loads]
    for e in range(U):
        mx = 0.0
        for s in sets_of[e]:
            if loads[s] > mx:
                mx = loads[s]
        slack = 1.0 - mx
        if slack > 1e-12:
            w[e] += slack
            for s in sets_of[e]:
                loads[s] += slack
    # Improve the dual locally: zero one weight at a time and re-ascend
    # only its neighbours (the only weights that can then grow), keeping
    # the change when the total grows. This moves the bound most of the
    # way from a maximal dual toward the LP optimum.
    neigh = []
    for e in range(U):
        lst = []
        x = conflict[e]
        while x:
            b = x & -x
            lst.append(b.bit_length() - 1)
            x ^= b
        neigh.append(lst)
    best = sum(w)
    rng = random.Random(7)
    cand = list(range(U))
    rng.shuffle(cand)
    for a in cand:
        w2 = w[:]
        loads2 = loads[:]
        delta = w[a]
        w2[a] = 0.0
        total = best - delta
        for si in sets_of[a]:
            loads2[si] -= delta
        lg = loads2.__getitem__
        for e in neigh[a]:
            slack = 1.0 - max(map(lg, sets_of[e]))
            if slack > 1e-12:
                w2[e] += slack
                total += slack
                for si in sets_of[e]:
                    loads2[si] += slack
        if total > best + 1e-9:
            w, loads, best = w2, loads2, total
    wsum0 = best
    lb = ceil(wsum0 - 1e-9)
    # Packing lower bound: elements no two of which share a subset.
    rem = full
    c = 0
    while rem:
        e = (rem & -rem).bit_length() - 1
        c += 1
        rem &= ~conflict[e]
    if c > lb:
        lb = c
    k = 0
    while pref[k] < U:
        k += 1
    if k > lb:
        lb = k
    # Greedy upper bound.
    rem = full
    ub = 0
    while rem:
        best_si = -1
        bg = -1
        for si, m in enumerate(masks):
            g = (m & rem).bit_count()
            if g > bg:
                bg = g
                best_si = si
        rem &= ~masks[best_si]
        ub += 1
    if lb >= ub:
        return ub
    allavail = (1 << M) - 1

    def reascent(rem, avail, w):
        # Re-ascend the dual weights for this subproblem: subsets that
        # were excluded and elements already covered no longer hold the
        # remaining weights down, so the bound can rise again.
        w = w[:]
        loads = [0.0] * M
        a = avail
        while a:
            b = a & -a
            si = b.bit_length() - 1
            a ^= b
            t = 0.0
            for e in elems_of[si]:
                if (rem >> e) & 1:
                    t += w[e]
            loads[si] = t
        x = rem
        while x:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            mx = 0.0
            for si in sets_of[e]:
                if avail & BIT[si] and loads[si] > mx:
                    mx = loads[si]
            slack = 1.0 - mx
            if slack > 1e-12:
                w[e] += slack
                for si in sets_of[e]:
                    if avail & BIT[si]:
                        loads[si] += slack
        ws = 0.0
        x = rem
        while x:
            b = x & -x
            ws += w[b.bit_length() - 1]
            x ^= b
        return w, ws

    def dfs(rem, avail, d, wsum, w, depth):
        # Can the uncovered elements be covered by d available subsets?
        if not rem:
            return True
        if d == 0 or wsum > d + 1e-9:
            return False
        if rem.bit_count() > pref[d if d < M else M]:
            return False
        if d == 1:
            a = avail
            while a:
                b = a & -a
                si = b.bit_length() - 1
                a ^= b
                if masks[si] & rem == rem:
                    return True
            return False
        if depth <= 2:
            w, wsum = reascent(rem, avail, w)
            if wsum > d + 1e-9:
                return False
        # Packing bound on the uncovered elements.
        r = rem
        c = 0
        while r:
            e = (r & -r).bit_length() - 1
            c += 1
            if c > d:
                return False
            r &= ~conflict[e]
        # Branch on a rare uncovered element: scan the first few
        # uncovered elements (rarest first) for the fewest available
        # subsets covering one of them.
        e_best = -1
        cov_best = 0
        bd = 999
        x = rem
        n = 0
        while x and n < 4:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            n += 1
            cv = cov[e] & avail
            dg = cv.bit_count()
            if dg < bd:
                bd = dg
                e_best = e
                cov_best = cv
                if dg <= 2:
                    break
        if bd == 0:
            return False
        if bd == 1:
            si = (cov_best & -cov_best).bit_length() - 1
            gain = masks[si] & rem
            gw = 0.0
            y = gain
            while y:
                bb = y & -y
                gw += w[bb.bit_length() - 1]
                y ^= bb
            return dfs(rem & ~masks[si], avail & ~BIT[si], d - 1,
                       wsum - gw, w, depth + 1)
        # Try the subsets covering that element, heaviest dual gain
        # first. Branch i takes subset i and excludes the ones before
        # it, so the branches partition the covers. A subset whose
        # gain mask is contained in an earlier branch's is skipped:
        # swapping it for the earlier subset covers at least as much.
        cand = []
        cv = cov_best
        while cv:
            bb = cv & -cv
            si = bb.bit_length() - 1
            cv ^= bb
            gain = masks[si] & rem
            gw = 0.0
            y = gain
            while y:
                b2 = y & -y
                gw += w[b2.bit_length() - 1]
                y ^= b2
            cand.append((gw, gain.bit_count(), si, gain))
        cand.sort(reverse=True)
        excl = 0
        kept_gains = []
        for gw, gc, si, gain in cand:
            dom = False
            for kg in kept_gains:
                if gain | kg == kg:
                    dom = True
                    break
            if not dom:
                kept_gains.append(gain)
                if wsum - gw <= d - 1 + 1e-9 and dfs(
                        rem & ~masks[si], avail & ~(excl | BIT[si]),
                        d - 1, wsum - gw, w, depth + 1):
                    return True
            excl |= BIT[si]
        return False

    for k in range(lb, ub):
        # Reduced-cost fixing: a subset in a cover of k subsets must
        # carry dual weight at least wsum0 - k + 1, or the rest of the
        # cover could not carry the remaining weight.
        thr = wsum0 - k + 1 - 1e-9
        avail0 = 0
        for si in range(M):
            if loads[si] >= thr:
                avail0 |= BIT[si]
        if dfs(full, avail0, k, wsum0, w, 0):
            return k
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(os.listdir(in_dir))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    ints = list(map(int, data.split()))
    i = 1
    out = []
    for _ in range(ints[0]):
        U = ints[i]
        M = ints[i + 1]
        i += 2
        masks = []
        for _ in range(M):
            k = ints[i]
            i += 1
            m = 0
            for _ in range(k):
                m |= 1 << ints[i]
                i += 1
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    fd = os.open(os.path.join(out_dir, out_name),
                 os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    with os.fdopen(fd, "wb") as f:
        f.write(("\n".join(out) + "\n").encode())
        os.fchmod(f.fileno(), 0o644)


if __name__ == "__main__":
    main()
