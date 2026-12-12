"""Finite, exact digraph tests. All existence arguments are analytic."""
# The path-law fixtures and some arithmetic tests adapt the companion to
# Wu and Peng, DOI 10.5281/zenodo.25114588. Its notice follows.
# MIT License
#
# Copyright (c) 2026 Peiwei Wu and Qian Peng
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

import ast
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path


def check(test, reason):
    if not test:
        raise ValueError(reason)


def digraph(n, edges):
    out = [set() for _ in range(n)]
    inc = [set() for _ in range(n)]
    for x, y in edges:
        check(0 <= x < n and 0 <= y < n and x != y, "arc domain")
        out[x].add(y)
        inc[y].add(x)
    return tuple(map(frozenset, out)), tuple(map(frozenset, inc))


def digon(d, x, y):
    return y in d[0][x] and y in d[1][x]


def acyclic(d, row):
    # Source elimination, repeated independently within every nonzero class.
    live = {v for v, c in enumerate(row) if c}
    while live:
        sources = {v for v in live if all(row[u] != row[v] for u in d[1][v] & live)}
        if not sources:
            return False
        live -= sources
    return True


def omega(d):
    n = len(d[0])
    for s in range(n, 0, -1):
        if any(all(digon(d, x, y) for x, y in combinations(vs, 2))
               for vs in combinations(range(n), s)):
            return s
    return 0


def degrees(d):
    a, b = [[len(vs) for vs in nb] for nb in d]
    return (max(map(min, a, b)), max(x*y for x, y in zip(a, b)),
            min(max(a), max(b)), max(max(a), max(b)))


def subsets(d):
    """Three separate subset recurrences for acyclicity, clique and dichromatic number."""
    n = len(d[0])
    out = [sum(1 << v for v in vs) for vs in d[0]]
    bi = [sum(1 << v for v in a & b) for a, b in zip(*d)]
    dag, clique, chi = [True], [True], [0]
    best = 0
    for mask in range(1, 1 << n):
        b = mask & -mask
        i = b.bit_length()-1
        rest = mask ^ b
        clique.append(clique[rest] and rest & bi[i] == rest)
        if clique[-1]:
            best = max(best, bin(mask).count("1"))
        dag.append(any(not (out[v] & mask) and dag[mask ^ (1 << v)]
                       for v in range(n) if mask >> v & 1))
        if dag[-1]:
            chi.append(1)
        else:
            r = rest
            val = n
            while True:
                if dag[b | r]:
                    val = min(val, 1 + chi[rest ^ r])
                    if val == 2:
                        break
                if not r:
                    break
                r = (r-1) & rest
            chi.append(val)
    return chi[-1], best


def cycle_blowup(sizes):
    part = [i for i, t in enumerate(sizes) for _ in range(t)]
    return digraph(len(part), ((i, j) for i, x in enumerate(part)
                                for j, y in enumerate(part) if i != j and (y-x) % 3 != 2))


def split_copies(a, b, r):
    # All arcs from the first clique to the second within a copy,
    # and from the second to the first between distinct copies.
    n = (a+b)*r
    def arc(x, y):
        i, s = divmod(x, a+b)
        j, t = divmod(y, a+b)
        return (s < a or t >= a) if i == j else t < a <= s
    return digraph(n, ((x, y) for x in range(n) for y in range(n) if x != y and arc(x, y)))


def cases():
    for sizes in product(range(1, 4), repeat=3):
        yield "C3", cycle_blowup(sizes)
    for t in range(1, 8):
        yield "tournament", digraph(7, ((i, j) for i in range(7) for j in range(7)
                                        if (j-i) % 7 in (1, 2, 4) or (i != j and max(i, j) < t)))
    for mask in range(1 << 6):
        yield "bipartite", digraph(5, ((i, j+2) if mask >> (3*i+j) & 1 else (j+2, i)
                                       for i in range(2) for j in range(3)))
    seed = 20261212
    for i in range(200):
        n = 5+i % 5
        arcs = []
        for x, y in permutations(range(n), 2):
            seed = (1664525*seed+1013904223) % (1 << 32)
            if seed >> 29 <= i % 6:
                arcs.append((x, y))
        yield "random", digraph(n, arcs)


def degree_test():
    counts = Counter()
    for tag, d in cases():
        chi, w = subsets(d)
        check(w == omega(d), "digon clique count")
        low, square, side, high = degrees(d)
        need = 2*chi-2-w
        # chi <= ceil((d+1+w)/2) iff d > 2*chi-3-w.
        check(need <= side and need <= high, "one-sided rounded bound")
        check(need <= 0 or square > (need-1)**2,
              "geometric rounded bound")
        if tag == "C3" and len(d[0]) == 3*w:
            check(chi == (3*w+1)//2 and low == high == 2*w-1, "triangle sharpness")
        counts[tag] += 1
        counts["unbalanced"] += any(len(x) != len(y) for x, y in zip(*d))
        counts["low failures"] += need >= low+1
    for a, b in [(1, 2), (2, 2), (2, 3), (3, 3)]:
        t = a+b
        d = split_copies(a, b, t)
        check(degrees(d)[0] == t-1, "split degree")
        check(all(digon(d, i, j) == (i//t == j//t and (i % t < a) == (j % t < a))
                  for i, j in combinations(range(t*t), 2)), "split structure")
        # Enumerate all possible local palettes of a putative (t-1)-colouring.
        colours = range(t-1)
        overlaps = [set(x) & set(y) for x in combinations(colours, a)
                    for y in combinations(colours, b)]
        check(all(overlaps), "shared colour")
        for i, j in combinations(range(t), 2):
            for x, y, u, v in product(range(a), range(a, t), range(a), range(a, t)):
                path = [i*t+x, i*t+y, j*t+u, j*t+v, i*t+x]
                check(all(r in d[0][q] for q, r in zip(path, path[1:])), "split cycle")
        check(acyclic(d, tuple(range(1, t+1))*t), "split upper bound")
        if a >= 2:
            check((t+b+1)//2 < t, "split violation")
        if t <= 3:
            check(subsets(d) == (t, b), "split direct")
    check(sum(counts[k] for k in ("C3", "bipartite", "tournament", "random")) == 298,
          "degree coverage")
    return counts


def rows(n, row=(), used=0):
    if n == len(row):
        yield row
    else:
        for c in range(used+2):
            yield from rows(n, row+(c,), max(used, c))


def maxima(d, states):
    # A maximum partial k-colouring with holes must use all k colours.
    # Zero labels are holes. The others appear in first-occurrence order.
    best = {}
    for f in states:
        h = f.count(0)
        k = max(f)
        if not k or (k in best and h > best[k][0]) or not acyclic(d, f):
            continue
        if k not in best or h < best[k][0]:
            best[k] = h, []
        best[k][1].append(f)
    for k, (h, fs) in sorted(best.items()):
        if h:
            for f in fs:
                yield k, f


def unique(nb, f, x):
    occ = Counter(f[v] for v in nb[x])
    return {f[v]: v for v in nb[x] if f[v] and occ[f[v]] == 1}


def moves(f, p):
    return tuple((x, f[y]) for x, y in zip(p, p[1:]))


def moved(f, paths):
    g = list(f)
    for p in paths:
        g[p[-1]] = 0
        for x, c in moves(f, p):
            g[x] = c
    return tuple(g)


def shift(d, f, paths, gain=0):
    g = moved(f, paths)
    check(acyclic(d, g), "shift acyclicity")
    check(g.count(0)+gain == f.count(0), "hole balance")
    return g


def compatible(d, f, p, q):
    return set(p).isdisjoint(q) and all(c != e or (y not in d[0][x] and y not in d[1][x])
                                        for x, c in moves(f, p) for y, e in moves(f, q))


def rich(f, paths, T):
    cols = sorted({f[x] for p in paths for x in p[1:-1]})
    if len(paths[0]) > 2 and len(cols) <= 2*T:
        return False
    # For every forbidden colour set at least two different starts must survive.
    for S in combinations(cols, min(len(cols), 2*T)):
        if len({p[0] for p in paths if all(f[x] not in S for x in p[1:-1])}) < 2:
            return False
    return True


def backward(d, f, paths, w):
    j = len(paths[0])-1
    choices = defaultdict(lambda: defaultdict(set))
    fixed = Counter()
    seqs = set()
    for p in paths:
        seq = tuple(f[x] for x in p[1:])
        seqs.add((p[0], seq))
        for i in range(j):
            a = f[p[i]] if i else p[0]
            choices[i, seq[i:]][a].add(p[i])
            fixed[i, a] += 1
    check(len(seqs) == len(paths), "determination")
    for family in choices.values():
        for left, right in combinations(family.values(), 2):
            check(all(digon(d, x, y) for x in left for y in right), "backward digons")
        check(len(family) <= w, "branch count")
    check(len(paths) <= w**j and max(fixed.values()) <= w**(j-1), "backward counts")


def laws(d, f, k, w, T, cnt, R=0):
    H = [x for x, c in enumerate(f) if not c]
    live = {(x,): F(1) for x in H}
    done = defaultdict(dict)
    for j in range(1, T+1):
        arrivals = defaultdict(dict)
        assigned = Counter()
        for path, mass in live.items():
            v = path[-1]
            g = shift(d, f, [path])
            for nb in d:
                check({g[x] for x in nb[v] if g[x]} == set(range(1, k+1)), "two incidences")
            before = unique(d[0], f, v)
            after = unique(d[0], g, v)
            used = {f[x] for x in path}
            opts = sorted(set(before)-used)
            check(opts == sorted(set(after)-used), "unchanged classes")
            check(len(opts) >= 2*k-len(d[0][v])-(j-1), "forward choices")
            if R:
                check(len(opts) >= R, "specified branching")
                opts.sort(key=lambda c: -before[c])
                opts = opts[:R]
            if not opts:
                done[path[0]][path] = mass
                continue
            for c in opts:
                y = before[c]
                check(after[c] == y, "unique owner")
                q = path+(y,)
                check(len({f[x] for x in q}) == len(q), "rainbow")
                shift(d, f, [q])
                arrivals[y][q] = mass*F(1, len(opts))
                assigned[v, c] += arrivals[y][q]
                cnt["extensions"] += 1
        live = {}
        for v, data in arrivals.items():
            paths = list(data)
            backward(d, f, paths, w)
            if R:
                check(all(t == F(1, R**j) for t in data.values()), "unit arrival")
                check(sum(data.values()) <= F(w, R)**j, "position")
            if j < T and rich(f, paths, T):
                cnt["continued"] += len(paths)
                live.update(data)
            else:
                if j < T:
                    check(len(paths) <= 2*T*T*w**(j-1), "early stop")
                    cnt["early"] += len(paths)
                for p, z in data.items():
                    done[p[0]][p] = z
        if R:
            check(all(t <= F(w**(j-1), R**j) for t in assigned.values()), "assignment")
    end = Counter()
    for x in H:
        check(sum(done[x].values()) == 1, "total mass")
        for path, mass in done[x].items():
            end[path[-1]] += mass
    if R > w:
        bound = F(w, R)**T+F(2*T*T, R-w)
        check(all(t <= bound for t in end.values()), "endpoints")
    return done


def parallel(d, f, done, cnt, a):
    H = sorted(done)
    # Build the undirected incidence graph of Section 5. Every variable
    # contributing to a monitored count must lie in the fourth ball.
    support = {h: {v for p in done[h] for v in p} for h in H}
    adj = [set(x | y) for x, y in zip(*a)]
    for h in H:
        for v in support[h]-{h}:
            adj[h].add(v)
            adj[v].add(h)
    for v, U in enumerate(a[0]):
        ball = {v}
        for _ in range(4):
            ball |= {y for x in ball for y in adj[x]}
        for h in H:
            if any(path[-1] in U for path in done[h]):
                check(h in ball, "endpoint locality")
            if h in U:
                for q in H:
                    if not support[h].isdisjoint(support[q]) or any(
                            (a[0][z] | a[1][z]) & support[q] for z in support[h]):
                        check(q in ball, "conflict locality")
    total = 0
    for pat in product(*[[None]+list(done[x]) for x in H]):
        active = [p for p in pat if p is not None]
        keep = [p for p in active if all(p == q or compatible(a, f, p, q) for q in active)]
        g = shift(d, f, keep)
        check({x for x, c in enumerate(g) if not c} ==
              (set(H)-{p[0] for p in keep}) | {p[-1] for p in keep}, "parallel holes")
        mass = F(1, 2**len(H))
        for p in active:
            mass *= done[p[0]][p]
        total += mass
        cnt["patterns"] += 1
        cnt["multiple"] += len(keep) >= 2
    check(total == 1, "round mass")


def sweep():
    cnt = Counter()
    for n in range(1, 5):
        arcs = list(permutations(range(n), 2))
        states = list(rows(n))
        for bits in range(1 << len(arcs)):
            d = digraph(n, (e for j, e in enumerate(arcs) if bits >> j & 1))
            chi, w = subsets(d)
            low, square, side, high = degrees(d)
            need = 2*chi-2-w
            check(need <= low, "small rounded bound")
            check(low*low <= square <= high*high and low <= side <= high, "hierarchy")
            cnt["digraphs"] += 1
            a = forward(d)
            batch_checks(d, low, chi, w, cnt)
            for k, f in maxima(d, states):
                check(k < chi, "maximum states")
                cnt["states"] += 1
                parallel(d, f, laws(d, f, k, w, 3, cnt), cnt, a)
    return cnt


def forward(d):
    # Choose the order from last to first, using small residual indegree.
    left = set(range(len(d[0])))
    order = []
    while left:
        x = min(left, key=lambda u: (len(left & d[1][u]), u))
        order.append(x)
        left.remove(x)
    pos = {v: i for i, v in enumerate(reversed(order))}
    a = digraph(len(pos), ((x, y) for x, row in enumerate(d[0]) for y in row if pos[x] < pos[y]))
    check(degrees(a)[-1] <= max(map(len, d[0])), "forward order")
    check(all(pos[x] > pos[y] for x, row in enumerate(d[0]) for y in row-a[0][x]), "feedback set")
    return a


def directed_join_reduction(d, X):
    Y = set(range(len(d[0])))-X
    edges = [(v, u) for v in X for u in d[0][v]]
    edges.extend((v, u) for v in Y for u in d[1][v])
    return digraph(len(d[0]), edges)


def examples():
    cnt = Counter()
    for j, (tag, d) in enumerate(cases()):
        if len(d[0]) > 7 or (tag == "random" and j >= 140):
            continue
        a = forward(d)
        seen = set()
        for k, f in maxima(d, rows(len(d[0]))):
            if k in seen:
                continue
            seen.add(k)
            cnt[tag] += 1
            parallel(d, f, laws(d, f, k, omega(d), 3, cnt), cnt, a)
    # Many more entering arcs than leaving arcs at a single vertex.
    hub = digraph(99, [(x, 0) for x in range(1, 99)]+[(x, (x+1) % 99) for x in range(99)])
    check(degrees(hub)[2:] == (2, 98), "unbounded indegree example")
    forward(hub)
    return cnt


def fork(i, m, n, arc):
    left = tuple(range(n+1))
    right = tuple(range(n+1, n+1+m))+left[m:]
    f = tuple(range(n+1))+(0,)+tuple(n+x if x <= i else x for x in range(1, m))
    edges = list(zip(left, left[1:]))+list(zip(right, right[1:]))
    # A single arc between recipients is permitted, also in the shared tail.
    if arc:
        edges.append((left[i], right[i]))
    if arc == 2:
        edges.append((right[i], left[i]))
    edges.extend((right[j], left[j]) for j in range(i+1, m))
    # Give each shared colour an unchanged vertex with arcs into both recipients.
    for j in range(i+1, m+1):
        v = len(f)
        f += (j,)
        edges.extend([(v, left[j-1]), (v, right[j-1])])
    d = digraph(len(f), edges)
    check(acyclic(d, f), "fork input")
    for p in (left, right):
        check(len({f[x] for x in p}) == len(p), "fork rainbow")
        check(all(unique(d[0], f, x)[f[y]] == y for x, y in zip(p, p[1:])), "fork arrows")
        shift(d, f, [p])
    check(set(left) & set(right) == set(left[m:]) and left[m:] == right[m:], "first meeting")
    check(all(f[x] == f[y] for x, y in zip(left[i+1:], right[i+1:])), "common suffix")
    check(set(f[x] for x in left[1:i+1]).isdisjoint(f[y] for y in right[1:i+1]), "prefixes")
    pair = (left[:m+1], right[:m+1])
    if arc == 2:
        return not acyclic(d, moved(f, pair))
    shift(d, f, pair, 1)
    return True


def deep():
    cnt = Counter()
    for n in range(1, 13):
        for m in range(1, n+1):
            for i in range(m):
                for a in (0, 1):
                    check(fork(i, m, n, a), "two paths")
                    cnt["mergers"] += 1
    for k, T, r in [(4, 3, 2), (9, 3, 7), (13, 4, 10)]:
        d = digraph(k+3, permutations(range(k+3), 2))
        f = (0,)*3+tuple(range(1, k+1))
        law = laws(d, f, k, k+3, T, cnt, r)
        if T == 4:
            check(any(len(p) == T+1 for p in law[0]), "depth four")
    return cnt


def layered():
    # Local test adapted from Wu and Peng. Only the required path
    # conditions are claimed for this input, not global maximality.
    k, w, r, T = 21, 9, 12, 3
    f = [0, 0]+list(range(1, k+1))
    edges = [(0, 1)]+[(h, x) for h in (0, 1) for x in range(2, k+2)]
    for start in (2, 9, 16):
        group = range(start, start+7)
        edges.extend(combinations(group, 2))
        for c in range(1, k+1):
            if c in {f[x] for x in group}:
                continue
            v = len(f)
            f.append(c)
            edges.extend((x, v) for x in group)
            for e in range(1, k+1):
                if e != c:
                    edges.append((v, len(f)))
                    f.append(e)
    # Add one asymmetric arc between terminal leaves.
    d = digraph(len(f), edges+[(y, x) for x, y in edges]+[(len(f)-1, len(f)-2)])
    check(acyclic(d, f) and all(digon(d, x, y) for x, y in combinations(range(w), 2)), "layered input")
    check(all(sum(y < x for y in a & b) < w for x, (a, b) in enumerate(zip(*d))), "layered clique")
    check(w < r <= 2*k-max(map(len, d[0]))-T, "layered parameters")
    cnt = Counter()
    law = laws(d, f, k, w, T, cnt, r)
    visits = [Counter() for _ in range(T+1)]
    for data in law.values():
        for path, mass in data.items():
            for j, x in enumerate(path):
                visits[j][x] += mass
    peaks = tuple(max(row.values()) for row in visits)
    check(peaks == (1, F(2, r), F(14, r*r), F(14, r**3)), "layered peaks")
    check(cnt["early"] and cnt["continued"], "both decisions")
    return cnt["extensions"], peaks


def forest():
    # Sum the moment exactly over every activation set of every fixed
    # conflict graph on at most five labels, for every subset of roots.
    den = 2048
    pairs = 0
    for n in range(1, 6):
        es = [(1 << x) | (1 << y) for x, y in combinations(range(n), 2)]
        masks = range(1 << n)
        sizes = [bin(m).count("1") for m in masks]
        weights = [(den-1)**(n-k) for k in sizes]
        for pattern in range(1 << len(es)):
            edges = [e for j, e in enumerate(es) if (pattern >> j) & 1]
            bad = []
            for s in masks:
                conflicted = 0
                for e in edges:
                    if e & s == e:
                        conflicted |= e
                bad.append(conflicted)
            for X in masks:
                numerator = sum(weights[s] << sizes[bad[s] & X] for s in masks)
                check(16*(numerator-den**n) <= sizes[X]*den**(n-1), "fixed graph moment")
                pairs += 1
    shapes = [1]
    for j in range(1, 65):
        shapes.append(sum(shapes[i]*shapes[j-i-1] for i in range(j)))
        check(shapes[-1] <= 4**j, "tree encoding")
    check(F(16, 512-8) == F(2, 63) < F(1, 16), "tree series")
    return pairs


def root4(n):
    r = isqrt(isqrt(n))
    return r + (r**4 < n)


def budget(n):
    return 128*(n-1).bit_length()*root4(n**3)


def branch_ok(n, w, k, t, r):
    return w < r <= 2*k-n+1-t


def load_ok(n, b, t):
    return 128*b+256*t*t*n <= b*b


def rate_ok(n, r, t):
    # Clear denominators and square both nonnegative sides.
    return (512*((t+1)**2*r+2*t*t*n))**2 <= r*r*n


def lemma_ok(n, b, t):
    # A sufficient integral comparison pB/64 >= (24T+4) ceil(log_2 N).
    return (64*(24*t+4)*(n-1).bit_length())**2*n <= b*b


def parameters():
    check(budget(1) == 0, "greedy base")
    check(512*6 < 4096, "constant for two directions")
    check(F(128, 256)+F(256, 4096*128**2) < 1, "load constants")
    check(F(1, 128)-F(1, 32) <= -F(1, 64), "upper tail")
    check(F(1, 8)-F(1, 16) >= F(1, 16), "moment tail and progress")
    check(F(24, 64) < 2 and 2**4 > 12, "lemma coefficient")
    total = active = 0
    for j in range(1, 221):
        for n in ((1 << j)-1, 1 << j, (1 << j)+1):
            if n == 1:
                continue
            L = (n-1).bit_length()
            b = budget(n)
            root = root4(n**3)
            check(1 << (L-1) < n <= 1 << L and (root-1)**4 < n**3 <= root**4, "ceilings")
            for w in sorted({1, 2, n//4, n//2, n-2*b-2, n-2*b-1, n-2*b, n-1, n}):
                if not 1 <= w <= n:
                    continue
                total += 1
                k = (n+w+1)//2+b
                check(k-b == n-(n-w)//2, "gap rounding")
                if k >= n:
                    continue
                active += 1
                r = w+b
                t = (r*L+b-1)//b
                check((t-1)*b < r*L <= t*b and (64*t)**4 <= n, "time scale")
                check(n > 256**4 and w+2*b < n and t <= b, "strict regime")
                check(branch_ok(n, w, k, t, r), "extension parameter")
                check(4096**2*t**4*n <= r*r and rate_ok(n, r, t), "conflict parameter")
                check(load_ok(n, b, t), "terminal parameter")
                check(8*(t+2) <= 24*t and lemma_ok(n, b, t), "dependency parameter")
                # Verify the incidence inequality after normalizing by n^t.
                check(4 <= n*n and 2*n <= n*n, "incidence graph")
    check(active > 1500, "nonvacuous parameter grid")
    for n in range(2, 25):
        for t in range(1, 16):
            check(1+2*(n-1)+sum(n**j for j in range(1, t+1)) <= n**(t+2),
                  "incidence ball")
            check((t+1)**2 <= 4*t*t, "short paths")
    for a in range(1, 200):
        for b in (16*a, 16*a+1, 98*a+1):
            check(F(4*a, b-2*a) <= F(2, 7), "transversal sum")
    for w in range(1, 13):
        for r in range(w+1, w+12):
            for t in range(1, 16):
                check(sum(F(w**(j-1), r**j) for j in range(1, t))*(r-w)
                      == 1-F(w, r)**(t-1), "truncated sum")
    return total, active


def core_ok(g, s, h, t, u, E):
    den = 100*(g+1)
    ell = s+t+u-h
    m = ell-E
    r = den*s-(den-2)*h
    return (0 <= m <= ell <= s and 0 <= r <= den*ell
            and 2*(r-den*m) <= 2*den*E-(den-4)*h
            and 10*((2*den-1)*(m+1)-r) > 9*den)


def cores():
    count = tight = 0
    for s in range(1, 65):
        for g in sorted({1, min(s, 2), max(1, s//2), max(1, s-1), s}):
            den = 100*(g+1)
            for h in range(s*den//(den-1)+1):
                for t in range(h+1):
                    for u in range(max(0, (h-2*t+1)//2), (h-t)//2+1):
                        check(0 <= h-t-2*u <= t, "matching")
                        check(core_ok(g, s, h, t, u, (g+1)//2), "incidences")
                        count += 1
                        tight += s+t+u-h == (g+1)//2
    check(tight > 0, "zero margin case")
    for g in (1, 2, 3, 4, 11, 100, 1024):
        eta = F(1, 100*(g+1))
        check(1-eta*F(99, 100) <= (1-eta*F(1, 2))*(1-eta*F(1, 3)), "low coverage")
        check(F(102, 100) <= 2*(1-eta*F(1, 3)), "high coverage")
        check((1-3*eta)*g-g+1-eta > F(9, 10), "strict incidence gap")
        for s in (g, 100*(g+1), 10000*(g+1)):
            h = s*100*(g+1)//(100*(g+1)-1)
            check(core_ok(g, s, h, h % 2, h//2, (g+1)//2), "large core")
    q, l, b, a, p = F(1, 2), F(1, 10), F(1, 4), 8, F(-1, 8)
    growth = F(1, 100)
    check(q+p > 0 and 1+p-q-growth > b and 2+q < 10, "witness scales")
    check(2*growth+p < 0 and 2*growth < l and growth+p+l < 0, "uniformity")
    check(10+2*p-2*growth > 0 and 3*growth < 10, "mean scales")
    check(1+b < 10+p and 1+a-(10+p) == F(-7, 8), "coverage scales")
    check(l+p < 0 and b+p > l and a > 1 and 10+l > 1, "entry scales")
    check(2*a > 11 and 5 < 10, "permutation scales")
    for j in range(10, 21):
        # K is a fortieth power, so the sampling scales here are integers
        # or rationals. The two choices of n test the floor endpoints.
        K = (2**j)**40
        for n in (K**10, (K+1)**10-1):
            g = 2**(40*j//100)
            E = (g+1)//2
            eta = F(1, 100*(g+1))
            eps = F((E-1)**2, 2*(n-E))
            check(g**1000 <= n and eps < eta, "small mean surplus")
            check(eps+E*eta*F(1, 4) <= F(1, 200), "trimmed charge")
            check(16*(eps*n+2*E*K) <= n-3*K, "full charge")
            check(2*(1-eta)*n > n-1+E and 10*K < (1-eta)*n, "shared vertex")
            check(n-3*K >= (1-eta*F(1, 8))*n, "second type")
            check(F(1, 50) <= (1-eta*F(1, 3))*F(1, 16), "sample charge")
            check((n-1)**2 <= (n-E)*(n-1+E), "degree spread")
            check(n+E-(K+E)//2+2*budget(100*(K+E)) <= n-K//4, "exterior saving")
            A = (n+K*K-1)//(K*K)
            L = 2**(4*j)
            bprime = 2**(5*j-1)
            check(bprime >= 16*(L+1024), "thinned lists")
            check(eta*L > 16*(E+1), "type II budget")
            check(8*E*L < 2**(5*j), "entry expectation")
            check(64*(E+1) < eta*2**(5*j), "greedy budget")
            check(36*(16*K*n+1) <= A*A and A >= 6*(2*K+1), "permutation lemma")
            M = n//(2**(5*j+1))
            check(16*(K+1)*A < 15*M and K*A < n and 2**(10*j) < A, "scarce estimates")
    for ell in range(45):
        for m in range(ell+1):
            for scarce in range(ell+1):
                for first in range(min(scarce, m)+1):
                    remain = scarce-first-min(m-first, scarce-first)
                    check(0 <= remain <= ell-m, "omission")
    return count, tight


def boards():
    swaps = 0
    for n in range(1, 5):
        # Rename the allowed permutation to the identity.
        off = list(permutations(range(n), 2))
        for mask in range(1 << len(off)):
            board = [{v} for v in range(n)]
            for j, (x, y) in enumerate(off):
                if mask >> j & 1:
                    board[x].add(y)
            for x in range(n):
                choices = [y for y in range(n) if x != y and x in board[y] and y in board[x]]
                check(len(choices) >= sum(x in row for row in board)-1-(n-len(board[x])), "swap count")
                images = set()
                for y in choices:
                    z = list(range(n))
                    z[x], z[y] = z[y], z[x]
                    check(all(c in board[u] and (u == c or u == x or c == x)
                              for u, c in enumerate(z)), "preservation")
                    images.add(tuple(z))
                    v = z.index(x)
                    z[x], z[v] = z[v], z[x]
                    check(z == list(range(n)), "swap inverse")
                    swaps += 1
                check(len(images) == len(choices), "injectivity")
    for masks in product(range(8), repeat=3):
        cap = 3-min(bin(b).count("1") for b in masks)
        if min(sum((b >> c) & 1 for b in masks) for c in range(3)) > cap:
            check(any(all(mask >> c & 1 for mask, c in zip(masks, perm))
                      for perm in permutations(range(3))), "Hall condition")
    return swaps


def topological(mask, arcs):
    while mask:
        removable = 0
        for v, out in enumerate(arcs):
            if mask >> v & 1 and not mask & out:
                removable |= 1 << v
        if not removable:
            return False
        mask ^= removable
    return True


def masks(d):
    return [sum(1 << y for y in row) for row in d[0]]


def can_colour(d, k):
    # Backtrack on the colour classes as bitmasks, up to palette symmetry.
    arcs = masks(d)
    def visit(x, classes):
        if x == len(arcs):
            return True
        bit = 1 << x
        for i, s in enumerate(classes):
            if topological(s | bit, arcs):
                nxt = classes[:i]+(s | bit,)+classes[i+1:]
                if visit(x+1, nxt):
                    return True
        return len(classes) < k and visit(x+1, classes+(bit,))
    return visit(0, ())


def batch_checks(d, low, chi, w, cnt):
    n = len(d[0])
    full = (1 << n)-1
    X = {v for v in range(n) if len(d[0][v]) <= low}
    new = directed_join_reduction(d, X)
    chi_new, w_new = subsets(new)
    check(max(map(len, new[0])) <= low and w_new <= 2*w and chi_new >= chi, "one-sided reduction")
    out = masks(d)
    dag = [topological(s, out) for s in range(full+1)]
    # For a single colour, examine all ways to split vertices into
    # old, new outgoing, new incoming. Everyone participates.
    for old, O, I in ((s, x, full ^ s ^ x) for s in range(full+1)
                      for x in range(full+1) if not s & x):
        if not dag[old] or not dag[O] or not dag[I]:
            continue
        if any((O >> v & 1 and out[v] & (I | old)) or (old >> v & 1 and out[v] & I)
               for v in range(n)):
            continue
        check(dag[full], "batch order")
        cnt["batches"] += 1


def shared_groups():
    accepted = 0
    # x, vi, vj in the proof are 0,1,2. vi and vj are nonadjacent.
    for bit_xi, bit_jx in product(range(2), repeat=2):
        edges = [(0, 1)]*bit_xi+[(2, 0)]*bit_jx
        check(acyclic(digraph(3, edges), (1, 1, 1)), "shared group")
        accepted += 1
    # Two bidirected cliques with one shared vertex and private exceptions.
    for n in (3, 7, 16):
        a = list(range(n))
        b = list(range(n, 2*n))
        x = 2*n
        edges = list(permutations(a, 2))+list(permutations(b, 2))
        edges.extend((x, v) for v in a)
        edges.extend((v, x) for v in b)
        edges.extend([(a[0], x), (x, b[0]), (a[1], b[1])])
        d = digraph(x+1, edges)
        good = 0
        for u, v in product(a, b):
            if x in d[0][u] or x in d[1][v] or v in d[0][u] | d[1][u]:
                continue
            check(acyclic(d, tuple(int(i in (u, v, x)) for i in range(x+1))), "chosen group")
            good += 1
        check(good == (n-1)**2-1, "available triples")
        accepted += good
    return accepted


def geometric_checks():
    # The intersection of x+1/2 with the positive root satisfies
    # 2*x^2+3*x-1=0. Represent a+b*sqrt(17) by (a,b).
    def mul(u, v):
        a, b = u
        c, d = v
        return a*c+17*b*d, a*d+b*c
    x = (F(-3, 4), F(1, 4))
    slope = (F(9, 16), F(-1, 16))
    xx = mul(x, x)
    check(2*xx[0]+3*x[0] == 1 and 2*xx[1]+3*x[1] == 0, "intersection")
    check(mul(slope, (1-x[0], -x[1])) == (F(1, 2)-x[0], -x[1]), "chord slope")
    check((9-16*F(3, 10))**2 > 17 and 9-16*F(3, 10) > 0, "three tenths")
    count = 0
    for n in range(2, 161):
        for w in range(1, n):
            g = n-w
            check(n-(g+1)//2 == (n+w)//2, "strong rounding")
            check((2*n+w)**2 <= w*w+8*n*n, "midpoint versus root")
            for h in range((n+w)//2+1, n+1):
                M = 1+(n-1)**2//(h-1)
                check(g <= M-w <= 2*g, "actual gap")
                check(M*h <= n*n+h and (n-h)**2 <= h*(h-1), "degree conversion")
                check((h*(h-1)+(n-1)**2*h-n*n*(h-1)) == (n-h)**2,
                      "rational identity")
                count += 1
    return count


def negative_controls():
    rejected = []

    def reject(condition, label):
        check(not condition, "invalid instance accepted by "+label)
        rejected.append(label)

    reject(not fork(2, 5, 8, 2), "first pair digon")
    reject(acyclic(digraph(3, [(0, 1), (2, 0), (1, 2)]), (1, 1, 1)), "shared group cross arc")
    reject(can_colour(split_copies(2, 2, 4), 3), "local degree bound on 16 vertices")
    # Without the outgoing-to-incoming restriction the old block can close a cycle.
    reject(acyclic(digraph(3, [(0, 2), (2, 1), (1, 0)]), (1, 1, 1)), "batch direction")
    d = digraph(3, [(0, 1), (0, 2)])
    reject(1 in unique(d[0], (0, 1, 1), 0), "two out-neighbours")
    # Three disjoint shifts. Rejecting only digons would retain all three.
    d = digraph(6, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5)])
    f = (0, 0, 0, 1, 1, 1)
    paths = [(i, i+3) for i in range(3)]
    a = forward(d)
    for x, y in paths:
        check(unique(d[0], f, x) == {1: y}, "triangle input")
    for pair in combinations(paths, 2):
        shift(d, f, pair)
    reject(acyclic(d, moved(f, paths)), "new triangle")
    reject(all(compatible(a, f, x, y) for x, y in combinations(paths, 2)), "forward cycle arc")
    reject(compatible(a, f, paths[0], paths[0]), "path intersection")
    # A maximum partial colouring with preferred sides out and in.
    d = digraph(5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 0), (1, 3), (3, 1), (1, 4)])
    f = (0, 0, 1, 1, 1)
    check((1, f) in list(maxima(d, rows(5))), "mixed maximum")
    check(degrees(d) == (2, 6, 2, 3) and degrees(cycle_blowup((1, 2, 3))) == (3, 12, 4, 4),
          "incomparable parameters")
    check(len(d[0][0]) == len(d[1][0]) and len(d[1][1]) < len(d[0][1]), "side choices")
    check(unique(d[0], f, 0) == unique(d[1], f, 1) == {1: 3} and not digon(d, 0, 1),
          "mixed pair")
    shift(d, f, [(0, 3)])
    shift(d, f, [(1, 3)])
    reject(acyclic(d, moved(f, [(0, 3), (1, 3)])), "mixed double shift")
    reject(branch_ok(100, 20, 66, 4, 30), "extension budget")
    reject(load_ok(10000, 200, 20), "endpoint budget")
    reject(rate_ok(100, 30, 4), "conflict rate")
    reject(lemma_ok(2**64, 2**32, 10), "local lemma exponent")
    reject(core_ok(6, 6, 6, 0, 3, 4), "negative spare colours")
    reject(core_ok(6, 6, 0, 0, 0, 4), "heavy incidence margin")
    check(len(set(rejected)) == len(rejected) == 15, "control count")
    return len(rejected)


def audit():
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    ban = {"exec", "eval", "compile", "float", "complex", "__import__", "import_module"}
    permitted = {"ast", "pathlib", "fractions", "collections", "math", "itertools"}
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Try, ast.Div)), "syntax audit")
        if isinstance(node, ast.Name):
            check(node.id not in ban, "forbidden name")
        if isinstance(node, ast.Attribute):
            check(node.attr not in ban, "forbidden attribute")
        if isinstance(node, ast.Constant):
            check(type(node.value).__name__ not in {"float", "complex"}, "nonexact literal")
        if isinstance(node, ast.Import):
            check(all(x.name in permitted for x in node.names), "module")
        if isinstance(node, ast.ImportFrom):
            check(node.level == 0 and node.module in permitted, "module source")


def main():
    audit()
    print("AST 0/0/0/0 (dynamic calls, assertions, exception handlers, inexact arithmetic)")
    sizes = degree_test()
    print("degree screen before split examples", sorted(sizes.items()), "separate split examples", 4)
    print("semantic negative controls rejected", negative_controls())
    stats = sweep()
    check(stats["digraphs"] == 4165 and stats["states"] == 8411, "exhaustive coverage")
    print("exhaustive sweep", sorted(stats.items()))
    print("additional path cases", sorted(examples().items()))
    print("shared group assignments", shared_groups())
    print("paired shifts and deeper laws", sorted(deep().items()))
    count, loads = layered()
    print("layered paths", count, "peak masses", " ".join(map(str, loads)))
    print("conflict moments", forest())
    print("parameter pairs and active pairs", *parameters())
    print("core tuples and zero margins", *cores())
    print("permutation swaps", boards())
    print("geometric parameter triples", geometric_checks())
    print("PASS")


if __name__ == "__main__":
    main()
