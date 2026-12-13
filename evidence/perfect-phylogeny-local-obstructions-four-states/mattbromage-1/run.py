# SPDX-License-Identifier: Apache-2.0
"""Modified by @mattbromage with Codex (gpt-6) from @matthew-walters PR 364.
Larger instance, explicit topology enumeration and exhaustive one-cell repair census.
Spine construction adapted from flevmas-1 (#113) and woud420-1 (#317).
"""

import json
from collections import Counter, deque

P = 38


def instance(p):
    m = 2 * p + 1
    n = 3 * m
    a, b, c = (list(range(r, n, 3)) for r in range(3))
    # Spine elements are leaves or two-leaf subtrees.
    A, B = [a[0], b[0]], [b[0]]
    for j in range(m - 1):
        A.extend([(c[j], a[j + 1]), b[j + 1]])
        B.extend([b[j + 1], (a[j], c[j])])
    A.append(c[-1])
    B.extend([a[-1], c[-1]])
    cols, trees = [], []

    def add(link, left, right, spine):
        parts = [link, left, right]
        assert all(len(s) >= 2 for s in parts)
        col = [0] * n
        for label, block in enumerate(parts, 1):
            for t in block:
                assert col[t] == 0
                col[t] = label
        gaps = [i for i, v in enumerate(col) if not v]
        assert len(gaps) == 3
        for label, t in enumerate(gaps, 4):
            col[t] = label
        cols.append(col)
        trees.append(parents(spine, n))

    low = set(range(a[p]))
    high = set(range(a[p + 1], n))
    # The second cut leaves b[p] on the left, c[p] on the right.
    lo, hi = low | {b[p]}, high | {c[p]}
    start = {a[0], b[0]}
    add(start, low - start, high, B)
    for j in range(m - 1):
        pre, post = A[: 2 * j + 2], B[2 * j + 3 :]
        left = set(range(c[j - 1])) if j else set()
        right = set(range(b[j + 1], n))
        if j == 0:
            left, right = right & lo, right & hi
        add({a[j], c[j]}, left, right, pre + [b[j + 1], c[j]] + post)

        left = set(range(a[j])) | {b[j], b[j + 1]}
        right = set(range(a[j + 2], n)) - {b[j + 2]} if j + 2 < m else set()
        if j == m - 2:
            left, right = left & lo, left & hi
        add({c[j], a[j + 1]}, left, right, pre + [c[j], b[j + 1]] + post)
    end = {a[-1], c[-1]}
    add(end, low, high - end, A)
    assert len(cols) == 2 * m
    assert len({frozenset(blocks(col)) for col in cols}) == len(cols)
    assert len(set(zip(*cols))) == n
    return cols, trees


def parents(spine, n):
    par = [-1] * n

    def join(i, j):
        assert i != j and par[i] == par[j] == -1
        par[i] = par[j] = len(par)
        par.append(-1)
        return len(par) - 1

    root = None
    for item in spine:
        u = item if isinstance(item, int) else join(*item)
        root = u if root is None else join(root, u)
    assert root == 2 * n - 2 and par[-1] == -1
    assert all(i < j <= root for i, j in enumerate(par[:-1]))
    assert Counter(par[:-1]) == Counter({i: 2 for i in range(n, len(par))})
    return par


def extend(par, col, hole=None):
    # Mark every edge with the states represented on both sides.
    n = len(col)
    lab = col.copy() + [0] * (n - 1)
    if hole is not None:
        lab[hole] = 0
    masks = [(1 << x) if x else 0 for x in lab]
    for i, j in enumerate(par[:-1]):
        masks[j] |= masks[i]
    outside = [0] * len(par)
    child = [[] for _ in par]
    for i, j in enumerate(par[:-1]):
        child[j].append(i)
    for j in range(len(par) - 1, n - 1, -1):
        u, v = child[j]
        outside[u] = outside[j] | masks[v]
        outside[v] = outside[j] | masks[u]
    for i, j in enumerate(par[:-1]):
        crossing = masks[i] & outside[i]
        if crossing:
            assert crossing.bit_count() == 1
            s = crossing.bit_length() - 1
            assert lab[i] in (0, s) and lab[j] in (0, s)
            lab[i] = lab[j] = s
    # Grow the disjoint state hulls into all remaining vertices.
    queue = deque(i for i, x in enumerate(lab) if x)
    while queue:
        i = queue.popleft()
        for j in child[i] + [par[i]]:
            if j >= 0 and not lab[j]:
                lab[j] = lab[i]
                queue.append(j)
    # Check each induced forest with edge and vertex counts.
    assert all(lab[i] == x or i == hole for i, x in enumerate(col))
    assert set(lab) == set(range(1, 7))
    edges = Counter(lab[i] for i, j in enumerate(par[:-1]) if lab[i] == lab[j])
    assert all(edges[x] + 1 == k for x, k in Counter(lab).items())
    if hole is not None:
        assert lab[hole] != col[hole]
    return lab


def blocks(col):
    sets = [0] * 7
    for i, s in enumerate(col):
        sets[s] |= 1 << i
    return tuple(s for s in sets if s.bit_count() >= 2)


def displays(cols):
    """Generate binary unrooted leaf trees. Orient every split away from leaf 0."""
    full = (1 << len(cols[0])) - 1
    parts = [blocks(c) for c in cols]
    stack = [(1, 0)]
    allowed = []
    while stack:
        l, r = stack.pop()
        while not l & r:
            before = l | r
            for row in parts:
                for x in row:
                    if x & l and x & r:
                        for y in row:
                            if y != x:
                                if y & l:
                                    l |= y
                                if y & r:
                                    r |= y
                        break
                if l & r:
                    break
            if before == l | r and not l & r:
                free = full ^ before
                if free:
                    bit = free & -free
                    stack.extend(((l | bit, r), (l, r | bit)))
                elif r:
                    allowed.append(r)
                break
    assert len(set(allowed)) == len(allowed)
    return topologies(allowed, full)


def topologies(allowed, full):
    # Each split is represented by its side not containing leaf 0.
    partial = {}
    for x in sorted(allowed, key=int.bit_count):
        b = x & -x
        if b == x:
            partial[x] = [()]
            continue
        combinations = []
        for y, first in partial.items():
            if y & b and y & x == y:
                for right in partial.get(x ^ y, ()):
                    combinations.extend(left + right + (x,) for left in first)
        if combinations:
            partial[x] = combinations
    yield from partial.get(full ^ 1, ())


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def edits(col, splits):
    """All one-entry substitutions compatible with this binary tree."""
    classes = [0] * 7
    for i, label in enumerate(col):
        classes[label] |= 1 << i
    possible = (1 << len(col)) - 1
    # A bad edge has at least two states on both sides. A repair must
    # eliminate a crossing by removing its only occurrence on one side.
    for x in splits:
        crossed = [s for s in classes if x & s and s & ~x]
        if len(crossed) > 2:
            return
        if len(crossed) == 2:
            removable = 0
            for s in crossed:
                for piece in (s & x, s & ~x):
                    if piece.bit_count() == 1:
                        removable |= piece
            possible &= removable
            if not possible:
                return
    for i in bits(possible):
        for label in range(1, 7):
            if label == col[i]:
                continue
            changed = classes.copy()
            changed[col[i]] ^= 1 << i
            changed[label] |= 1 << i
            if all(sum(bool(s & x and s & ~x) for s in changed) <= 1
                   for x in splits):
                yield i, label


def certify():
    if not __debug__:
        raise RuntimeError("Requires assertions")
    cols, trees = instance(P)
    n, k = len(cols[0]), len(cols)
    assert (n, k) == (231, 154)
    assert not any(displays(cols))
    words, labels, counts, repairs = {}, [], [], []
    for j, tree in enumerate(trees):
        row = []
        for i, col in enumerate(cols):
            if i == j:
                continue
            internal = ''.join(map(str, extend(tree, col)[n:]))
            row.append(words.setdefault(internal, len(words)))
        labels.append(row)
        counts.append(0)
        fixes = Counter()
        for splits in displays(cols[:j] + cols[j+1:]):
            assert len(splits) == n-2
            counts[-1] += 1
            fixes.update(edits(cols[j], splits))
        assert counts[-1] and fixes
        repairs.append(sorted([i, label, multiplicity]
                              for (i, label), multiplicity in fixes.items()))
    cells = Counter(i for group in repairs for i in {x[0] for x in group})
    assert cells == Counter({i: 2 for i in range(n)})
    assert Counter(counts) == {1: 2, 3: 4, 5: 4, 11: 144}
    assert Counter(len({i for i, _, _ in group}) for group in repairs) == {2: 2, 3: 150, 4: 2}
    assert Counter(m for group in repairs for _, _, m in group) == {1: 160, 3: 168, 5: 160, 11: 576}
    print('deletion counts', sorted(Counter(counts).items()))
    print('cells', sum(cells.values()), 'substitutions', sum(map(len, repairs)),
          'row distribution', sorted(Counter(cells.values()).items()))
    data = dict(matrix=list(zip(*cols)), parents=trees, words=list(words),
                labels=labels, counts=counts, repairs=repairs)
    certificate = json.dumps(data, separators=(',', ':'))
    assert len(certificate) < 999000
    print(certificate)
    print(json.dumps({'interval': [str(k), str(k)]}))


if __name__ == '__main__':
    certify()
