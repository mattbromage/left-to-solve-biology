"""Minimum total integer edge weight for strict Bd reduction."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm
import json

def canonical(a):
    # Choose an ordering one vertex at a time. Remaining cells encode
    # degrees and adjacencies to the already ordered vertices.
    n = len(a)
    def split(cells, values):
        result = []
        for cell in cells:
            groups = {}
            for i in cell:
                groups.setdefault(values[i], []).append(i)
            result.extend(groups[v] for v in sorted(groups))
        return result

    def visit(order, cells):
        if not cells:
            return tuple(tuple(a[i][j] for j in order) for i in order)
        seen = []
        best = None
        for i in cells[0]:
            if any(all(a[i][k] == a[j][k] for k in range(n) if k not in (i,j))
                   for j in seen):
                continue
            seen.append(i)
            remaining = [[j for j in cells[0] if j != i]] + cells[1:]
            t = visit(order+[i], split(remaining, a[i]))
            if best is None or t < best:
                best = t
        return best
    return visit([], split([range(n)], list(map(sum,a))))

def grow(graphs):
    out = set()
    for g in graphs:
        n = len(g)
        for i,j in combinations(range(n+1),2):
            a = [list(row) for row in g]
            if j == n:
                for row in a:
                    row.append(0)
                a.append([0]*(n+1))
            a[i][j] += 1
            a[j][i] += 1
            out.add(canonical(a))
    return out

def solve(rows, determinant=False):
    # Fraction-free elimination, then exact back substitution.
    n = len(rows)
    prev = 1
    for k in range(n):
        row = rows[k]
        assert row[k] > 0
        for i in range(k+1,n):
            r = rows[i]
            v = r[k]
            for j in range(k+1,n+1):
                num = row[k]*r[j]-v*row[j]
                r[j], rem = divmod(num, prev)
                assert rem == 0
        prev = row[k]
    ans = [0]*n
    for i in reversed(range(n)):
        row = rows[i]
        ans[i] = (F(row[-1])-sum(row[j]*ans[j] for j in range(i+1,n) if row[j]))/row[i]
    return (ans, prev) if determinant else ans

def tangent(g):
    n = len(g)
    deg = list(map(sum,g))
    scale = lcm(*deg)
    inv = [scale//d for d in deg]
    pairs = list(combinations(range(n),2))
    index = {pair:i for i,pair in enumerate(pairs)}
    rows = []
    for h,(i,j) in enumerate(pairs):
        row = [0]*len(pairs)+[scale]
        for target,other in ((i,j),(j,i)):
            for parent,w in enumerate(g[target]):
                if not w:
                    continue
                rate = w*inv[parent]
                row[h] += rate
                if parent != other:
                    row[index[tuple(sorted((parent,other)))]] -= rate
        rows.append(row)
    times = solve(rows)
    score = sum(g[i][j]*inv[i]*inv[j]*t for (i,j),t in zip(pairs,times))
    return 4*score == (n-1)*sum(inv)*scale

def census():
    layer = {((0,),)}
    for total in range(1,11):
        layer = grow(layer)
        regular = 0
        hits = []
        for g in sorted(layer):
            if len(set(map(sum,g))) == 1:
                regular += 1
            elif tangent(g):
                hits.append(g)
        expected = [1,2,5,12,33,103,333,1183,4442,17576]
        assert len(layer) == expected[total-1]
        targets = {7: [triangle], 10: [diamond, five]}
        assert hits == targets.get(total, [])
        print(total, len(layer), regular, hits, flush=True)

def fixation(g, r, determinant=False):
    n = len(g)
    deg = list(map(sum,g))
    scale = lcm(*deg)
    full = 2**n-1
    rows = []
    for x in range(1, full):
        row = [0]*full
        for i, edges in enumerate(g):
            mutant = (x >> i) & 1
            for j,w in enumerate(edges):
                if not w or mutant == ((x >> j) & 1):
                    continue
                y = x ^ (1 << j)
                rate = w*(scale//deg[i])*(r if mutant else 1)
                row[x-1] += rate
                if y == full:
                    row[-1] += rate
                elif y:
                    row[y-1] -= rate
        rows.append(row)
    u, det = solve(rows, True)
    prob = sum(u[(1<<i)-1] for i in range(n))/n
    return (prob, det) if determinant else prob

diamond = ((0,0,1,1),(0,0,1,1),(1,1,0,6),(1,1,6,0))
triangle = ((0,1,3),(1,0,3),(3,3,0))
five = ((0,0,1,1,1),(0,0,1,1,1),(1,1,0,0,2),(1,1,0,0,2),(1,1,2,2,0))

def interpolate(values):
    # Newton forward expansion at r=1, with exact binomial polynomials.
    out = [F(0)]*len(values)
    basis = [F(1)]
    while values:
        for i,c in enumerate(basis):
            out[i] += values[0]*c
        k = len(basis)
        basis = [u/k-v for u,v in zip([F(0)]+basis,basis+[F(0)])]
        values = [b-a for a,b in zip(values,values[1:])]
    assert all(x.denominator == 1 for x in out)
    return list(map(int,out))

def certify(g):
    n = len(g)
    degree = 2**n-2
    nums, dens = [], []
    for r in range(1,degree+2):
        prob, det = fixation(g,r,True)
        nums.append(prob*n*det)
        dens.append(n*det)
    a,b = interpolate(nums),interpolate(dens)
    scale = gcd(*a,*b)
    a,b = ([z//scale for z in v] for v in (a,b))
    assert all(c > 0 for c in b)
    print('Graph',g)
    print('A',a)
    print('B',b)
    gap = [0]*(degree+n)
    for i in range(degree+1):
        gap[i+n-1] += b[i]
        for j in range(n):
            gap[i+j] -= a[i]
    for _ in range(2):
        for i in range(1,len(gap)):
            gap[i] += gap[i-1]
        assert gap.pop()==0
    print('gap over squared factor',gap)

    assert min(gap)>=0 and max(gap)>0
    for r in (degree+3, degree+7):
        assert F(sum(c*r**i for i,c in enumerate(a)),
                 sum(c*r**i for i,c in enumerate(b))) == fixation(g,r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This certificate requires assertions")
    assert fixation(triangle,2) == F(4,7)
    certify(diamond)
    certify(five)
    census()
    print(json.dumps({"interval":["1","1"]}))
