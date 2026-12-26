"""Rank four, exact arithmetic. A stored matrix B gives q(x) = x^t B x / 2.

An integral even diagonal after doubling the reference is convenient.
Products proposed for an unknown competitor become integral only after
the length comparison. All vector lists identify the two signs.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt


def require(ok, *info):
    if not ok:
        raise ValueError(info)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def image(b, x):
    return tuple(dot(r, x) for r in b)


def det(b):
    if len(b) == 1:
        return b[0][0]
    if len(b) == 2:
        return b[0][0]*b[1][1] - b[0][1]*b[1][0]
    return sum((-1)**j * a * det(tuple(r[:j]+r[j+1:] for r in b[1:]))
               for j, a in enumerate(b[0]) if a)


def adj(b):
    n = len(b)
    return tuple(tuple((-1)**(i+j) * det(tuple(r[:i]+r[i+1:]
                       for r in b[:j]+b[j+1:])) for j in range(n))
                 for i in range(n))


def scaled(b, k):
    return tuple(tuple(k * a for a in r) for r in b)


def pull(b, cols):
    return tuple(tuple(dot(x, image(b, y)) for y in cols) for x in cols)


def height(b):
    return max(row[i] for i, row in enumerate(b)) // 2


def check(b):
    require(len(b) == 4 and tuple(zip(*b)) == b)
    for i, row in enumerate(b, 1):
        require(len(row) == 4 and all(type(a) is int for a in row))
        require(row[i-1] % 2 == 0 and det(tuple(x[:i] for x in b[:i])) > 0)


def pivots(b):
    """Tail matrices after minimizing over the first i real variables.

    Each is multiplied by the leading principal minor of size i.
    """
    d = 1
    tables = []
    while b:
        a = b[0][0]
        if a <= 0:
            return None
        tables.append((d, b))
        b = tuple(tuple((a*y - r[0]*x) // d for y, x in zip(r[1:], b[0][1:]))
                  for r in b[1:])
        d = a
    return tables


def vectors(b, cap, last=False):
    """Nonzero vectors through cap. If last, the last coordinate is positive."""
    require(type(cap) is int and cap >= 0, 'integer cutoff')
    table = pivots(b)
    require(table is not None)
    n = len(table)

    def visit(i, u, h):
        # h is the tail form from table[i+1] evaluated at u
        d, tail = table[i]
        a, *off = tail[0]
        shift = dot(off, u)
        # a times the extended tail form is (a*x + shift)^2 + d*h
        slack = d * (2*cap*a - h)
        if slack < 0:
            return
        rad = isqrt(slack)
        low = -((rad + shift)//a)
        high = (rad - shift)//a
        if not any(u):
            low = 1 if last or not i else 0
        for x in range(low, high+1):
            score = ((a*x + shift)**2 + d*h)//a
            if i:
                yield from visit(i-1, (x,)+u, score)
            else:
                yield score // 2, (x,)+u

    yield from visit(n-1, (), 0)


def frequencies(b, cap):
    return Counter(q for q, x in vectors(b, cap))


def isometry(b, candidate):
    """Return columns satisfying U^t b U = candidate, or None after exhaustion."""
    if det(b) != det(candidate):
        return None
    if b == candidate:
        return tuple(tuple(int(i == j) for i in range(len(b))) for j in range(len(b)))
    norms = [r[i]//2 for i, r in enumerate(candidate)]
    by_size = defaultdict(list)
    for q, x in vectors(b, max(norms)):
        if q in norms:
            by_size[q].append((x, image(b, x)))
    order = sorted(range(len(b)), key=lambda i: len(by_size[norms[i]]))
    chosen = {}

    def walk(k):
        if k == len(b):
            cols = tuple(chosen[i] for i in range(len(b)))
            require(abs(det(cols)) == 1 and pull(b, cols) == candidate)
            return cols
        i = order[k]
        for x, y in by_size[norms[i]]:
            for s in ((1,-1) if k else (1,)):
                if all(dot(prev, y) == s*candidate[i][j] for j, prev in chosen.items()):
                    chosen[i] = tuple(s*a for a in x)
                    result = walk(k+1)
                    if result:
                        return result
                    del chosen[i]
        return None

    return walk(0)


def test_group(refs):
    for b in refs:
        check(b)
    require(len(set(det(b) for b in refs)) == 1, "volumes")
    for b, c in combinations(refs, 2):
        require(isometry(b, c) is None, "equivalent members", b, c)


class Longer(Exception):
    """These observations alone have not certified uniqueness."""


def extensions(b, spare, d, cap, counters):
    """Complete one row using the unused counts through cap."""
    n = len(b)
    left = spare.copy()
    left[d] -= 1

    def fits(mid, k):
        low, high = mid-abs(k), mid+abs(k)
        return low >= d and (low > cap or left[low] >= 1+(not k)) and (
            high > cap or left[high] > 0)

    # The sign of the first nonzero product fixes the new axis orientation.
    values = sorted(left)
    axes = [r[i]//2 for i, r in enumerate(b)]
    domains = []
    for q in axes:
        mid = q+d
        if mid > cap:
            raise Longer(mid)
        vals = [mid-v for v in values if d <= v <= mid and fits(mid, mid-v)]
        domains.append(vals + [(-x) for x in vals if x])

    # Compatibility on w +/- (e_i +/- e_j), tested before the ellipsoid.
    limits = [[(d+axes[i]+axes[j]+b[i][j], d+axes[i]+axes[j]-b[i][j])
               for j in range(i)] for i in range(n)]
    def prefixes(v):
        i = len(v)
        if i == n:
            yield v
            return
        for x in domains[i]:
            if x < 0 and not any(v):
                continue
            for y, (s, t) in zip(v, limits[i]):
                if not fits(s, x+y) or not fits(t, x-y):
                    break
            else:
                yield from prefixes(v+(x,))

    for row in prefixes(()):
        counters[0] += 1
        a = tuple(v+(t,) for v, t in zip(b, row)) + (row+(2*d,),)
        if pivots(a) is None:
            continue
        counters[1] += 1
        rest = spare.copy()
        for q, x in vectors(a, cap, True):
            if q < d or rest[q] == 0:
                break
            rest[q] -= 1
        else:
            yield a, +rest


def recover(refs, cap):
    """All ranks, no promise that the competitor has integral entries."""
    target = frequencies(refs[0], cap)
    require(all(frequencies(b, cap) == target for b in refs[1:]), "different lists")
    require(target and min(target) > 0)
    q0 = min(target)
    dim = len(refs[0])
    require(dim in (3, 4) and (dim < 4 or target[q0] < 12))
    states = [((), target)]
    stage = []
    for size in range(1, dim+1):
        next_states = []
        counters = [0, 0]
        for b, spare in states:
            if not spare:
                raise Longer(2*cap)
            d = min(spare)
            for a, rest in extensions(b, spare, d, cap, counters):
                if size < dim or not rest:
                    next_states.append((a, rest))
        require(next_states, "all branches disappeared", size, refs[0])
        stage.append([*counters, len(next_states)])
        states = next_states

    maps = []
    for a, _ in states:
        for j, g in enumerate(refs):
            cols = isometry(g, a)
            if cols:
                maps.append((a, j, cols))
                break
        else:
            raise Longer(2*cap)
    require(set(j for _, j, _ in maps) == set(range(len(refs))))
    return dict(bound=cap, entries=2*sum(target.values())+1, levels=stage, leaves=maps)
