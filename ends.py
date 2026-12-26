"""Exact calculations in the two ternary sections.

g is a Gram matrix, x is twice the column of inner products with the last vector.
Along the half-space where that vector is shortest in its coset we compare
g[v] + x.v with the desired offsets. Everything here is independent of d.
"""
import argparse
from collections import defaultdict
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lattice import (require, dot, image, adj, det, scaled, vectors, extensions,
                     frequencies, isometry)
from coordinates import A, B, XA, XB, check_coordinates

P = (A, 72, XA, F(7), (4,8,16,20,24,28,32,32))
D = (B, 132, XB, F(27,2), (4,16,28,36,40,52,52))
E = ((1,0,0), (0,1,0), (0,0,1))


def negative(x):
    return tuple(-v for v in x)


def projective(x):
    return max(x, negative(x))


def cost(adjg, x, denominator):
    return F(dot(x, image(adjg, x)), denominator)


def solve(m, y):
    return tuple(F(k, det(m)) for k in image(adj(m), y))


def line(u, v, m, n):
    # x has x.u = m and x.v = n. Use one coordinate as the parameter.
    e = next(e for e in E if det((u,v,e)))
    h = (u,v,e)
    return solve(h,(m,n,0)), solve(h,(0,0,1))


def at(p, t, v):
    return tuple(a+t*b for a, b in zip(p, v))


def count_roots(poly, left, right):
    a, b, c = poly
    require(a > 0)
    mid = -b/(2*a)
    grid = sorted({left,right} | ({mid} if left < mid < right else set()))
    v = [(a*t+b)*t+c for t in grid]
    return v.count(0) + sum(y*z < 0 for y,z in zip(v,v[1:]))


def section(g, ceiling):
    truncated = scaled(g,2)
    levels = [((), frequencies(truncated,ceiling))]
    audit = []
    for k in range(3):
        count = [0, 0]
        require(all(spare for _,spare in levels))
        levels = [(h,rest) for b,spare in levels
                  for h,rest in extensions(b,spare,min(spare),ceiling,count)]
        audit.append([*count,len(levels)])
    # Do not assume that the rival's fourth direction starts after the cutoff.
    require(levels and all(not spare and isometry(truncated,h)
                           for h,spare in levels))
    # For the first three minima the three shortest basis rows are unique up to sign.
    shells = defaultdict(list)
    for q, v in vectors(truncated,ceiling):
        shells[q].append(v)
    require(all(shells[g[i][i]] == [e] for i,e in enumerate(E)))
    require(all(x != 0 for row in g for x in row))
    return audit


def candidates(g, cut):
    # 4*trace(g)/4 + 2*cut bounds all possible translating vectors
    sizes = {}
    cosets = defaultdict(list)
    cap = sum(g[i][i] for i in range(3)) + 2*cut
    for q, v in vectors(scaled(g,2),cap):
        sizes[v] = sizes[negative(v)] = q
        cosets[tuple(a % 2 for a in v)].append((q,v))
    first = []
    for key, pairs in cosets.items():
        if not any(key):
            continue
        pairs.sort()
        if len(pairs) == 1 or pairs[0][0] < pairs[1][0]:
            first.append(projective(pairs[0][1]))
    return sizes, sorted(first)


def lines(sizes, first, a, b):
    # After 0, a and b, with a unique and b possibly repeated.
    for u,v,w in product(first,first,(1,-1)):
        if u == v:
            continue
        v = tuple(w*i for i in v)
        p, r = line(u,v,a-sizes[u],b-sizes[v])
        forms = [(sizes[z]+dot(z,p),dot(z,r))
                 for z in sizes if z != u and z != v]
        if any(y < b and k == 0 for y,k in forms):
            continue
        lo = max((b-y)/k for y,k in forms if k > 0)
        hi = min((b-y)/k for y,k in forms if k < 0)
        if lo <= hi:
            yield p,r,lo,hi,forms,u,v


def validate_examples(g, radii, refs, goals, sizes):
    # The first two basis directions for the volume-preserving arc.
    v = (0,1,0) if g == A else (-1,0,0)
    w = (-1,0,0) if g == A else (-1,1,0)
    x = refs[0]
    tangent = (-3,0,1) if g == A else (0,3,-4)
    require(dot(v,tangent)==0 and dot(w,tangent)>0)
    grad = image(adj(g), x)
    require(dot(grad,tangent)==0 and any(grad[i] for i,k in enumerate(v) if not k))
    require(sorted((m+dot(x,u),u) for u,m in sizes.items())[:2]==
            [(goals[0],v),(goals[1],w)])
    # Without volume an unconstrained third entry leaves an open interval.
    x0 = (-2,-20,0) if g == A else (6,-36,0)
    cutoff = 24 if g == A else 36
    require(radii(x0)<F(sum(g[i][i] for i in range(3)),4))
    short = sorted((m+dot(x0,u),u) for u,m in sizes.items()
                   if m+dot(x0,u)<=cutoff)
    require([a for a,_ in short]==[a for a in goals if a<cutoff])
    require(all(u[2]==0 for _,u in short))
    # Fixed-volume nonreference witness. A linear bound on an interval
    # follows by testing its two endpoints.
    left, right = (18,22) if g == A else (42,46)
    base = 42 if g == A else 82
    h = 7 if g == A else F(27,2)
    require(radii(x0[:2]+(left,))<h<radii(x0[:2]+(right,)))
    # Check the printed primitive quadratic as an identity, including its sign.
    a,b,c,m = (11,-68,-3508,1728) if g == A else (1,-20,-1068,288)
    for z in (-1,0,1):
        require(m*(radii(x0[:2]+(z,))-h) == a*z*z+b*z+c)
    factor, radicand = (48,69) if g == A else (8,73)
    require(b*b - 4*a*c == factor**2 * radicand)
    for z in (left,right):
        x1 = x0[:2]+(z,)
        other = [(m+dot(x1,u),u) for u,m in sizes.items()
                 if all(u!=v for _,v in short)]
        require(all(y>=base-z for y,u in other))
        require((base-z,(0,0,-1)) in other)


def study(spec):
    g,limit,refs,radius,goals = spec
    ternary = section(g,limit)
    sizes, first = candidates(g,goals[-1])
    co = adj(g)
    dn = 4*det(g)
    bound = F(sum(g[i][i] for i in range(3)),4)
    require(4*(limit-bound)>limit+goals[-1])

    def rho(x):
        return cost(co,x,dn)

    def offsets(x):
        return sorted(q+dot(v,x) for v,q in sizes.items())

    for x in refs:
        require(rho(x)==radius)
        require([t for t in offsets(x) if t<=goals[-1]]==list(goals))

    validate_examples(g,rho,refs,goals,sizes)
    rows = list(lines(sizes,first,*goals[:2]))
    table = defaultdict(set)
    fixed = []
    parts_seen = 0
    for p,r,lo,hi,forms,u,v in rows:
        require(max(rho(at(p,t,r)) for t in (lo,hi)) <= bound)
        poly = (rho(r), 2*F(dot(p,image(co,r)),dn), rho(p)-radius)
        bounds = {lo,hi}
        for y,k in forms:
            if k:
                for q in goals[1:]:
                    t = (q-y)/k
                    if lo<t<hi:
                        bounds.add(t)
        bounds = sorted(bounds)
        parts = [(t,t) for t in bounds]+list(zip(bounds,bounds[1:]))
        for a,b in parts:
            x = at(p,(a+b)/2,r)
            # At a repeated second offset process the point once.
            if v != min(w for w,q in sizes.items() if q+dot(w,x)==goals[1]):
                continue
            actual = offsets(x)
            require(actual[:2]==list(goals[:2]))
            parts_seen += 1
            stop = next((i for i,(t,s) in enumerate(zip(goals,actual))
                         if t!=s),len(goals))
            for k in range(2,stop+1):
                table[k,'point' if a==b else 'open'].add(x)
            count = count_roots(poly,a,b)
            if a!=b:
                count -= count_roots(poly,a,a)+count_roots(poly,b,b)
            require(count>=0)
            if count:
                fixed.append(dict(p=p, v=r, ends=(a,b), polynomial=poly,
                                  roots=count, through=stop))

    profiles = []
    for k in range(2,len(goals)+1):
        infinite = bool(table[k,'open'])
        points = sorted(table[k,'point'])
        if not infinite:
            require(all(all(a.denominator==1 for a in x) for x in points))
        profiles.append(dict(offset=goals[k-1], total=None if infinite else len(points),
                             classes=None if infinite else [tuple(map(int,x)) for x in points],
                             at_volume=sum(line['roots'] for line in fixed if line['through']>=k)))
    expected = ([(None,10),(None,5),(None,3),(7,2),(3,2),(3,2),(2,2)] if g==A
                else [(None,8),(None,5),(7,2),(4,2),(2,2),(2,2)])
    require([(q['total'],q['at_volume']) for q in profiles]==expected, profiles)
    require({projective(x) for x in profiles[-1]['classes']}==set(map(projective,refs)))
    finalists = profiles[-2 if g==A else -3]['classes']
    if g==A:
        require((-2,-20,18) in finalists)
        require(offsets((-2,-20,18))[:8]==[4,8,16,20,24,28,32,36])
    else:
        require((6,-36,-18) in finalists)
        require(offsets((6,-36,-18))[:6]==[4,16,28,36,40,60])
        require((6,-36,46) in profiles[2]['classes'])
        require(offsets((6,-36,46))[:6]==[4,16,28,36,36,40])
    return dict(ternary=ternary, determinant=det(g), directions=len(first),
                translators=len(sizes), lines=len(rows), cells=parts_seen,
                stages=profiles, fixed_volume=fixed)


def at_8026():
    counts = {}
    for u in (8,20,24,32):
        counts[u] = 2*sum(1 for _ in vectors(scaled(A,2),8026+u))
    require(counts=={8:24250,20:24334,24:24334,32:24354})
    # The irrational offset lies strictly between 20 and 21.
    return dict(ternary=counts, finite=counts[24]+11, two=counts[32]+17,
                finite_with_volume=counts[8]+5, two_with_volume=counts[20]+11)


def verify():
    check_coordinates()
    return dict(P=study(P),D=study(D),example=at_8026())


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--json', action='store_true')
    args = ap.parse_args()
    figures = verify()
    if args.json:
        print(json.dumps(figures,indent=2,default=str))
    else:
        for k in ('P','D'):
            print(k,figures[k]['lines'],'segments. Offset, classes, classes at fixed volume')
            for row in figures[k]['stages']:
                print(row['offset'],row['total'] or 'infinite',row['at_volume'])
        print('At d = 8026',figures['example'])
