"""Interval proof for the compact parts of two reciprocal families.

No determinant is specified for a rival. All computations are over the
rationals. Each cell is open, and its two endpoints are tested separately.
The same code treats a scalar problem as a constant family on (0,1).
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from lattice import (det, dot, image, isometry, require, scaled, vectors,
                     frequencies)
from coordinates import A, B, XA, XB, block, check_coordinates

K = 32
ZERO = (0,0)
CASES = {
    'P': (tuple(block(A,x,14) for x in XA), F(1,64), 65, (F(1,2),1,F(3,2))),
    'D': (tuple(scaled(block(B,x,27),2) for x in XB), F(1,45), 237, (2,3,6)),
}


# Labels (a,b) mean a+b*u. At rational u use the same scale for all lengths.
def val(x,u):
    return x[0]*u.denominator+x[1]*u.numerator


def plus(x,y):
    return x[0]+y[0],x[1]+y[1]


def sub(x,y):
    return x[0]-y[0],x[1]-y[1]


def mul(x,k):
    return x[0]*k,x[1]*k


def cross(x,y):
    return F(y[0]-x[0],x[1]-y[1])


def at(h,u):
    return tuple(tuple(val(x,u) for x in row) for row in h)


def append(h,x,d):
    return tuple(row+(t,) for row,t in zip(h,x))+(x+(mul(d,2),),)


def restrict(domain,x,y):
    # Impose x >= y. Work with closed intervals inside the original open cell.
    a,b = domain
    z = sub(x,y)
    if val(z,a)>=0:
        if val(z,b)>=0:
            return domain
        return a,cross(x,y)
    if val(z,b)>=0:
        return cross(x,y),b
    return None


def cost(h,z):
    a = b = 0
    for i,x in enumerate(z):
        if x:
            for j in range(i+1):
                k = x*z[j]*(1 if i==j else 2)
                a += k*h[i][j][0]
                b += k*h[i][j][1]
    require(a%2==b%2==0)
    return a//2,b//2


def target(h,u):
    # h is the doubled Gram at parameter zero.
    return tuple(tuple(u.denominator*x+2*u.numerator*(i==j==3)
                       for j,x in enumerate(row)) for i,row in enumerate(h))


def spans(refs,lo,hi):
    """First K entries counted in pairs. The Kth is the *strict* ceiling."""
    # Evaluate at hi to bound the Kth value throughout. Recover every
    # possible label through this ceiling by enumerating at lo.
    g = target(refs[0],hi)
    limit = 1
    while True:
        row = sorted(frequencies(g,limit).elements())
        if len(row)>=K:
            break
        limit *= 2
    bound = row[K-1]*lo.denominator//hi.denominator
    tables = []
    for ref in refs:
        tab = defaultdict(list)
        for q,v in vectors(target(ref,lo),bound):
            k = v[-1]**2
            a = q-lo.numerator*k
            require(a%lo.denominator==0)
            tab[(a//lo.denominator,k)].append(v)
        tables.append(tab)
    freq = [{q:len(v) for q,v in tab.items()} for tab in tables]
    require(freq[0]==freq[1])
    labels = freq[0]
    events = {lo,hi}
    for x,y in combinations(labels,2):
        if x[1]!=y[1]:
            u = cross(x,y)
            if lo<u<hi:
                events.add(u)
    cells = []
    cuts = sorted(events)
    for a,b in zip(cuts,cuts[1:]):
        mid = (F(a)+b)/2
        r = K
        active = []
        for q in sorted(labels,key=lambda x: val(x,mid)):
            r -= labels[q]
            if r<=0:
                break
            active.append(q)
        require(r<=0)
        # Crossings confined to unused labels have no effect.
        if cells and cells[-1][2:]==[active,q]:
            cells[-1][1] = b
        else:
            cells.append([a,b,active,q])
    for a,b,active,cap in cells:
        yield a,b,{q:labels[q] for q in active},cap,tables


def cells(refs,lo,hi):
    while lo<hi:
        edge = min(2*lo,hi)
        yield from spans(refs,lo,edge)
        lo = edge


def maps(h,axes,tables,refs,a,b,extra):
    """Check isometries of a surviving Gram, including accidental ones."""
    if tables is None:
        return {i for i,g in enumerate(refs) if isometry(g,at(h,0))}
    found = set()

    def extend(cols,u):
        k = len(cols)
        if k==4:
            if abs(det(cols))==1:
                if u is None:
                    found.add(index)
                else:
                    extra.add(u)
            return
        for v in tab[axes[k]]:
            # The orientation of the whole basis is free.
            for s in ((1,-1) if k else (1,)):
                x = tuple(s*y for y in v)
                t = u
                for j,y in enumerate(cols):
                    p = dot(x,image(g,y)),2*x[-1]*y[-1]
                    q = h[k][j]
                    if p==q:
                        continue
                    if p[1]==q[1]:
                        break
                    t0 = cross(p,q)
                    if not a<t0<b or (t is not None and t0!=t):
                        break
                    t = t0
                else:
                    extend(cols+(x,),t)

    for index,(g,tab) in enumerate(zip(refs,tables)):
        extend((),None)
    return found


@lru_cache(maxsize=None)
def corners(rank):
    return sorted((z+(1,) for z in product((-1,0,1),repeat=rank-1)),
                  key=lambda z:sum(map(abs,z)))


def ellipsoids(h,domain,cap,last=True):
    # Positivity at the two ends suffices by convexity. Any vector
    # costing less than the affine cap does so at one end or both.
    out = set()
    for t in domain:
        g = at(h,t)
        out.update(z for q,z in vectors(g,val(cap,t),last))
    return sorted(out)

def reconstruct(a,b,labels,cap,tables,refs,extra,stats):
    """Complete all successive bases, retaining isolated points in extra."""
    owners = set()
    intervals = defaultdict(list)
    first = next(iter(labels))
    require(labels[first]<12 and sum(labels.values())<K)

    def viable(domain):
        if domain is None:
            return False
        if domain[0]==domain[1]:
            extra.add(domain[0])
            return False
        return True

    def consume(h,points,counts,domain):
        # Every considered vector is new, with last coefficient positive.
        left = counts.copy()
        for z in points:
            q = cost(h,z)
            if q in labels:
                if not left.get(q):
                    return None,None
                left[q] -= 1
                if not left[q]:
                    del left[q]
                continue
            region = restrict(domain,q,cap)
            if region!=domain:
                for y in left:
                    if q[1]!=y[1]:
                        t = cross(q,y)
                        if domain[0]<=t<=domain[1]:
                            extra.add(t)
                if not viable(region):
                    return None,None
                domain = region
        return left,domain

    def walk(h,axes,counts,domain):
        n = len(h)
        stats['visited'][n] += 1
        if n==4:
            if counts:
                return
            hit = maps(h,axes,tables,refs,a,b,extra)
            require(hit and (tables is None or len(hit)==1),'other completion',a,b,h)
            stats['mapped'] += 1
            for i in hit:
                owners.add(i)
                intervals[i].append(domain)
            return
        require(counts,'missing next minimum',a,b,n)
        d = next(iter(counts))
        unused = counts.copy()
        unused[d] -= 1
        if not unused[d]:
            del unused[d]

        def last_product(x,region):
            # Only called for one missing product. Delete the plane
            # extensions with coefficient zero on the third vector.
            require(n==3 and len(x)==2)
            require(all(val(sub(axes[2],plus(*axes[:2])),t)>0 for t in region))
            j = tuple(row[:2] for row in h[:2])
            t3 = append(j,x,d)
            points = ellipsoids(t3,region,cap)
            left,w = consume(t3,points,counts,region)
            if w is None:
                return
            require(left,'no mixed vector forced')
            r = next(iter(left))
            # At the first remaining value the two last coefficients
            # are (+/-1,1), and the shift has norm <= 4*(d1+d2).
            shifts = {(0,0)}
            for z in ellipsoids(j,w,mul(plus(*axes[:2]),4),False):
                shifts.add(z)
                shifts.add(tuple(-q for q in z))
            possible = set()
            for s in (1,-1):
                linear = [plus(p,mul(q,s)) for p,q in zip(x,h[2][:2])]
                terms = set()
                for z in shifts:
                    f = plus(*(mul(p,k) for p,k in zip(linear,z)))
                    terms.add(plus(cost(j,z),f))
                for f in terms:
                    # Drop a translation strictly beaten at both ends
                    # by the same competitor.
                    if any(all(val(sub(g,f),t)<0 for t in w) for g in terms):
                        continue
                    possible.add(mul(sub(sub(r,plus(axes[2],d)),f),s))
            stats['mixed'] += 1
            for p in sorted(possible):
                rows(x+(p,),w)

        def rows(x,region):
            i = len(x)
            if i==n:
                g = append(h,x,d)
                points = ellipsoids(g,region,cap)
                rest,r = consume(g,points,counts,region)
                if r is not None:
                    walk(g,axes+(d,),rest,r)
                return
            mid = plus(axes[i],d)
            small = restrict(region,cap,mid)
            if small!=region:
                large = restrict(region,mid,cap)
                if viable(large):
                    last_product(x,large)
            if not viable(small):
                return
            for low in (*unused,cap):
                # The smaller of the two lengths is observable or equal to cap.
                subregion = restrict(small,mid,low)
                if not viable(subregion):
                    continue
                delta = sub(mid,low)
                for s in ((1,-1) if i and delta!=ZERO else (1,)):
                    y = x+(mul(delta,s),)
                    partial = append(tuple(row[:i+1] for row in h[:i+1]),y,d)
                    # A cheap necessary test, recomputed in full at the leaf.
                    _,w = consume(partial,corners(i+2),counts,subregion)
                    if w is not None:
                        rows(y,w)

        rows((),domain)

    walk((),(),labels,(a,b))
    require(owners=={0,1},'lost model',a,b)
    for spans in intervals.values():
        right = a
        for start,end in sorted(spans):
            require(start<=right)
            right = max(right,end)
        require(right==b)


def tallies():
    return dict(visited=[0]*5,mapped=0,mixed=0)


def verify(side,detail=False):
    check_coordinates()
    refs,lo,hi,collapse = CASES[side]
    points = set()
    open_stats,exact_stats = tallies(),tallies()
    count = 0
    for a,b,labels,cap,tabs in cells(refs,lo,hi):
        count += 1
        points.update((a,b))
        reconstruct(a,b,labels,cap,tabs,refs,points,open_stats)
    coincidences = []
    for t in sorted(points):
        pair = tuple(target(g,t) for g in refs)
        if isometry(*pair):
            coincidences.append(t)
        limit = 1
        while True:
            row = sorted(frequencies(pair[0],limit).elements())
            if len(row)>=K:
                break
            limit *= 2
        cap = row[K-1]
        labels = Counter((k,0) for k in row if k<cap)
        wanted = frequencies(pair[1],cap)
        require(row[:K]==sorted(wanted.elements())[:K])
        isolated = set()
        reconstruct(0,1,labels,(cap,0),None,pair,isolated,exact_stats)
        require(not isolated)
    require(tuple(coincidences)==collapse,coincidences)
    require((count,len(points),open_stats['mapped'],exact_stats['mapped'])==
            ((327,922,654,1892) if side=='P' else (504,1361,1010,2769)))
    result = dict(side=side,cells=count,points=len(points),
                  unmarked_coincidences=coincidences,intervals=open_stats,scalars=exact_stats)
    if detail:
        result['parameters'] = sorted(points)
    return result


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--side',choices=tuple(CASES))
    ap.add_argument('--json',action='store_true')
    args = ap.parse_args()
    results = [verify(s,args.json) for s in ([args.side] if args.side else CASES)]
    if args.json:
        print(json.dumps(results,default=str,indent=2))
    else:
        for r in results:
            print(r['side'],r['cells'],'open cells,',r['points'],'rational checks')
            print('one class at',', '.join(map(str,r['unmarked_coincidences'])))
            print('intervals',r['intervals'])
            print('scalars  ',r['scalars'])
