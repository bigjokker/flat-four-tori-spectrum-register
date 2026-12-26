"""Recognizing a member of the two families without being told the scale.

The first nine opposite pairs give two polygonal paths in R^9 after
normalization by the first value. Intersect every two closed segments.
The exact parameter limits at zero and infinity are included only to
simplify the calculations on constant segments.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from compact import CASES, target
from coordinates import A, B
from lattice import vectors, dot, scaled, require, isometry
from rays import CHARS, PROJ, coordinates

K = 9
START = {'P':F(1,3885), 'D':F(11,11655)}
END = {'P':65, 'D':245}
LIMIT = F(15,6292)
SAME = {(F(1,3),F(9)):6,(F(3,4),F(4)):4,(F(3),F(1)):2}


def lines(side):
    """All possibly needed affine functions a + b*u, with repetitions."""
    # The ninth horizontal entry bounds the ninth value for every u.
    g = scaled(A,2) if side=='P' else scaled(B,4)
    cap = 72 if side=='P' else 272
    require(sorted(q for q,v in vectors(g,cap))[K-1]==cap)
    group = Counter((0,144*i*i) for i in range(1,K+1))
    for q,v in vectors(scaled(PROJ[side],2),cap):
        h = abs((dot(v,CHARS[0])+6)%12-6)
        for j in range(-K,K+1):
            z = 12*j+h
            if abs(z)<=12*K:
                group[q,z*z] += 1
    keep = {}
    for (a,b),freq in sorted(group.items()):
        if sum(t for (p,r),t in keep.items() if r<=b)<K:
            keep[a,b] = freq
    return list(Counter(keep).elements())


def path(side):
    """Right-hand order at a knot. End when an adjacent order or the last place changes."""
    raw = lines(side)
    t = F(0)
    parts = []
    while True:
        w = sorted(raw,key=lambda v:(v[0]*t.denominator+v[1]*t.numerator,v[1]))
        h = tuple(w[:K])
        u = min((F(c-a,b-d) for i,(a,b) in enumerate(h) for c,d in
                 (w[i+1:i+2] if i<K-1 else w[K:]) if b>d), default=None)
        parts.append((side,t,u,h))
        if u is None:
            require(all(not b for a,b in h))
            break
        require(t<u)
        t = u
    return parts


def normalize(h,u):
    y = [a*u.denominator+b*u.numerator for a,b in h]
    if not y[0]:
        require(all(a==0 for a,b in h))
        y = [b for a,b in h]
    return tuple(F(v,y[0]) for v in y)


def ends(part):
    side,lo,hi,h = part
    return normalize(h,lo), normalize(h,lo if hi is None else hi)


def parameter(part,t):
    """Invert linear interpolation after division by the first entry."""
    side,lo,hi,h = part
    a,b = h[0]
    require(lo>0 and hi is not None)
    x = (1-t)*(a+b*hi)
    y = t*(a+b*lo)
    return (x*lo+y*hi)/(x+y)


def meet(a,b):
    """Find the vertices of the solution in [0,1]^2, not just its image."""
    A,A1 = a
    B,B1 = b
    row = None
    for x,y,z,w in zip(A,A1,B,B1):
        c,d,r = y-x,z-w,z-x
        if not (c or d):
            if r:
                return set()
        elif row is None:
            row = c,d,r
        else:
            h,k,l = row
            det = c*k-h*d
            if not det:
                if h*r!=c*l or k*r!=d*l:
                    return set()
                continue
            u = (r*k-d*l)/det
            v = (l*c-h*r)/det
            if (0<=u<=1 and 0<=v<=1 and
                    all(x+u*(y-x)==z+v*(w-z) for x,y,z,w in zip(A,A1,B,B1))):
                return {(u,v)}
            return set()
    if row is None:
        return {(F(u),F(v)) for u in (0,1) for v in (0,1)}
    c,d,r = row
    hits = set()
    for t in (0,1):
        if d and 0<=(r-c*t)/d<=1:
            hits.add((F(t),(r-c*t)/d))
        if c and 0<=(r-d*t)/c<=1:
            hits.add(((r-d*t)/c,F(t)))
    return hits


def horizontal(side, bound):
    g = scaled(A,2) if side=='P' else scaled(B,4)
    return sorted(q for q,v in vectors(g,bound))


def first(side,u,k):
    h = target(CASES[side][0][0],u)
    return sorted(q for q,v in vectors(h,400))[:k]


def witnesses():
    maps = []
    for (s,r),c in SAME.items():
        for x,y in zip(CASES['P'][0],CASES['D'][0]):
            d = scaled(target(y,r), s.denominator)
            p = scaled(target(x,s), c*r.denominator)
            change = isometry(d,p)
            require(change)
            maps.append(dict(s=s,r=r,multiplier=c,columns=change))
    # Counts through (just beyond) the largest first outside entry.
    h = [horizontal('P',94),horizontal('D',360)]
    require([len(x) for x in h]==[16,18])
    short = []
    for side,u,v,k in [('D',200,237,9),('P',84,85,17),('D',330,331,19)]:
        l,m = first(side,u,k),first(side,v,k)
        require(len(l)==len(m)==k and l[:-1]==m[:-1] and l[-1]!=m[-1])
        short.append((side,u,v,2*k-1,l,m))
    return dict(changes=maps,sections=h,examples=short)


def verify():
    paths = []
    for side in ('P','D'):
        coordinates(side)
        part = path(side)
        require(part[0][2]==START[side] and part[-1][1]==END[side])
        require(len(part)==122)
        paths.extend(part)
    vertices = list(map(ends,paths))
    constant = {i for i,(x,y) in enumerate(vertices) if x==y}
    require(constant=={0,121,122,243})
    hits = Counter()
    common,segments = set(),set()
    for i,j in combinations(range(len(paths)),2):
        a,b = paths[i],paths[j]
        pairs = meet(vertices[i],vertices[j])
        hits[len(pairs)] += 1
        if not pairs:
            continue
        if i in constant or j in constant:
            # Both pure-axis prefixes agree. A varying segment may meet
            # a constant one only at the endpoint of the constant range.
            axis = i in (0,122) or j in (0,122)
            for k,(side,left,right,h),fields in (
                    (i,a,[p for p,q in pairs]),(j,b,[q for p,q in pairs])):
                if k in constant:
                    require(k in (0,122) if axis else k in (121,243))
                    if not axis:
                        require(a[0]==b[0])
                elif axis:
                    require(left==START[side] and set(fields)=={0})
                else:
                    require(right==END[side] and set(fields)=={1} and a[0]==b[0])
            continue
        if len(pairs)>1:
            # Both first values must be axial here. Interpolation is
            # affine in 1/u, so the parameter relation holds throughout.
            require(len(pairs)==2 and a[0]!=b[0] and a[3][0]==b[3][0]==(0,144))
        span = []
        for x,y in pairs:
            u,v = parameter(a,x),parameter(b,y)
            if a[0]==b[0]:
                require(u==v and len(pairs)==1)
            elif (u,v) in SAME:
                require(len(pairs)==1)
                common.add((u,v))
            else:
                require(START['P']<=u<=LIMIT and 3*v==11*u)
                span.append(u)
        if len(span)>1:
            segments.add((min(span),max(span)))
    require(common==set(SAME))
    end = START['P']
    for lo,hi in sorted(segments):
        require(lo<=end)
        end = max(end,hi)
    require(end==LIMIT)
    proof = witnesses()
    return dict(pieces=len(paths),pair_tests=sum(hits.values()),
                by_vertices=sorted(hits.items()),overlap=sorted(segments),**proof)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--json',action='store_true')
    args = ap.parse_args()
    out = verify()
    if args.json:
        print(json.dumps(out,indent=2,default=str))
    else:
        print(out['pieces'],'segments and',out['pair_tests'],'intersection tests')
        print('By number of intersection vertices',out['by_vertices'])
        print('Shared varying segments',len(out['overlap']),'through',LIMIT)
        print('The three all-length coincidences',SAME)
        print('Sharp entries on the middle windows and on the two full 63-entry intervals',
              [row[3] for row in out['examples']])
