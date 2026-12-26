"""The possible false gaps and the short interval 63 < t <= 67.

One entry means one opposite pair. The head of a fibre with charge r
is followed by a lift at gap 144-24r. A prefix may stop inside a tie.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from lattice import require, det, check, frequencies, scaled
from compact import plus, sub, mul, val, cross, target, CASES

BANDS = ((6,4),(7,1),(7,5),(8,4),(10,4))


def false_gaps(i,t0):
    # Subtract q*t from all observations. The two neighbours have
    # sum 2*r^2 + 288. They are distinct occurrences, possibly tied.
    q,r = BANDS[i]
    h = r*r
    shifts = [(p-q,(12*j+s)**2) for p,s in BANDS[i:] for j in (-1,0,1)]
    options = set()
    for (x,a),(y,b) in combinations(shifts,2):
        c = 2*h+288-a-b
        if x+y==0:
            if not c and min(a,b)>h:
                require(min(a,b)-h==144-24*r)
            continue
        t = F(c,x+y)
        if t>t0:
            gap = min(x*t+a,y*t+b)-h
            if gap>0 and gap!=144-24*r:
                require(gap<=144 and h+288-gap < (10-q)*t+64)
                options.add((t,gap))
    return sorted(options)


def peel(seq,top,d,history=()):
    m = seq[0]
    values = list(seq)
    # For |k| >= 4, m+144*k*(k-1)+k*d >= 1728.
    require(0<=d<=144 and top<1728)
    for k in range(-3,4):
        x = m+144*k*(k-1)+k*d
        if x<top:
            if x not in values:
                return
            values.remove(x)
    history += ((m,(F(144)-d)/24),)
    if not values or values[0]+144>=top:
        yield history,tuple(values)
        return
    m = values[0]
    for n in sorted(set(values[1:])):
        if n>m+144:
            break
        yield from peel(values,top,n-m,history)


def gaps():
    records = []
    remain = []
    for i,t0 in enumerate((63,67,67,63)):
        tests = false_gaps(i,t0)
        records.append(tests)
        q = BANDS[i][0]
        for t,d in tests:
            top = (10-q)*t+64
            require(top<1728)
            values = sorted((p-q)*t+(12*j+r)**2
                            for p,r in BANDS[i:] for j in range(-3,4))
            seq = [x for x in values if x<top]
            for heads,tail in peel(seq,top,d):
                remain.append((i,t,heads,tail))
    require(list(map(len,records))==[13,6,2,0])
    require(remain==[(0,75,((16,F(7,2)),(64,F(9,2)),(124,F(17,4)),
                            (196,F(21,4))),(256,))])
    return records,remain


# Affine expressions use (constant, coefficient of t). At the last
# entry H the comparison is one-sided.
LIST = ((1,7),(25,7),(49,7),(16,8),(121,7),(64,8),(169,7),(16,10),(64,10))
TOP = LIST[-1]
Z = range(-2,3)
SIGNED = (-1,1)


def cut(cell,expected,terms,inequalities=()):
    """Compare complete affine multisets on each piece of a line.

    cell (a,b) represents its open part for a<b, and a point for a=b.
    Split only at crossings with a required value or at a constraint.
    """
    a,b = cell
    edges = {a,b}
    admitted = set(expected)|{TOP}
    for x in terms:
        for y in admitted:
            if x[1]!=y[1]:
                u = cross(x,y)
                if a<u<b:
                    edges.add(u)
    for p,q in inequalities:
        if q and a<F(-p,q)<b:
            edges.add(F(-p,q))
    knots = sorted(edges)
    parts = list(zip(knots,knots[1:]))+[(t,t) for t in knots if t not in cell]
    if a==b:
        parts = [cell]
    for lo,hi in parts:
        t = (F(lo)+hi)/2
        if any(val(x,t)<0 for x in inequalities):
            continue
        h = val(TOP,t)
        rest = {val(x,t):x for x in expected}
        require(len(rest)==len(expected))
        for x in terms:
            v = val(x,t)
            if v in rest:
                del rest[v]
            elif v<h:
                break
        else:
            yield (lo,hi),tuple(rest.values())


def first_plane():
    # Literal lifts A,B are oriented so A+B is at most as long as A-B.
    # k is twice the product of A and B, not of their projections.
    for beta,obs in product((-4,4),LIST[:-1]):
        k = sub(obs,(25,9))
        p2 = sub(k,(6*beta,0))
        tests = [mul(k,-1),plus((35,2),p2),sub((35,2),p2)]
        terms = [plus((25+144*n*n+24*n*(3*x+beta),9),mul(k,x))
                 for n,x in product(Z,SIGNED)]
        for cell in ((63,67),(67,67)):
            for c,rest in cut(cell,LIST,terms,tests):
                require(len(rest)>=3)
                yield c,rest,beta,k


def with_c(beta,k,m,h,g,x,y,n):
    # Coefficient of C is +1. h = 24r, g = 2<A,C>. Omit 2y<B,C>.
    w = 144*n*n+9*x*x+16*y*y+24*n*(3*x+beta*y)
    f = plus(m,(w,3*x*x+6*y*y))
    return plus(plus(f,mul(h,n)),plus(mul(k,x*y),mul(g,x)))


def add_c(records):
    for cell,remaining,beta,k in records:
        m = remaining[0]
        options = [q for q in remaining[1:] if q!=TOP]
        for n in options:
            h = sub(plus(m,(144,0)),n)
            for sign,u in product(SIGNED,options):
                if n==u:
                    continue
                g = mul(sub(u,plus(m,(9,3))),sign)
                terms = [with_c(beta,k,m,h,g,x,0,j) for x,j in product(Z,Z)]
                for c,rest in cut(cell,remaining,terms,[h,sub((144,0),h)]):
                    require(rest,'a mixed value must still occur')
                    yield c,rest,(beta,k,m,h,g)


def last(rows):
    out = []
    for cell,rest,row in rows:
        candidates = [(with_c(*row,x,y,n),y) for x,y,n in product(Z,SIGNED,Z)]
        for last in sorted({mul(sub(rest[0],f),y) for f,y in candidates}):
            scores = [plus(f,mul(last,y)) for f,y in candidates]
            for c,unpaid in cut(cell,rest,scores):
                if not unpaid:
                    out.append((c,row+(last,)))
    return out


def normalized(label,t):
    return F(val(label,t),t.denominator)


def window():
    a = list(first_plane())
    b = list(add_c(a))
    c = last(b)
    true = [(4,(24,-2),(1,7),(24,0),(6,-2),(8,-2)),
            (-4,(-24,-2),(25,7),(120,0),(30,-2),(-40,-2))]
    u = F(129,2)
    seen = set()
    extras = set()
    for cell,(beta,*expressions) in c:
        formal = (beta,*expressions)
        if formal in true:
            seen.add(formal)
        else:
            require(cell==(u,u))
            extras.add((beta,*(normalized(x,u) for x in expressions)))
    require(seen==set(true))
    require(extras=={(-4,-153,F(953,2),F(81,2),F(-357,2),F(j,4))
                     for j in (-166,682)},extras)
    return dict(plane=len(a),intermediate=len(b),final=len(c),exception=sorted(extras))


def spike():
    # Multiply Gram matrices by 8 after scaling all lengths by t=129/2.
    matrices = []
    for j in (-166,682):
        g = ((1152,288,-384,162),(288,1620,-612,-714),
             (-384,-612,3224,j),(162,-714,j,3812))
        matrices.append(scaled(g,2))
    matrices += [scaled(target(h,F(2,129)),4) for h in CASES['P'][0]]
    for h in matrices:
        check(h)
    require(len({det(h) for h in matrices})==3)
    lists = [sorted(frequencies(h,7200).elements()) for h in matrices]
    require(lists[2]==lists[3] and lists[2][17:19]==[5672,5684])
    require(all(a[:18]==lists[2][:18] and a[18]>5684 for a in lists[:2]))
    return [a[:19] for a in lists]


def verify():
    proposals,survivor = gaps()
    return dict(wrong=proposals,remaining=survivor,window=window(),through37=spike())


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--json',action='store_true')
    args = ap.parse_args()
    result = verify()
    if args.json:
        print(json.dumps(result,default=str,indent=2))
    else:
        print('false gaps',list(map(len,result['wrong'])))
        print('window',result['window'])
        print('first disagreement for both exceptional rivals at entry 37')
