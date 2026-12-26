"""Whole-series proof by a common level and an inclusive valence bound.

The two (or three) arrays are computed and compared in full. A digest is
printed only for readers wishing to compare different runs.
"""
import argparse
from array import array
from collections import Counter
from hashlib import sha256
from itertools import chain
from math import gcd, isqrt, lcm
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inputs import load
from lattice import adj, det, require, scaled, vectors


def level(g):
    d = det(g)
    return lcm(*(n//gcd(x,n)
                 for i,row in enumerate(adj(g)) for j,x in enumerate(row)
                 for n in (d*(1+(i==j)),)))


def primes(n):
    k = 2
    while k*k <= n:
        if n % k == 0:
            yield k
            while n % k == 0:
                n //= k
        k += 1 if k == 2 else 2
    if n > 1:
        yield n


def coefficients(g, bound):
    # One for the origin and one per nonzero opposite pair at q^(G[x]/2).
    a,*w = g[0]
    require(a>0 and all(r[i]%2==0 for i,r in enumerate(g)))
    h = tuple(tuple(a*y-x*z for y,z in zip(r[1:],w)) for x,r in zip(w,g[1:]))
    step = 2*a*bound
    table = [0]*(bound+1)
    for value,y in chain([(0,(0,0,0))],vectors(scaled(h,2),step)):
        shift = w[0]*y[0]+w[1]*y[1]+w[2]*y[2]
        rad = isqrt(step-value)
        lo = -((rad+shift)//a) if value else 0
        hi = (rad-shift)//a
        if lo>hi:
            continue
        c = a*lo+shift
        n,rest = divmod(c*c+value,2*a)
        require(not rest and 0<=n<=bound)
        diff = c+a//2
        for _ in range(lo,hi+1):
            table[n] += 1
            n += diff
            diff += a
    return table


def signature(table):
    data = array('I',table)
    require(data.itemsize==4)
    if sys.byteorder != 'little':
        data.byteswap()
    return sha256(data.tobytes()).hexdigest()


def verify_group(key,group):
    ids,grams = group
    factor = 1 + int(any(g[i][i]%2 for g in grams for i in range(4)))
    full = tuple(scaled(g,factor) for g in grams)
    require(len(set(map(det,full)))==1)
    n = lcm(*(level(g) for g in full))
    index = n
    for p in primes(n):
        index = index//p*(p+1)
    bound = index//6
    ref = coefficients(full[0],bound)
    require(ref[0]==1)
    for i,g in enumerate(full):
        if i:
            require(ref==coefficients(g,bound),'coefficient mismatch',ids,i)
        # Cross-check the normalization and endpoint with ordinary vectors.
        cut = min(bound,128)
        short = Counter(q//2 for q,_ in vectors(scaled(g,2),2*cut))
        require([short[j] for j in range(1,cut+1)]==ref[1:cut+1],ids)
    return dict(key=key,scale=factor,level=n,bound=bound,pairs=sum(ref)-1,
                peak=max(ref),sha256=signature(ref))


def run(data,keys,progress=False):
    out = []
    for i,k in enumerate(keys,1):
        out.append(verify_group(k,data[k]))
        if progress and i%200==0:
            print('verified',i,'of',len(keys),flush=True)
    require(out,'empty range')
    return out


def summarize(rows):
    require(rows)
    return dict(groups=len(rows),levels=len({r['level'] for r in rows}),
                coefficients=sum(r['bound']+1 for r in rows),
                pairs=sum(r['pairs'] for r in rows),
                largest_bound=max((r['bound'],r['key']) for r in rows),
                largest_array_entry=max(r['peak'] for r in rows),
                digest=sha256(json.dumps(rows,sort_keys=True,separators=(',',':')).encode()).hexdigest())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    choice = ap.add_mutually_exclusive_group()
    choice.add_argument('--group',type=int,help='first matrix ID in one component')
    choice.add_argument('--all',action='store_true',help='all 2,356 components')
    choice.add_argument('--range',type=int,nargs=2,metavar=('FIRST','LAST'),
                        help='inclusive interval of first matrix IDs')
    ap.add_argument('--json',action='store_true')
    opt = ap.parse_args()
    data = load()
    if opt.group is not None:
        if opt.group not in data:
            ap.error('expected the first ID of a component')
        keys = [opt.group]
    elif opt.all:
        keys = sorted(data)
    elif opt.range:
        lo,hi = opt.range
        keys = sorted(k for k in data if lo<=k<=hi)
        if lo<0 or hi>5188 or not keys:
            ap.error('invalid or empty interval')
    else:
        keys = [0,2,422,459,4482]
    rows = run(data,keys,not opt.json)
    if opt.json:
        print(json.dumps(rows,indent=2))
    else:
        if len(rows)<=8:
            for r in rows:
                print(r)
        print('equal through the bound',summarize(rows))


if __name__=='__main__':
    main()
