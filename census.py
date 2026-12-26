"""Identification within the data set and inverse reconstruction with real rivals.

Run with no arguments for all 2,356 inputs, or select a component by first ID.
See theta.py for verification of the identities at all higher coefficients.
"""
import argparse
from collections import Counter, defaultdict
import json
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coordinates import A, XA, block, diagonal, pull
import ends
from inputs import load
from lattice import (det, frequencies, Longer, recover, require, scaled,
                     test_group)

STEPS = (1,2,4,8,16,32,64,128,256,456,457)


def identify(data):
    # Once two prefixes differ they cannot come together later.
    by_scale = [set(data),set(data)]
    counts = []
    samples = {}
    for n in STEPS:
        current = by_scale[0] | by_scale[1]
        for k in current:
            if len(samples.get(k,())) < n:
                g = data[k][1][0]
                b = scaled(g,2)
                cap = min(row[i] for i,row in enumerate(g))
                while True:
                    a = frequencies(b,cap)
                    if sum(a.values()) >= n:
                        break
                    cap *= 2
                samples[k] = sorted(a.elements())
        count = []
        for i,keys in enumerate(by_scale):
            bins = defaultdict(list)
            for k in sorted(keys):
                vals = samples[k][:n]
                q = gcd(*vals) if i else 1
                bins[tuple(t//q for t in vals)].append(k)
            count.append(len(data)-len(keys)+len(bins))
            ties = [group for group in bins.values() if len(group)>1]
            if n in (256,456):
                require(ties==[[3858,4482]],i,n,ties)
            by_scale[i] = {k for group in ties for k in group}
        counts.append([2*n-1,*count])
    require(counts[-1]==[913,2356,2356])
    require((samples[3858][456],samples[4482][456])==(898,906))
    return counts


def long_matrices(data):
    # Identify the two displayed members of each of the last tied lists.
    signs = diagonal((1,-1,1,1))
    for k,t in ((3858,898),(4482,8026)):
        g,h = data[k][1]
        require(scaled(g,2)==block(A,XA[0],2*t))
        require(pull(scaled(h,2),signs)==block(A,XA[1],2*t))


def one(k,data):
    ids,grams = data[k]
    refs = tuple(scaled(g,2) for g in grams)
    test_group(refs)
    intro = dict(key=k, members=ids, determinant=det(grams[0]))
    if k==4482:
        long_matrices(data)
        result = ends.verify()
        return dict(**intro, entries=result['example']['two'],
                    section=result['P'], cutoffs=result['example'])
    base = sum(sorted(r[i] for i,r in enumerate(grams[0]))[-2:])
    for step,cap in enumerate((base,(3*base+1)//2,2*base,3*base,4*base),1):
        try:
            result = recover(refs,cap)
        except Longer:
            continue
        return dict(**intro, attempt=step, **result)
    raise ValueError('no certificate',k)


def summary(data):
    stages = [[0,0,0] for _ in range(4)]
    runs = Counter()
    height = []
    shortest_pairs = Counter()
    long_matrices(data)
    for k in sorted(data):
        row = one(k,data)
        if k==4482:
            continue
        n = len(row['members'])
        runs[row['attempt']] += 1
        height.append((row['entries'],k,n))
        for dest,source in zip(stages,row['levels']):
            for j,x in enumerate(source):
                dest[j] += x
        g = data[k][1][0]
        cap = min(r[i] for i,r in enumerate(g))
        shortest = frequencies(scaled(g,2),cap)
        shortest_pairs[shortest[min(shortest)]] += 1
    require(len(height)==2355 and max(height)==(8229,4494,2))
    return dict(distinguish=identify(data), levels=stages, attempts=dict(runs),
                first_shell=dict(shortest_pairs), largest=sorted(height,reverse=True)[:6],
                long_case=ends.at_8026())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--group',type=int)
    ap.add_argument('--json',action='store_true')
    opt = ap.parse_args()
    values = load()
    if opt.group is None:
        out = summary(values)
    elif opt.group in values:
        out = one(opt.group,values)
    else:
        ap.error('expected the first ID of a component')
    if opt.json:
        print(json.dumps(out,indent=2,default=str))
    elif opt.group is None:
        for k,v in out.items():
            print(k,v)
    else:
        print('members',out['members'],'determinant',out['determinant'])
        print('sufficient entries among all real rivals',out['entries'])
        if opt.group==4482:
            print('sharp bounds',out['cutoffs'])
        else:
            print('inclusive squared length cutoff',out['bound'])
            print('stages',out['levels'])


if __name__=='__main__':
    main()
