"""Pencil examples, thin-end thresholds and the four 63-entry transitions.

The family parameter is s for P, r for D. Use integers or fractions, such
as python -I -B rays.py --at D 1/57. Input is the parameter, not its inverse.
"""
import argparse
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from coordinates import A, B, P, D, block, embed, diagonal, check_coordinates
from compact import CASES, target
from lattice import (adj, det, dot, image, pull, require, scaled, vectors,
                     check, frequencies)

CHARS = ((3,4,-1),(3,-4,-5))
BASES = {'P':((1,1,1),(2,-2,0),(3,1,-1)), 'D':((1,1,1),(0,-2,2),(-1,1,3))}
PROJ = {'P':((3,-1,1),(-1,6,1),(1,1,7)),
        'D':((11,-2,3),(-2,20,6),(3,6,27))}
BANDS = {'P':((3,3),(6,4),(7,1),(7,5),(8,4),(10,4)),
         'D':((11,3),(20,4),(27,1),(27,5),(32,4),(35,1),(35,5),(36,4))}


def coordinates(side):
    b = BASES[side]
    weights = P if side=='P' else D
    q = PROJ[side]
    require(pull(diagonal(weights),b)==scaled(q,2))
    require(abs(det(b))==12)
    for chi in CHARS:
        lifts = tuple(v+(u,) for v,u in zip(b,chi))+((0,0,0,12),)
        require(abs(det(lifts))==144)
        matches = []
        for sign in (1,-1):
            a = adj(embed(sign))
            for orientation in (1,-1):
                if all(all(k%144==0 for k in image(a,x[:3]+(orientation*x[3],)))
                       for x in lifts):
                    matches.append(sign)
        require(matches==[(-1 if chi==CHARS[0] else 1)*(1 if side=='P' else -1)])
        low = sorted((n,abs((dot(v,chi)+6)%12-6))
                     for n,v in vectors(scaled(q,2),10 if side=='P' else 37))
        require(tuple(low)==BANDS[side],low)
        if side=='P':
            require(all(dot(v,chi)%2 for n,v in vectors(scaled(q,2),11) if n==11))


def through(side,t,cut):
    """Number of individual entries, including both signs, at or below cut.

    The form has been scaled by t. The displayed bands must suffice.
    """
    count = isqrt(int(cut))//12
    for q,r in BANDS[side]:
        x = cut-q*t
        if x>=0:
            h = isqrt(int(x))
            count += 1+(h-r)//12+(h+r)//12
    return 2*count


def thin(side,t):
    if side=='P':
        require(t>63)
        return through('P',t,10*t+64)-1+2*(t==F(129,2))
    require(t>45)
    if t<57:
        return through('D',t,36*t+16)-1
    if t==57:
        return through('D',t,35*t+121)-3
    return through('D',t,35*t+73)+1


def outcome(side,u):
    require(u>0,'use a positive parameter')
    t = F(1,u)
    if t>(63 if side=='P' else 45):
        return 'sharp',thin(side,t)
    if u>(65 if side=='P' else 237):
        d = u+7 if side=='P' else (F(u)+27)/2
        g,offset,count = (A,32,17) if side=='P' else (B,52,13)
        return 'sharp',count+2*sum(1 for _ in vectors(scaled(g,2),int(d+offset)))
    return 'sufficient',63


def compare(ref,rival,cap):
    check(ref)
    check(rival)
    a,b = frequencies(ref,cap),frequencies(rival,cap)
    first = min(x for x in a.keys()|b.keys() if a[x]!=b[x])
    n = 1+2*(sum(y for x,y in a.items() if x<first)+min(a[first],b[first]))
    return n,first,2*a[first],2*b[first]


def thin_gram(side,t,chi,false_w=None):
    # Eight times t times the basic form when t=129/2 is in window.py.
    y = PROJ[side]
    h = chi+(12,)
    raw = tuple(tuple(2*(t*y[i][j] if i<3 and j<3 else 0)+2*x*z
                      for j,z in enumerate(h)) for i,x in enumerate(h))
    if false_w is not None:
        raw = tuple(tuple(2*t*false_w+2*h[i]*h[j] if {i,j}=={1,2} else z
                          for j,z in enumerate(row)) for i,row in enumerate(raw))
    g = scaled(raw,t.denominator)
    require(all(k==int(k) for row in g for k in row))
    return tuple(tuple(map(int,row)) for row in g)


def false_head(side,t):
    t = F(t)
    w = (7/t-3)/2 if side=='P' else -6-4/t
    cap = (10*t+64 if side=='P' else 35*t+121)*t.denominator
    h = thin_gram(side,t,CHARS[1])
    k = thin_gram(side,t,CHARS[1],w)
    b = target(CASES[side][0][0],1/t)
    require(frequencies(h,int(cap))==frequencies(b,int(cap)))
    row = compare(h,k,int(cap))
    require(row[0]==thin(side,t)-2*(side=='P' and t==F(129,2)),t,row)
    return row


def at_63():
    rows = {}
    for side,t,u,g,x,d,off in [
               ('P',259,87,A,(-2,-20,18),94,32),
               ('D',69,333,B,(6,-36,-18),180,52)]:
        rows[side+' thin'] = false_head(side,t)
        h = target(CASES[side][0][0],u)
        k = block(g,x,2*d)
        scale = 1 if side=='P' else 2
        rows[side+' long'] = compare(h,scaled(k,scale),scale*(d+off))
        require(outcome(side,F(100,100*t-1))[1]==63)
        require(outcome(side,F(100*u-1,100))[1]==(63 if side=='P' else 61))
    require(rows=={'P thin':(65,2654,4,2),'D thin':(65,2488,2,4),
                   'P long':(67,126,8,6),'D long':(65,464,8,4)},rows)
    return rows


def verify():
    check_coordinates()
    for side in ('P','D'):
        coordinates(side)
    controls = {}
    for side,ts in [('P',(F(631,10),F(129,2),67,75,159,260)),
                    ('D',(F(451,10),46,53,56,57,F(571,10),58,64,70))]:
        controls[side] = [(str(t),false_head(side,t)) for t in ts]
    require(thin('P',F(129,2))==37 and thin('D',57)==59)
    require(thin('D',64)==63 and outcome('P',8019)==('sharp',24371))
    return dict(control=controls,boundaries=at_63())


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--at',nargs=2,metavar=('SIDE','PARAMETER'))
    ap.add_argument('--json',action='store_true')
    args = ap.parse_args()
    if args.at:
        s,x = args.at
        if s not in CASES or F(x)<=0:
            ap.error('use P or D and a positive rational')
        status,n = outcome(s,F(x))
        answer = dict(side=s,parameter=x,count=n,meaning=status,
                      classes=1 if F(x) in CASES[s][3] else 2)
    else:
        answer = verify()
    if args.json:
        print(json.dumps(answer,indent=2))
    else:
        print(answer if args.at else answer['boundaries'])
