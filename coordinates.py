"""The two sections of the Conway--Sloane family in column convention.

A tuple of column vectors is written as a tuple of tuples. Q uses an ordinary
Gram matrix here. Pass twice the Gram to the enumeration code in lattice.py.
"""
from lattice import det, dot, pull, require, scaled

U = ((4,-2,8), (-2,4,2), (-2,-2,2))
P = (1,2,3)
D = (12,6,4)
A = ((18,-6,6), (-6,24,-6), (6,-6,42))
B = ((34,8,-14), (8,40,-16), (-14,-16,82))
XA = ((10,-20,26), (-14,-8,-22))
XB = ((30,-12,-42), (18,36,-54))


def embed(sign):
    return tuple(r+(v,) for r,v in zip(U,(3*sign,-1,1))) + ((0,0,0,1),)


def transpose(g):
    return tuple(zip(*g))


def multiply(g,h):
    return tuple(tuple(dot(a,b) for b in transpose(h)) for a in g)


def diagonal(w):
    return tuple(tuple(a*(i==j) for j in range(len(w))) for i,a in enumerate(w))


def gram(w, sign, last=0):
    """Double Gram with last ambient coefficient last, before doubling."""
    return pull(diagonal(w+(2*last,)),transpose(embed(sign)))


def block(g, x, d2):
    """Double Gram with upper Gram g and last diagonal d2 / 2."""
    return tuple(tuple(2*t for t in row)+(k,) for row,k in zip(g,x)) + (x+(d2,),)


def reciprocal_basis(sign):
    h = -sign
    last = (-1,0,0,1) if sign == 1 else (1,1,0,1)
    return ((h,h,0,0), (0,h,0,0), (-2*h,-h,h,0), last)


def check_coordinates():
    j = diagonal((-1,-1,1,1))
    s = ((0,-1,-1,-1), (1,0,1,-1), (1,-1,0,1), (1,1,-1,0))
    witnesses = []
    for k, sign in enumerate((1,-1)):
        b = embed(sign)
        c = tuple(tuple(v+3*sign*(u==i) for i,v in enumerate(row))
                  for u,row in enumerate(s))
        require(det(b)==144 and multiply(c,transpose(c))==diagonal((12,)*4))
        y = multiply(c,multiply(j,b))
        require(all(a%12==0 for r in y for a in r))
        m = tuple(tuple(a//12 for a in row) for row in y)
        require(abs(det(m))==1 and multiply(transpose(c),m)==multiply(j,b))
        require(gram(P,sign)==block(A,XA[k],14))
        # The last-coordinate image in the reciprocal normalization.
        v = reciprocal_basis(sign)
        require(pull(gram(D,sign),v)==scaled(block(B,XB[k],27),2))
        require(tuple(z[3] for z in v)==(0,0,0,1) and abs(det(v))==1)
        witnesses.append((m,v))
    return witnesses
