"""Exact-integer null sampler for a prespecified conditional audit.

Pass a JSON array of [m_t,x_t] for t=1,...,R. For example
python3 -IBS audit.py '[[3,1],[4,2],[5,3]]'
This dynamic program is intended for moderate tables. For exact enumeration
on small cases pass --enumerate. A trend direction must be chosen in advance.
"""
from functools import lru_cache
from math import comb
from random import SystemRandom
from fractions import Fraction


def statistics(m,x):
    a=[(len(m)-i)*k for i,k in enumerate(x)]
    b=[(i+1)*(q-k) for i,(q,k) in enumerate(zip(m,x))]
    return (max(abs(a[i]*b[j]-a[j]*b[i]) for i in range(len(m)) for j in range(i+1)),
            -sum(i*k for i,k in enumerate(x,1)))


def test(rows, draws=999, rng=None, enumerate_all=False):
    if not rows or any(len(row)!=2 or not all(type(j)==int for j in row)
                       or not 0<=row[1]<=row[0] for row in rows):
        raise ValueError('Expected pairs of nonnegative counts, x no larger than m')
    if draws<=0:
        raise ValueError('Require a positive number of draws')
    rng=rng or SystemRandom()
    m,x=zip(*rows)
    r,h=len(rows),sum(x)
    observed=statistics(m,x)
    weights=[[comb(q,j)*t**j*(r+1-t)**(q-j) for j in range(min(q,h)+1)]
             for t,q in enumerate(m,1)]
    suffix=[sum(m[i:]) for i in range(r+1)]

    def choices(i,total):
        return range(max(0,total-suffix[i+1]),min(m[i],total)+1)

    @lru_cache(None)
    def ways(i,total):
        if i==r:
            return int(total==0)
        return sum(weights[i][j]*ways(i+1,total-j) for j in choices(i,total))

    def draw():
        vals=[]
        left=h
        for i in range(r):
            k=rng.randrange(ways(i,left))
            for j in choices(i,left):
                k-=weights[i][j]*ways(i+1,left-j)
                if k<0:
                    vals.append(j)
                    left-=j
                    break
        assert left==0
        return vals

    def exact(prefix,left,w):
        i=len(prefix)
        if i==r:
            yield prefix,w
        else:
            for j in choices(i,left):
                yield from exact(prefix+[j],left-j,w*weights[i][j])

    if enumerate_all:
        ref=exact([],h,1)
        cv=ct=den=0
    else:
        ref=((draw(),1) for _ in range(draws))
        cv=ct=den=1
    for row,w in ref:
        v,t=statistics(m,row)
        den+=w
        cv+=w*(v>=observed[0])
        ct+=w*(t>=observed[1])
    if enumerate_all:
        assert den==ways(0,h)
    return (Fraction(cv,den),Fraction(ct,den),min(Fraction(1),Fraction(2*min(cv,ct),den)))


if __name__=='__main__':
    import argparse,json
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('counts',type=json.loads)
    p.add_argument('--draws',type=int,default=999)
    p.add_argument('--enumerate',action='store_true')
    a=p.parse_args()
    vals=test(a.counts,a.draws,enumerate_all=a.enumerate)
    for name,value in zip(('cross','trend','combined'),vals):
        print(name,value,f'{float(value):.6g}')
