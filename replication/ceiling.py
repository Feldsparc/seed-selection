"""A bounded-visibility audit for independent threshold trials, without conditioning on h.

python3 -IBS ceiling.py '[[3,1],[4,2],[5,3]]' --ratio 2 --cap 5
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import gcd, prod


def binomial_sum(m, h, ratio):
    """Exact P(S<=h), P(S=h) as numerators with common denominator.

    With binomial factors (a+b*x)^n, put Q=product of the distinct
    linear factors. Then Q P' = P sum n*b*Q/(a+b*x) for the unnormalised
    polynomial P. Only the previous degree(Q) coefficients are needed.
    """
    ratio = F(ratio)
    if ratio <= 0 or not 0 <= h <= sum(m):
        raise ValueError("Invalid ratio or count")
    lines = []
    for t, n in enumerate(m, 1):
        if n < 0 or type(n) != int:
            raise ValueError("Nonnegative integer stratum sizes required")
        if n:
            a, b = (len(m)+1-t)*ratio.numerator, t*ratio.denominator
            div = gcd(a,b)
            lines.append((a//div,b//div,n))
    if not lines:
        return 1,1,1
    q = [1]
    for a,b,_ in lines:
        q = [a*x+b*y for x,y in zip(q+[0],[0]+q)]
    g = [0]*len(lines)
    for a,b,n in lines:
        term = 0
        for j in range(len(lines)):
            term,rem = divmod(q[j]-b*term,a)
            assert not rem
            g[j] += n*b*term
        assert b*term == q[-1]
    nrm = prod((a+b)**n for a,b,n in lines)
    c = total = prod(a**n for a,b,n in lines)
    recent = [c]
    for i in range(1,h+1):
        num = sum((g[j]-q[j+1]*(i-j-1))*x for j,x in enumerate(recent))
        c,rem = divmod(num,i*q[0])
        assert c >= 0 and not rem
        total += c
        recent = [c]+recent[:len(lines)-1]
    assert 0 < total <= nrm
    return total,c,nrm


def crossing(m,h, grid=10000, last=6, alpha=F(1,20)):
    """Largest rejected ratio in [1,last] on a fixed grid, defaulting to 1."""
    def rejects(i):
        num,_,den = binomial_sum(m,h,F(i,grid))
        return num*alpha.denominator <= den*alpha.numerator
    left, right = grid, last*grid+1
    if not rejects(left):
        return F(1)
    while right-left > 1:
        pivot = (left+right)//2
        if rejects(pivot):
            left = pivot
        else:
            right = pivot
    return F(left,grid)


def bound(cap, q, bits=50):
    """Enclose the retry lower limit. Use its lower end for conservative reporting."""
    if cap < 2:
        raise ValueError("Require cap >= 2")
    q = max(F(1),F(q))
    if cap == 2:
        return ((q-1)/q,)*2
    if 2*q <= cap:
        return ((q-1)/(cap-1),)*2
    def polynomial(z):
        return q + sum(z**i for i in range(1,cap-1)) - (q-1)*z**(cap-1)
    a,b = F(0),F(1)
    for k in range(bits):
        z = (a+b)/2
        slope = sum(i*z**(i-1) for i in range(1,cap-1))-(cap-1)*(q-1)*z**(cap-2)
        if slope > 0:
            a = z
        else:
            b = z
    low = max(polynomial(a),polynomial(b))
    high = q+sum(b**i for i in range(1,cap-1))-(q-1)*a**(cap-1)
    return (q-1)/high,(q-1)/low


def display(num,den):
    with localcontext() as ctx:
        ctx.prec=28
        return format(Decimal(num)/den,'.11g')


if __name__ == '__main__':
    import argparse, json
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows",type=json.loads)
    parser.add_argument("--ratio",type=F,required=True,help="External ceiling. The grid stops at 6 so ceilings >=6 return a zero retry lower limit.")
    parser.add_argument("--cap",type=int)
    opts=parser.parse_args()
    if opts.ratio<1 or not opts.rows or any(
            len(r)!=2 or any(type(x)!=int for x in r) or not 0<=r[1]<=r[0]
            for r in opts.rows):
        parser.error("Use ratio >= 1 and one [m,X] pair per interior total")
    m,x=zip(*opts.rows)
    num,_,den=binomial_sum(m,sum(x),opts.ratio)
    print("One-sided p",display(num,den))
    if opts.cap is not None:
        cut=crossing(m,sum(x))
        lower,_=bound(opts.cap,cut/opts.ratio)
        print("Grid endpoint",cut,"on [1,6] with step 1/10000")
        print("95% lower limit, rounded down to six places",
              str(Decimal(int(lower*10**6)).scaleb(-6)))
