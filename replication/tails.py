"""Certified inclusive tails for five interior totals.

Given three counts and the total, sum the last two strata by intervals.
This implementation uses Python integers and explicit binary searches.
"""
from bisect import bisect_left,bisect_right
from fractions import Fraction as F
from itertools import accumulate, product


def determinant(i,j,x,y,m):
    # i,j are numbered from 1
    return (6-i)*j*x*(m[j]-y)-(6-j)*i*y*(m[i]-x)


def support(t,n,theta,scale):
    # Floors of the tilted marginal probabilities. No normal approximation.
    p=F(t)/(t+theta*(6-t))
    a,b=p.numerator,p.denominator-p.numerator
    den=(a+b)**n
    k=b**n
    out={}
    for x in range(n+1):
        if k*scale>=den:
            out[x]=k*scale//den
        if x<n:
            k,r=divmod(k*(n-x)*a,(x+1)*b)
            assert r==0
    if not out:
        raise ValueError("Numerical support empty")
    assert len(out)==max(out)-min(out)+1
    return out


def conditional(margin,observed,theta,binomial_sum):
    """Conditional bounds for Max, Trend and their Bonferroni combination.

    theta is a positive common divisor of all odds, chosen for accuracy.
    The dependence on theta disappears on fixing the sum of failures.
    """
    scale=10**20
    m,x=(0,*margin),(0,*observed)
    h=sum(x)
    _,at,den=binomial_sum(margin,h,theta)
    p=[None]+[support(t,m[t],theta,scale) for t in range(1,6)]
    score=sum(t*x[t] for t in range(1,6))
    maximum=max(abs(determinant(i,j,x[i],x[j],m)) for i in range(1,6)
                for j in range(1,i))
    # For fixed x_i the determinant in reverse order increases with x_j.
    # Store the inclusive endpoints where the absolute value is strictly smaller.
    def cuts(i,u,j):
        values=[determinant(j,i,v,u,m) for v in p[j]]
        assert all(a<=b for a,b in zip(values,values[1:]))
        a=bisect_right(values,-maximum)
        b=bisect_left(values,maximum)
        return min(p[j])+a,min(p[j])+b-1

    cuts_map={(i,u,j):cuts(i,u,j) for i in range(1,4) for u in p[i]
              for j in range(i+1,6)}
    # Given the sum k of the last two cells, both the determinant and
    # negative weighted total are nondecreasing in cell four.
    pairs={}
    for k in range(min(p[4])+min(p[5]),max(p[4])+max(p[5])+1):
        start=max(min(p[4]), k-max(p[5]))
        end=min(max(p[4]), k-min(p[5]))
        indices=range(start,end+1)
        cdf=list(accumulate((p[4][j]*p[5][k-j] for j in indices),initial=0))
        values=[determinant(4,5,j,k-j,m) for j in indices]
        assert all(a<=b for a,b in zip(values,values[1:]))
        pairs[k]=(start,end,cdf,start+bisect_right(values,-maximum),
                  start+bisect_left(values,maximum)-1)

    strict=trend=mass=0
    bounds3=[(c,w,*cuts_map[3,c,4],*cuts_map[3,c,5]) for c,w in p[3].items()]
    for a,b in product(p[1],p[2]):
        # Fix the two smallest strata first. Accumulate counts in the
        # complement of the maximum tail and in the trend tail directly.
        (l,r)=cuts_map[1,a,2]
        admissible=l<=b<=r
        def both(j):
            A,B=cuts_map[1,a,j]
            C,D=cuts_map[2,b,j]
            return max(A,C),min(B,D)
        s,t=both(3)
        v,w=both(4)
        y,z=both(5)
        remain=h-a-b
        tot=inc=tr=0
        for c,weight,u4,v4,u5,v5 in bounds3:
            k=remain-c
            if k not in pairs:
                continue
            first,last,cdf,l4,r4=pairs[k]
            tot+=weight*cdf[-1]
            cutoff=a+2*b+3*c+5*k-score
            if cutoff<=last:
                tr+=weight*(cdf[-1]-cdf[max(0,cutoff-first)])
            if admissible and s<=c<=t:
                left=max(l4,u4,v,k-min(v5,z))
                right=min(r4,v4,w,k-max(u5,y))
                if left<=right:
                    inc+=weight*(cdf[right-first+1]-cdf[left-first])
        mult=p[1][a]*p[2][b]
        mass+=mult*tot
        strict+=mult*inc
        trend+=mult*tr
    # All retained table masses are lower bounds. The entire missing
    # fraction of the event sum(X)=h bounds either tail error.
    scale_factor=F(den,at*scale**5)
    lost=1-mass*scale_factor
    assert 0<=lost<=1
    out=[]
    for n in [mass-strict,trend]:
        value=n*scale_factor
        out.append((value,value+lost))
    out.append(tuple(min(F(1),2*min(a,b)) for a,b in zip(*out)))
    return out


def check(binomial_sum, exact):
    cases=0
    for m in [(0,0,0,0,0),(0,1,2,0,3),(2,)*5,(1,2,3,2,1),(2,1,0,1,4)]:
        for x in product(*(range(v+1) for v in m)):
            p=exact(list(zip(m,x)),enumerate_all=True)
            for (a,b),v in zip(conditional(m,x,1+cases%4,binomial_sum),p):
                assert a<=v<=b and b-a<F(1,10**9)
            cases+=1
    print("Complete small-table comparisons",cases)
