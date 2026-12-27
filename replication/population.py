"""Construct the visible population table before simulation."""
from fractions import Fraction as F
from math import comb


def paths():
    # Count permutations yielding a perfect matching by conditioning on
    # the first edge. The remaining two suborders can interleave freely.
    from math import factorial
    good=[1,1]
    for size in range(2,12):
        sums=0
        for j in range(size):
            a=max(0,2*j-1)
            b=max(0,2*(size-1-j)-1)
            # Edges touching vertices already selected are inert but
            # remain as distinct elements in the original permutation.
            interleave=factorial(2*size-2)//(factorial(a)*factorial(b))
            sums+=good[j]*good[size-1-j]*interleave
        good.append(sums)
    return [1-F(good[j],factorial(2*j-1)) for j in range(2,12)]


def visible(d,ratio):
    weights=[F(0)]*12
    conversions=0
    for z in paths():
        f=(1-d)*z+d*z**5
        conversions+=ratio*(z-f)
        for k in range(6):
            p=comb(5,k)*z**k*(1-z)**(5-k)
            weights[2*k]+=ratio*(1-f)*p
            weights[2*k+1]+=f*p
    norm=sum(weights)
    return [v/norm for v in weights], conversions/norm


def designs():
    for i,(n,d,ratio) in enumerate([(12171,F(0),2),(13386,F(2,5),2),(12171,F(0),3)],1):
        p,_=visible(d,ratio)
        yield ' '.join(map(str,[i,n,ratio,*map(float,p)]))+'\n'


if __name__=='__main__':
    print(''.join(designs()),end='')
