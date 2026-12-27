"""Reconstruct the logged archive, check the algebra and report the audit."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from random import Random
from runpy import run_path


def load(name):
    return run_path(str(Path(__file__).with_name(name+'.py')))


ceiling = load("ceiling")
binomial_sum, bound = (ceiling[key] for key in ("binomial_sum","bound"))
population = load("population")
tails = load("tails")


def check_coefficients():
    rng=Random(79108)
    cases=0
    for r in range(1,9):
        for _ in range(14):
            m=[rng.randint(0,5) for _ in range(r)]
            ratio=F(rng.randrange(5,241),rng.randrange(1,32))
            direct=[F(1)]
            for t,n in enumerate(m,1):
                p=t/(t+ratio*(r+1-t))
                for i in range(n):
                    direct=[(1-p)*x+p*y for x,y in zip(direct+[0],[0]+direct)]
            for h,x in enumerate(direct):
                below,at,den=binomial_sum(m,h,ratio)
                assert F(at,den)==x and F(below,den)==sum(direct[:h+1])
                cases+=1
    print('Convolution comparisons',cases)


def check_envelope():
    # At the computed lower endpoint every possible retry budget must
    # respect q. Check the exact upper bracket against a near maximiser.
    cases=0
    for cap in range(2,13):
        for q in [F(1),F(5,4),F(cap,2),F(3,2),F(2),F(3),F(5),F(9)]:
            d,upper=bound(cap,q)
            assert 0<=d<=upper<1 and upper-d<F(1,10**12)
            if cap==2:
                assert d==(q-1)/q
            if 2*q<=cap:
                assert d==(q-1)/(cap-1)
            for i in range(1,40):
                z=F(i,40)
                for k in range(2,cap+1):
                    f=z-d*(z-z**k)
                    assert (1-f)*z<=q*f*(1-z)
                    cases+=1
            # Displacing d upward must yield an interior point where the
            # inequality fails (include points near either limiting endpoint).
            greater=d+F(1,5000)
            assert greater<1
            def violates(z):
                f=z-greater*(z-z**cap)
                return (1-f)*z>q*f*(1-z)
            assert any(violates(z) for z in [F(1,1000000),F(999999,1000000)]+
                       [F(i,500) for i in range(1,500)])
    print('Envelope checks',cases)


def check_pairs():
    checked=known=0
    for z,cap,e in product([F(i,32) for i in range(33)],range(2,13),
                           [F(1,20),F(1,10),F(1,4),F(1,2)]):
        b=[(1-e)*e**j for j in range(cap-1)]+[e**(cap-1)]
        null=(1-e)*z/(1-e*z)
        shift=e**cap*z**(cap-1)/(1-e*z)
        assert 0<=shift<=2*e**cap
        for adapted in (False,True):
            if adapted:
                b[0]-=shift
                b[1]+=shift
            f=sum(v*z**j for j,v in enumerate(b,1))
            assert min(b)>=0 and sum(b)==1
            if adapted:
                assert f==null
            tx=(1-z,z-f,f)
            ref=(1-null,0,null)
            assert min(tx)>=0 and sum(tx)==1
            assert sum(abs(x-y) for x,y in zip(tx,ref))/2==z-null<=e
            for ratio in (1,F(5,3),3):
                assert ratio*(z-f)/(ratio+(1-ratio)*f)>=(1-b[0])*z*(1-z)
            checked+=1
    for z,d,ratio in product([F(i,32) for i in range(1,32)],
                             [F(i,12) for i in range(13)], [1,F(5,3),2,3,10]):
        f=z-d*z*(1-z)
        D=ratio+(1-ratio)*f
        g,h=f/D,z/(ratio+(1-ratio)*z)
        assert (g-h)**2/(h*(1-h))==ratio*d*d*z*(1-z)/D**2<=ratio*d*d/4
        tv=(abs(ratio*(1-z)/D-(1-h))+ratio*(z-f)/D+abs(g-h))/2
        assert tv==ratio*(z-f)/D<=ratio*d/4
        known+=1
    print('Logged hard pairs',checked,'known-ratio pairs',known)


def chance(n,k,m):
    return 1-F(comb(n-k,m),comb(n,m))


def logging():
    for n in range(1,26):
        for k in range(n+1):
            absent=F(1)
            for m in range(n+1):
                assert 1-absent==chance(n,k,m)
                if m<n:
                    absent*=F(max(0,n-k-m),n-m)
    print('Without-replacement checks through n=25')
    e=F(1,10)
    z=[F(2*i+1,64) for i in range(32)]
    b=[(1-e)*e**j for j in range(4)]+[e**4]
    f=[sum(w*q**i for i,w in enumerate(b,1)) for q in z]
    g=[(1-e)*q/(1-e*q) for q in z]
    print('Midpoint dispersion for logs',sum(x*(1-x) for x in z)/32)
    for law,curve in [('geometric',f),('cancelled',g)]:
        hit=sum(x-y for x,y in zip(z,curve))/32
        k=1
        while (1-hit)**k>F(1,20):
            k+=1
        print(law,'mean hit',float(hit),'chance by 14',float(1-(1-hit)**14),
              'first m at 95%',k)
    print('False log signals (m=14, eta=0.005)',float(1-F(199,200)**14))


def archive():
    paths,samples=load("verify")["algorithm"]()
    assert paths==population["paths"]()
    for d,cells,conversions,n in samples:
        assert sum(t[0] for t in cells)==n
        print('d',d,'cells',cells)
        m,x=zip(*cells[1:-1])
        h=sum(x)
        print('h',h,'fresh runs',5*n)
        obs=tails["conditional"](m,x,5 if d else 2,binomial_sum)
        for key,(a,b) in zip(['max','trend','both'],obs):
            # Verify a single unambiguous rounded value and a rigorous enclosure.
            assert b-a<F(1,10**15) and round(a,10)==round(b,10)
            print(key,format(float(round(a,10)),'.10f'),'width',format(float(b-a),'.4g'))
        cut=ceiling['crossing'](m,h)
        a,b,den=binomial_sum(m,h,cut)
        assert 20*a<=den
        a,b,den=binomial_sum(m,h,cut+F(1,10000))
        assert 20*a>den
        print('5% crossing',float(cut),float(cut+F(1,10000)))
        for ratio in (2,3,5):
            num,_,den=binomial_sum(m,h,ratio)
            print('L',ratio,'p',ceiling['display'](num,den),'complement',
                  ceiling['display'](den-num,den))
            print('lower endpoints for caps 2,5,10',
                  *(f'{float(bound(M,cut/ratio)[0]):.9f}' for M in (2,5,10)))
        if not d:
            assert not conversions
            continue
        mu=population['visible'](F(2,5),2)[1]
        print('visible conversion probability in population',float(mu))
        for s in (1,7,8,13,14,20):
            print('m',s,'fixed',float(chance(n,conversions,s)),
                  'new',float(1-(1-mu)**s))
        for target in (F(4,5),F(19,20)):
            k=next(s for s in range(n+1) if chance(n,conversions,s)>=target)
            print('first sample size at',target,k)


if __name__=='__main__':
    check_coefficients()
    check_envelope()
    check_pairs()
    logging()
    tails["check"](binomial_sum,load("audit")["test"])
    archive()
