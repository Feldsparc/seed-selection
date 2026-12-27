"""Exact moment witnesses and independent checks, using the standard library."""
from fractions import Fraction as F
from itertools import product, permutations
from math import comb, factorial, ceil, log, sqrt
from random import Random
from pathlib import Path
import subprocess
import csv


def solve(rows):
    """Fraction elimination on a rectangular, possibly overidentified system."""
    rows = [list(map(F, r)) for r in rows]
    n = len(rows[0])-1
    for i in range(n):
        k = max(range(i, len(rows)), key=lambda k: abs(rows[k][i]))
        assert rows[k][i]
        rows[i], rows[k] = rows[k], rows[i]
        for j in range(i+1, len(rows)):
            scale = rows[j][i]/rows[i][i]
            rows[j] = [a-scale*b for a, b in zip(rows[j], rows[i])]
    assert not any(any(row) for row in rows[n:])
    x = [F(0)]*n
    for i in reversed(range(n)):
        x[i] = (rows[i][-1] - sum(v*y for v, y in zip(rows[i][:-1], x)))/rows[i][i]
    return x


def pgf(b, z):
    return sum(p*z**j for j,p in enumerate(b,1))


def report(b, ratio, z):
    f = pgf(b,z)
    return f/(f+ratio*(1-f))


def witness(m, detection, change):
    r = m-1 if detection else 2*m-2
    k = m+1 if detection else 3*m-1
    grid = [F(i,k+1) for i in range(1,k+1)]
    # Use Bernstein rather than raw moments for the orthogonality equations.
    tests = [[z**j*(1-z)**(m-2-j) for z in grid] for j in range(m-1)]
    if detection:
        left, right = F(1), F(10,9)
        rows = [[sum(t*(right+(1-right)*z)*z**j for t,z in zip(phi,grid))
                 for j in range(1,m+1)]+[sum(t*z for t,z in zip(phi,grid))]
                for phi in tests]
        b = solve(rows+[[1]*(m+1)])
        b2 = [F(1)]
    else:
        left, right = F(3,2), F(3,2)+change
        b = [F(1,m)]*m
        mu = [report(b,left,z) for z in grid]
        rows = [[sum(t*(1+(right-1)*y)*z**j for t,z,y in zip(phi,grid,mu))
                 for j in range(1,m+1)]+[sum(t*right*y for t,y in zip(phi,mu))]
                for phi in tests]
        b2 = solve(rows+[[1]*(m+1)])
    assert min(b+b2)>0 and sum(b)==sum(b2)==1 and b[0]!=b2[0]

    def matrix(R, p, ratio):
        def entry(z,y,j):
            g=report(p,ratio,z)
            return (g if y else 1-g)*comb(R,j)*z**j*(1-z)**(R-j)
        return [[entry(z,y,j) for z in grid] for y,j in product((0,1),range(R+1))]

    target = [sum(row)/k for row in matrix(r,b,left)]
    A = matrix(r,b2,right)
    # Use every cell directly. No moment recurrence to infer missing rows.
    h=solve([row+[rhs] for row,rhs in zip(A,target)])
    assert sum(h)==1
    if min(h)<=0:
        return None, float(min(h))
    assert all(sum(a*x for a,x in zip(row,h))==rhs for row,rhs in zip(A,target))
    tv = sum(abs(sum(u)/k - sum(a*x for a,x in zip(v,h)))
             for u,v in zip(matrix(r+1,b,left),matrix(r+1,b2,right)))/2
    assert tv>0
    return float(abs(b[0]-b2[0])),float(tv)


def positive(gram, c):
    """Exact positive definiteness by integer fraction-free elimination."""
    scale = c.denominator
    # The Gram entries have denominators dividing a common integer D.
    D=max(q.denominator for row in gram for q in row)
    from math import lcm
    for row in gram:
        D=lcm(D,*(q.denominator for q in row))
    A=[[int(D*scale*(v-(c if i==j else 0))) for j,v in enumerate(row)]
       for i,row in enumerate(gram)]
    previous=1
    for j in range(len(A)):
        pivot=A[j][j]
        if pivot<=0:
            return False
        for k in range(j+1,len(A)):
            for l in range(j+1,len(A)):
                A[k][l]=(pivot*A[k][l]-A[k][j]*A[j][l])//previous
        previous=pivot
    return True


def dispersion(m,edge):
    grid=[F(2*j+1,64) for j in range(32)]
    if edge:
        grid=[z/50 if z<F(1,2) else 1-(1-z)/50 for z in grid]
    moments=[sum((1-z)*z**j for z in grid)/32 for j in range(1,2*m)]
    gram=[moments[i:i+m] for i in range(m)]
    scale=F(1)
    while not positive(gram,scale):
        scale/=10
    a,b=10000,100000
    while b-a>1:
        mid=(a+b)//2
        if positive(gram,scale*mid/10000):
            a=mid
        else:
            b=mid
    return float(scale*a/10000),float(scale*b/10000)


def exact_small():
    # Fixed totals, enumerate every conditional table and upper tail.
    masses={}
    m=(3,4,5)
    for x in product(*(range(q+1) for q in m)):
        if sum(x)!=6:
            continue
        w=F(1)
        for t,(n,y) in enumerate(zip(m,x),1):
            w*=comb(n,y)*F(t,4-t)**y
        v,trend=scores(m,x)
        masses[x]=(w,v,trend)
    out=[F(0)]*3
    total=sum(w for w,v,t in masses.values())
    for x,(w,v,t) in masses.items():
        p=sum(u for u,a,b in masses.values() if a>=v)/total
        q=sum(u for u,a,b in masses.values() if b>=t)/total
        for j,z in enumerate((p,q,2*min(p,q))):
            if z<=F(1,20):
                out[j]+=w/total
    assert max(out)<=F(1,20)
    print('conditional null rejection fractions, totals (3,4,5), h=6:',*out)


def scores(m,x):
    r=len(m)
    a=[(r-j)*k for j,k in enumerate(x)]
    b=[(j+1)*(q-k) for j,(q,k) in enumerate(zip(m,x))]
    v=max(abs(i*l-j*k) for i,j in zip(a,b) for k,l in zip(a,b))
    return v,-sum(j*k for j,k in enumerate(x,1))


def moment(m,x,n,cap):
    r=len(m)
    h=(1+3)*sqrt(log(4*min(cap,r)/.05)/(2*n))
    low,high=1,3
    for j in range(min(r,cap)):
        u=v=0
        for t,(q,k) in enumerate(zip(m,x),1):
            u+=k*(comb(t-1,j)/comb(r,j)-comb(t-1,j+1)/comb(r,j+1))
            v+=(q-k)*comb(t,j+1)/comb(r,j+1)
        if u<=1e-10:
            if v>n*h:
                return True
        else:
            low=max(low,(v-n*h)/u)
            high=min(high,(v+n*h)/u)
    return low>high


def test_binary(exe):
    rng=Random(2986)
    cases=[(2,17,2,[7,10],[3,6])]
    for r in (3,5,20):
        for _ in range(40):
            m=[rng.randrange(1,250) for i in range(r)]
            x=[rng.randrange(q+1) for q in m]
            cases.append((r,sum(m),rng.randint(1,24),m,x))
    payload=''.join(' '.join(map(str,[r,n,c,2]+[a for p in zip(m,x) for a in p]))+'\n'
                    for r,n,c,m,x in cases)
    lines=subprocess.check_output([str(exe),'probe'],input=payload,text=True).splitlines()
    assert len(lines)==len(cases)
    for (r,n,c,m,x),line in zip(cases,lines):
        v,t,b,*hist=map(int,line.split())
        assert (v,t)==scores(m,x) and b==moment(m,x,n,c)
        if r==2:
            weights=[comb(7,i)*comb(10,9-i)*4**(7-i) for i in range(8)]
            assert sum(hist)==100000
            err=max(abs(h/100000-w/sum(weights)) for h,w in zip(hist,weights))
            assert err<.008
            print(f'conditional sampler max error vs exact law: {err:.6f}')
    print('score and residual checks:',len(cases))


def trial(order):
    """True when greedy matching fails to cover the even path."""
    used=set()
    for j in order:
        if j not in used and j+1 not in used:
            used.update((j,j+1))
    return len(used)!=len(order)+1


def algorithm():
    success=[F(1)]
    for j in range(1,12):
        success.append(sum(success[k]*success[j-1-k] for k in range(j))/(2*j-1))
        if j<=4:
            good=sum(not trial(order) for order in permutations(range(2*j-1)))
            assert success[j]==F(good,factorial(2*j-1))
    # Complete frame. One graph drawn uniformly on 2j vertices for j=2,...,11.
    rng=Random(41179)
    p=[1-z for z in success[2:]]
    def one(size):
        edges=list(range(2*size-1))
        for i in reversed(range(1,len(edges))):
            j=int(rng.random()*(i+1))
            edges[i],edges[j]=edges[j],edges[i]
        return int(trial(edges))
    print('greedy matching failure range',*(f'{float(z):.6f}' for z in (p[0],p[-1])))
    archives=[]
    for d in (0,.4):
        cells=[[0,0] for _ in range(7)]
        n=20000
        offered=retried=improved=observed=first=last=k=0
        for _ in range(n):
            j=2+int(10*rng.random())
            b=5 if rng.random()<d else 1
            offered+=int(b>1)
            y0=y=one(j)
            retried+=int(y and b>1)
            for i in range(1,b):
                if not y:
                    break
                y=one(j)
            improved+=y0-y
            if rng.random()>=1/(1+y):
                continue
            observed+=1
            first+=y0
            last+=y
            fresh=sum(one(j) for _ in range(5))
            k+=fresh
            cells[y+fresh][0]+=1
            cells[y+fresh][1]+=y
        fail=sum((1-d)*float(z)+d*float(z)**5 for z in p)/10
        expected=fail/(2-fail)
        assert abs(last/observed-expected)<.02
        print('matching:',d,offered,retried,improved,observed,first,last,k,
              f'expected visible failure {expected:.6f}')
        archives.append((d,cells,improved,observed))
    return p,archives


def main(binary):
    for detection in (True,False):
        for m in range(2,6):
            for denom in (10**5,10**6,10**7):
                x,t=witness(m,detection,F(1,denom))
                if x is not None:
                    print('detect' if detection else 'recover',m,f'{x:.6g}',f'{t:.4g}')
                    break
                print('infeasible',m,denom,f'{t:.6g}')
            else:
                raise ArithmeticError('no valid construction')
    for m in (2,3,5,20):
        for d in (F(1,10),F(1,5)):
            for i in range(101):
                z=F(i,100)
                b=[(1-d)*d**j for j in range(m-1)]+[d**(m-1)]
                g=report([1],1/(1-d),z)
                assert pgf(b,z)-g==d**m*z**m*(1-z)/(1-d*z)
                shift=d**m*z**(m-1)/(1-d*z)
                b[0]-=shift
                b[1]+=shift
                assert min(b)>=0 and sum(b)==1 and pgf(b,z)==g
            q=F(2*m-1,2*m)
            chi=d**(2*m)*q**(2*m-1)*(1-q)/(1-d)
            print('necessary n',m,float(d),ceil(F(9,8)/chi))
    for m,edge in ((3,False),(5,False),(5,True),(20,False)):
        a,b=dispersion(m,edge)
        print(f'M={m} edge={edge} eigenvalue ({a:.5g},{b:.5g}]')
    exact_small()
    test_binary(binary)
    algorithm()


if __name__=='__main__':
    import sys
    main(Path(sys.argv[1]).resolve())
