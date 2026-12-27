"""Regenerate the plot coordinate sets in Figure 1, rounded for display."""
from math import log10


def points():
    curves=[]
    for j in range(2):
        data=[]
        for i in range(101):
            z=i/100
            if i==0:
                odds=5/3
            elif i==100:
                odds=[2.6,1.6496][j]
            else:
                f=[.6*z+.4*z**5, sum(.6*.4**(k-1)*z**k for k in range(1,5))+.4**4*z**5][j]
                odds=z*(1-f)/((1-z)*f)
            data.append(f'({z:.2f},{odds:.6f})')
        curves.append(' '.join(data))
    for e in (.1,.2,.4):
        row=[]
        for m in range(2,11):
            height=2*.75**2*(1-e)/(e**(2*m)*(1-1/(2*m))**(2*m-1)/(2*m))
            row.append(f'({m},{log10(height):.5f})')
        curves.append(' '.join(row))
    return '\n'.join('\\def\\'+k+'{'+s+'}' for k,s in zip(
        ['fixedcurve','geocurve','smallshare','mediumshare','largeshare'],curves))+'\n'+additions()



def additions():
    from pathlib import Path
    from runpy import run_path
    from fractions import Fraction as F
    from math import comb
    import re
    base=Path(__file__).resolve().parent
    text=(base/'archives.txt').read_text()
    match=re.findall(r'matching: 0\.4 \d+ \d+ (\d+) (\d+)',text)
    c,n=map(int,match[0])
    cutoff=F(re.findall(r'5% crossing ([0-9.]+)',text)[1])
    limit=run_path(str(base/'ceiling.py'))['bound']
    values=[]
    def curve(name,series):
        path=' '.join(f'({float(x):.4f},{float(y):.7f})' for x,y in series)
        values.append('\\def\\'+name+'{'+path+'}\n')
    curve('logged',((m,1-F(comb(n-c,m),comb(n,m))) for m in range(41)))
    curve('logpoint',[(14,1-F(comb(n-c,14),comb(n,14)))])
    grid=[F(2*i+1,64) for i in range(32)]
    e=F(1,10)
    weights=[(1-e)*e**i for i in range(4)]+[e**4]
    hit=sum(z-sum(p*z**i for i,p in enumerate(weights,1)) for z in grid)/32
    curve('hard',((m,1-(1-hit)**m) for m in range(41)))
    for label,cap in [('five',5),('ten',10)]:
        curve(label,((F(i,20)-1,limit(cap,cutoff*20/i)[0]) for i in range(20,101)))
    return ''.join(values)


if __name__=='__main__':
    print(points(),end='')
