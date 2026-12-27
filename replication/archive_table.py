"""Build Table 2 from the regenerated fixed archives and repeated experiments."""
from ast import literal_eval
from decimal import Decimal
from pathlib import Path
import csv


def sources(path):
    current={}
    out=[]
    for line in path.read_text().splitlines():
        toks=line.split()
        if line.startswith('d '):
            current={'cells':literal_eval(line.partition(" cells ")[2])[1:-1]}
            out.append(current)
        elif toks[0] in ('h','max','trend','both'):
            current[toks[0]]=toks[1]
        elif toks[0]=='L':
            current["L"+toks[1]]=Decimal(toks[3])
    return out


def pvalue(p):
    if p<Decimal("1e-4"):
        s,e=format(p,'.2E').split('E')
        return '$'+s+'\\times10^{'+str(int(e))+'}$'
    if p>Decimal(".99995"):
        return r'$>0.9999$'
    return format(p,'.4f')


def tabulate():
    base=Path(__file__).resolve().parent
    samples=sources(base/'archives.txt')
    assert len(samples)==2
    rows=[r'\begin{tabular}{lrrrrrr}',r'\toprule']
    names=['One','Retry']
    def add(row):
        rows.append(' & '.join(map(str,row))+r' \\')
    def panel(title):
        rows.append(r'\multicolumn{7}{@{}l}{\textit{'+title+r'}} \\')
    panel('A. Counts by total failures')
    add(['Archive',*(f'$t={j}$' for j in range(1,6)),'$h$'])
    for name,obs in zip(names,samples):
        assert sum(x for m,x in obs["cells"])==int(obs["h"])
        add([name,*(f'({m},{x})' for m,x in obs['cells']),obs['h']])
    rows.append(r'\addlinespace[1em]')
    panel('B. Inclusive $p$-values in each archive')
    add(['Archive','Cross','Trend','Both',r'$p_2$',r'$p_3$',r'$p_5$'])
    for name,obs in zip(names,samples):
        add([name,*(format(Decimal(obs[x]),'.4f') for x in ('max','trend','both')),
             *(pvalue(obs[x]) for x in ['L2','L3','L5'])])
    rows.append(r'\addlinespace[1em]')
    panel('C. Percentage rejecting in repeated samples')
    add(['Law',r'$\lambda$','Cross','Trend','Both','Known','Ceiling 3'])
    with (base/'matching.csv').open() as f:
        powers=list(csv.DictReader(f))
    assert len(powers)==3
    for name,row in zip(['One','Retry','One'],powers):
        assert row['repeats']=='10000' and row['draws']=='999'
        add([name,row['lambda'],*(format(Decimal(row[x])/100,'.2f')
            for x in ['cross','trend','both','known','L3'])])
    rows.extend([r'\bottomrule',r'\end{tabular}'])
    return '\n'.join(rows)+'\n'


if __name__=='__main__':
    print(tabulate(),end='')
