"""Replay the two rational points in the article's three-copy block families."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from check import rankpsd

def indices(pt,m,b,c):
    if pt:
        return list(range((b+c)%2,m+1,2))
    return [j for j in range(m//2+1) if (m-2*j)%3==0 and (2*j<m or (b+c)%2==0)]

def audit(path,chosen):
    rows={}
    for line in path.read_text().splitlines():
        *key,value=map(int,line.split())
        assert tuple(key) not in rows
        rows[tuple(key)]=value
    for pt in range(2):
        total=bad=0
        for a in range(16):
            for b in range(16-a):
                for c in range((15-a-b)//2+1):
                    m=15-a-b-2*c
                    J=indices(pt,m,b,c)
                    if not J:continue
                    A=[[0]*len(J) for _ in J]
                    for i,l in enumerate(J):
                        for j,h in enumerate(J[i:],i):
                            key=(pt,a,b,c,m,l,h)
                            if key not in rows:key=(pt,a,b,c,m,h,l)
                            A[i][j]=A[j][i]=rows.pop(key)
                    total+=1
                    bad+=rankpsd(A)<0
        print('point',chosen,'family',pt,'blocks',total,'failed',bad)
        assert total==(295,408)[pt] and ((bad==0)==(chosen==pt))
    assert not rows

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    with TemporaryDirectory() as work:
        exe=Path(work)/'three'
        subprocess.run(['g++','-std=c++17','-O2',root/'three.cpp','-lgmpxx','-lgmp','-o',exe],check=True)
        for t in (0,1):
            prefix=Path(work)/str(t)
            subprocess.run([exe,'15','3','15','0',prefix,'1',root/f'separate{t}.trial'],check=True,stderr=subprocess.PIPE)
            audit(prefix.with_suffix('.rows'),t)
