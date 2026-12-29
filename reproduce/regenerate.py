"""Rebuild certificates from seeds.txt. Uses NumPy and g++ on Linux."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[v]='1'
import numpy as np
from itertools import product

S=np.arange(1,128)
bits=((S[:,None]>>np.arange(8))&1).astype(np.int16)
def E(W):
 W=np.array(W,dtype=np.int16)
 v=W @ bits.T
 return np.minimum(v,W.sum(1)[:,None]-v)
def W0(w):
 return np.array([a for a in product(range(w+1),repeat=8) if sum(a)>=2 and 2*max(a)<=sum(a) and sum(a)%2==0 and np.gcd.reduce(a)==1],dtype=np.int16)
import json,subprocess
from pathlib import Path
def reg(x):return ''.join('ABCDEFG'[i] for i in range(7) if (x>>i)&1)
def split(v):
 ret=[]
 for s in (1,-1):
  ret.append(sorted([(reg(int(k+1)),int(s*v[k]))for k in np.flatnonzero(s*v>0)],key=lambda p:(len(p[0]),p[0])))
 return ret
def expr(v):
 return ' >= '.join(' + '.join((str(a)+'*' if a>1 else '')+s for s,a in side) for side in split(v))
def boundary(v):
 lhs,rhs=split(v)
 def expandL(side):
  L=[z for z,a in side for _ in range(a)]
  return [sum((c in z)<<k for k,z in enumerate(L)) for c in "ABCDEFGO"],len(L)
 X,m=expandL(lhs);Y,n=expandL(rhs)
 return f"{m} {n}\n"+''.join(f"{x} {y}\n" for x,y in zip(X,Y))
def rankselect(A,limit=126,p=1009):
    tmp=A.astype(np.int64)
    rows=[]
    for i in range(tmp.shape[1]):
        inds=np.flatnonzero(tmp[:,i])
        if not len(inds):continue
        j=inds[0];rows.append(j)
        if len(rows)==limit:break
        v=(tmp[j]*pow(int(tmp[j,i]),-1,p))%p
        tmp[inds,i:]=(tmp[inds,i:]-tmp[inds,i,None]*v[None,i:])%p
    return np.array(rows,dtype=int)


import sys
tags=['R02','R03','R04']
def build(rows,folder):
    sub=Path(folder)/'submission'
    sub.mkdir(exist_ok=True,parents=True)
    wt=sorted(W0(2).tolist(),key=lambda w:(sum(w),w))
    WW=np.array(wt)
    Z=E(WW)
    facets=[]
    for tag,v in zip(tags,rows,strict=True):
        lhs,rhs=split(v)
        m,n=[sum(a for s,a in L)for L in (lhs,rhs)]
        print(tag,m,n,expr(v),flush=True)
        assert m==11 and n==13 and len(lhs)==m and len(rhs)==n
        for seed in range(10):
            res=subprocess.run([str(solver),str(sub/(tag+'.map')),str(seed),'15'],text=True,input=boundary(v),capture_output=True)
            if res.returncode==0:break
        else: raise RuntimeError('No map')
        print('map seed',seed)
        assert (sub/(tag+'.map')).stat().st_size==4096
        tight=(Z @ v)==0
        assert (Z @ v).min()>=0
        K=rankselect(Z[tight])
        W=WW[tight][K]
        if len(K)!=126:
            W3=W0(3);Z3=E(W3)
            T=(Z3 @ v)==0
            assert (Z3 @ v).min()>=0
            K=rankselect(Z3[T]);W=W3[T][K]
        print('rank',len(K),'max edge',W.max())
        assert len(K)==126
        graphs=[[['s',c,int(a)]for c,a in zip('ABCDEFGO',w) if a]for w in W]
        obj={'graphs':graphs};(sub/(tag+'_graphs.json')).write_text(json.dumps(obj,separators=(',',':'))+'\n')
        facets.append(dict(name=tag,lhs=lhs,rhs=rhs,map_file=tag+'.map',graphs_file=tag+'_graphs.json'))
    (sub/'facets.json').write_text(json.dumps({'facets':facets},indent=2)+'\n')

if __name__=='__main__':
    here=Path(__file__).resolve().parent
    out=here/'regenerated'
    out.mkdir(exist_ok=True)
    solver=out/'contract'
    subprocess.run(['g++','-std=c++17','-O3',str(here/'contract.cpp'),'-o',str(solver)],check=True)
    rows=[]
    for tag,line in zip(tags,(here/'seeds.txt').read_text().splitlines(),strict=True):
        name,termspec=line.split(' ',1)
        if name!=tag: raise ValueError('seed order')
        v=np.zeros(127,dtype=int)
        for side,sign in zip(termspec.split(' >= '),(1,-1),strict=True):
            for cut in side.split():
                v[sum(1<<'ABCDEFG'.index(c) for c in cut)-1]+=sign
        rows.append(v)
    build(rows,out)
    import shutil
    original=here.parent/'submission'
    shutil.copyfile(original/'report.md',out/'submission'/'report.md')
    shutil.copyfile(here.parent/'verify.py',out/'verify.py')
    for source in sorted(original.iterdir()):
        f=out/'submission'/source.name
        print(f.name,'identical' if source.read_bytes()==f.read_bytes() else 'different bytes, rechecking')
    subprocess.run([sys.executable,'-IB',str(out/'verify.py')],check=True)
