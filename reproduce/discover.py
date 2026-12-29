"""Replay the three successful LP trials using the original sequence of random draws.

This is a focused replay. It skips optimization for the other trials and does
not need the supplied normals until it checks its answers at the end.
"""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var] = '1'
from itertools import product
from pathlib import Path
import math
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, vstack

REGIONS = ((np.arange(1,128)[:,None] >> np.arange(8)) & 1).astype(np.int16)
SIZE = REGIONS.sum(axis=1)
TRIALS = {2495:'R02',3282:'R03',3483:'R04'}

def stars(limit):
    w = np.array([a for a in product(range(limit+1),repeat=8)
                  if sum(a)>=2 and 2*max(a)<=sum(a) and sum(a)%2==0 and math.gcd(*a)==1],
                 dtype=np.int16)
    parts = w @ REGIONS.T
    return w, np.minimum(parts,w.sum(axis=1)[:,None]-parts)

def sample_rows():
    w, base = stars(1)
    scaled = np.rint(120 * np.linalg.inv(base)).astype(np.int64)
    if not np.array_equal(base @ scaled, 120 * np.eye(127, dtype=np.int64)):
        raise ArithmeticError("Star basis inversion failed")
    lift = scaled[:, w.sum(axis=1) > 2].astype(float)
    _, tests = stars(2)
    B = tests @ lift
    inequalities = csc_matrix(-B[B.min(axis=1)<0])
    rng = np.random.RandomState(0)
    # The original run first generated random star weights for a secondary screen.
    rng.randint(0,8,(16000,8))
    for trial in range(1,max(TRIALS)+1):
        alpha = rng.uniform(.1,2.0)
        obj = rng.randn(127)-alpha*((SIZE==3)|(SIZE==4))
        allow = rng.choice(np.flatnonzero((SIZE>=3)&(SIZE<=5)),rng.randint(18,45),False)
        if trial not in TRIALS:
            continue
        nonpositive = lift[np.setdiff1d(np.arange(127),allow)]
        A = vstack([inequalities,nonpositive])
        res = linprog(obj @ lift,A,np.zeros(A.shape[0]),np.ones((1,99)),[1],
                      bounds=(0,None),options={'presolve':False},method='highs-ds')
        if not res.success:
            raise RuntimeError(res.message)
        z = lift @ res.x
        y = np.rint(4*z/abs(z.sum())).astype(int)
        y //= np.gcd.reduce(y)
        side = lambda sign: sorted([''.join(a for a,b in zip('ABCDEFG',region) if b)
                             for region,val in zip(REGIONS,y) if val==sign],key=lambda t:(len(t),t))
        if max(abs(y))!=1 or (len(side(1)),len(side(-1)))!=(11,13):
            raise ValueError('Different LP output. Check NumPy, SciPy and HiGHS versions.')
        yield TRIALS[trial]+' '+' '.join(side(1))+' >= '+' '.join(side(-1))

if __name__=='__main__':
    found = list(sample_rows())
    print(*found,sep='\n')
    expected = Path(__file__).with_name('seeds.txt').read_text().splitlines()
    if found != expected:
        raise ValueError('Inconsistent trial output. Check solver versions.')
    print('All three LP normals reproduced.')
