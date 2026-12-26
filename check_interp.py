"""Exact enumeration for the cyclic-quotient Gauss interpolation lemma.
Python 3 and NumPy. No floating-point arithmetic or external tables."""
import itertools, json
from collections import Counter
import numpy as np
def check(p, levels):
    m=len(levels)
    n=[p**j for j in levels]
    den=max(n)*(2 if p==2 else 1)
    cols=[(i,j) for i in range(m) for j in range(i+1)]
    coeff_orders=[(2 if i==j and p==2 else 1)*min(n[i],n[j]) for i,j in cols]
    assert den<=128 and len(cols)<=10
    all_coeffs=itertools.product(*map(range,coeff_orders))
    outcomes=Counter()
    qdata=[]
    for t in range(levels[0]+1):
        d=p**t
        points=np.array(list(itertools.product(range(0,n[0],d),*map(range,n[1:]))),dtype=np.int32)
        X=points.T
        basis=np.array([(X[i]*X[j]*(den//c))%den for (i,j),c in zip(cols,coeff_orders)],dtype=np.int32)
        polar=[]
        for l in range(m):
            s=1 if l else d
            polar.append(np.array([(((i==l)*X[j]+(j==l)*X[i])*s*(den//c))%den for (i,j),c in zip(cols,coeff_orders)],dtype=np.int32))
        qdata.append((d,basis,polar))
    dim=int(np.prod(n))
    count=0
    witness=None
    while True:
        sample=list(itertools.islice(all_coeffs,192))
        if not sample:break
        C=np.array(sample,dtype=np.int32)
        S=[]; W=[]
        count+=len(C)
        for d,Q,P in qdata:
            # W = |U| V_t^2 and S = |U| S_t in the power basis modulo Phi_den.
            a=(C@Q)%den
            frequency=np.bincount((a+den*np.arange(len(C))[:,None]).ravel(),minlength=den*len(C)).reshape(len(C),p,den//p)
            S.append((frequency[:,:-1]-frequency[:,[-1]]).reshape(len(C),-1)*d)
            radical=np.logical_and.reduce([(C@z)%den==0 for z in P])
            W.append(radical.sum(axis=1)*d)
        for D in range(2,levels[0]+1):
            assert np.all((W[0]<=W[D])&(W[D]<=p**(2*D)*W[0]))
            for t in range(1,D):
                j=p**(2*t)*W[0]
                eq=(p**t*S[0]==S[D]).all(axis=1)
                pred=np.where((j<W[D])[:,None],p**t*S[0], np.where(((j>W[D])|eq)[:,None],S[D],0))
                assert (pred==S[t]).all()
                left=(S[0]==0).all(axis=1)
                right=(S[D]==0).all(axis=1)
                middle=(S[t]==0).all(axis=1)
                for mask,name in ((left&right,'both endpoints zero'),(left&~right,'left zero only'),(right&~left,'right zero only'),(~left&~right&middle,'interior extinction'),(~left&~right&~middle,'all nonzero')):
                    outcomes[name]+=int(mask.sum())
                    if name=='interior extinction' and mask.any() and witness is None:
                        i=np.flatnonzero(mask)[0]
                        witness=[sample[i],D,t]
    return dict(p=p,levels=levels,forms=count,comparisons=sum(outcomes.values()),cases=dict(outcomes),extinction_example=witness)
if __name__=='__main__':
    cases=[]
    for p,levels in [(2,[3]),(2,[4,4]),(2,[5,2]),(2,[3,2,1]),(2,[2,2,2]),(3,[2,2]),(3,[3,2,1]),(5,[2,1])]:
        r=check(p,levels)
        print(p,levels,r['forms'],r['comparisons'],r['cases'],flush=True)
        cases.append(r)
    print('Totals',sum(v['forms'] for v in cases),sum(v['comparisons'] for v in cases))
    with open('interpolation-check.json','w',encoding='utf-8') as out:
        json.dump(cases,out,indent=2,ensure_ascii=False)
