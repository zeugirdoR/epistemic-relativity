import numpy as np, math, sys
from fractions import Fraction as Fr
from average_curvature import run, setup
from pointwise_curvature import ricci, metric_fn
from multiprocessing import Pool
N={'complete 3':[(),(0,),(0,1)],'complete 4':[(),(0,),(0,1),(0,1,2)],'1>3<2, 123>4':[(),(),(0,1),(0,1,2)],'12>3,12>4,1>2,1>5':[(),(0,),(0,1),(0,1),(0,)],'1>2,12>3,1>4':[(),(0,),(0,1),(0,)],'D4':[(),(),(0,1),(0,1)],'star 4':[(),(0,),(0,),(0,)],'5 parents':[()]*5+[(0,1,2,3,4)]}
def m(pa): return [sum(Fr(2)**(len(q)-len(p)-1) for q in pa if i in q) for i,p in enumerate(pa)]
def avgR(pa):
    M=m(pa); c=lambda x: Fr(0) if x==0 else Fr(3,2) if x==1 else x/2; out=Fr(0)
    for k,p in enumerate(pa):
        t=c(M[k])
        if t:
            for i in p: t*=4*M[i]/(M[i]-1)
        out+=t
    return out
def pointR(pa,phi):
    n,X,idx,d,node,MM=setup(pa); t=np.sin(phi)**2; P=np.ones((len(phi),len(X)))
    for i in range(n): u=t[:,idx[i]]; P*=np.where(X[:,i]==1,u,1-u)
    pi=P@MM.T; mk=np.array([float(x) for x in m(pa)])[node]; v=t*(1-t); return ((mk**2+mk/2-mk*(mk-1)/(4*v))/pi).sum(1)
if __name__=='__main__':
    r=np.random.default_rng(1)
    with Pool(12) as p:
        for nm,pa in N.items():
            d=metric_fn(pa)[1]; ph=r.uniform(.35,1.2,(4,d)); e=np.abs(ricci(pa,ph)/pointR(pa,ph)-1).max(); a,s=run(pa,20000 if d>20 else 40000,48,p)
            print(f'{nm:20s} d={d:2d} m={[str(x) for x in m(pa)]} pointwise formula vs metric: max rel. diff {e:.1e}  <R> formula {avgR(pa)} = {float(avgR(pa)):.4f}  simulated {a:.4f} +- {s:.4f}',flush=True)
