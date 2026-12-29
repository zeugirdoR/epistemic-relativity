"""<R> over the volume, by simulation, with exact derivatives of the metric. No formula from either paper is used."""
import numpy as np, itertools, math, sys
from multiprocessing import Pool
def setup(pa):
    n=len(pa); X=np.array(list(itertools.product((0,1),repeat=n))); off=np.cumsum([0]+[2**len(p) for p in pa])
    idx=np.array([off[i]+sum((X[:,q]<<(len(p)-1-k) for k,q in enumerate(p)),np.zeros(len(X),int)) for i,p in enumerate(pa)])
    d=int(off[-1]); node=np.concatenate([[i]*2**len(p) for i,p in enumerate(pa)]).astype(int)
    M=np.array([idx[node[j]]==j for j in range(d)],float)   # M[j,x]=1 if parents of node(j) are in configuration j
    return n,X,idx,d,node,M
def job(a):
    pa,S,seed=a; n,X,idx,d,node,M=setup(pa); r=np.random.default_rng(seed); ch={i:[j for j in range(n) if i in pa[j]] for i in range(n)}
    ex=np.array([-1+sum(2.**(len(pa[j])-len(pa[i])-1) for j in ch[i]) for i in range(n)])[node]/2+1
    ex=np.maximum(.5,ex*.75)                                # proposal: slightly wider than the lower-bound density
    t=np.clip(r.beta(ex,ex,size=(S,d)),1e-14,1-1e-14)
    P=np.ones((S,len(X)))
    for i in range(n): u=t[:,idx[i]]; P*=np.where(X[:,i]==1,u,1-u)
    pi=P@M.T                                                # S x d
    lw=(.5*np.log(np.maximum(pi,1e-300))-.5*np.log(t*(1-t))-(ex-1)*np.log(t*(1-t))).sum(1)
    R=np.zeros(S); s2=2*np.sqrt(t*(1-t)); c2=1-2*t          # theta'=sin2phi, theta''=2cos2phi
    for j in range(d):
        i=node[j]; sg=M[j]*np.where(X[:,i]==1,1.,-1.)       # dP/dtheta_j = P*( x/t - (1-x)/(1-t) ) on configuration j
        w=P*M[j]*np.where(X[:,i]==1,1/t[:,[j]],-1/(1-t[:,[j]]))
        dpi=w@M.T; Dl=dpi/pi; D=.5*Dl*s2[:,[j]]             # u_i=(1/2)log(4 pi_i)
        H=.5*(Dl*2*c2[:,[j]]-(Dl*s2[:,[j]])**2)
        D[:,j]=0;H[:,j]=0; S1=D.sum(1)
        R-=(2*H.sum(1)+2*(D**2).sum(1)+S1**2-(D**2).sum(1))/(4*pi[:,j])   # u_j,j=0 : pi_j never depends on theta_j
    return lw,R
def run(pa,S=100000,K=40,pool=None):
    o=pool.map(job,[(pa,S,s) for s in range(K)]); M=max(x[0].max() for x in o)
    A=np.array([[np.exp(l-M).sum(),(np.exp(l-M)*R).sum()] for l,R in o]); T=A.sum(0); m=T[1]/T[0]
    return m, np.std(A[:,1]/A[:,0])/math.sqrt(K)
if __name__=='__main__':
    star=lambda n:[()]+[(0,)]*n; line=lambda n:[()]+[(i,) for i in range(n-1)]; coll=lambda n,k=1:[()]*n+[tuple(range(n))]*k; comp=lambda n:[tuple(range(i)) for i in range(n)]
    T=[('complete 3',comp(3),'10.5','10.5'),('star, 3 nodes',star(2),'5/2','n/2 = 1'),('star, 4 nodes',star(3),'7/2','3/2'),('star, 5 nodes',star(4),'9/2','2'),('line, 3 nodes',line(3),'5/2',''),('line, 4 nodes',line(4),'7/2',''),('line, 5 nodes',line(5),'9/2',''),
       ('2 parents, 1 child',coll(2),'2',''),('3 parents, 1 child',coll(3),'6',''),('4 parents, 1 child',coll(4),'16',''),('5 parents, 1 child',coll(5),'-272',''),
       ('D4: 2 parents, 2 children',coll(2,2),'36/5',''),('2 parents, 3 children',coll(2,3),'',''),('diamond 1>2,1>3,23>4',[(),(0,),(0,),(1,2)],'',''),('1>2, 1>3, 2>3, 3>4',[(),(0,),(0,1),(2,)],'',''),('1>3,2>3,3>4',[(),(),(0,1),(2,)],'','')]
    with Pool(12) as p:
        for nm,pa,new,old in T:
            big=nm.startswith('5 par'); m,e=run(pa,20000 if big else 60000,48,p); print(f'{nm:28s} d={sum(2**len(q) for q in pa):3d}  simulated <R> = {m:9.4f} +- {e:.4f}   2026 paper: {new:6s} 2004: {old}',flush=True)
