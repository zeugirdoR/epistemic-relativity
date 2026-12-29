"""Scalar curvature of bitnets straight from the Fisher metric (no formula from either paper), and its volume average."""
import numpy as np, itertools, math, sys
def metric_fn(pa):
    n=len(pa); X=np.array(list(itertools.product((0,1),repeat=n))); off=np.cumsum([0]+[2**len(p) for p in pa])
    idx=[off[i]+sum((X[:,q]<<(len(p)-1-k) for k,q in enumerate(p)),np.zeros(len(X),int)) for i,p in enumerate(pa)]
    d=off[-1]
    def logf(phi):      # theta=sin^2 phi; g_jj = 4 pi_j ; returns log g_jj, shape (...,d)
        t=np.sin(phi)**2; P=np.ones(phi.shape[:-1]+(len(X),))
        for i in range(n): u=t[...,idx[i]]; P=P*np.where(X[:,i]==1,u,1-u)
        return np.stack([np.log(4*P[...,[r for r in range(len(X)) if idx[i][r]==j]].sum(-1)) for i in range(n) for j in range(off[i],off[i+1])],-1)
    return logf,d
def ricci(pa,phi,h=1e-3):
    """diagonal metric g_i=exp(2u_i): R = -sum_{i!=j} e^{-2u_j}[ 2 u_i,jj + 2 u_i,j^2 - 2 u_i,j u_j,j + sum_{k!=i,j} u_i,j u_k,j ]"""
    f,d=metric_fn(pa); U=lambda p: f(p)/2; u0=U(phi); R=np.zeros(phi.shape[:-1])
    for j in range(d):
        e=np.zeros(d); e[j]=h; a,b,c,g=U(phi+e),U(phi-e),U(phi+2*e),U(phi-2*e)
        D=(8*(a-b)-(c-g))/(12*h); H=(16*(a+b)-(c+g)-30*u0)/(12*h*h)
        o=[i for i in range(d) if i!=j]; S=D[...,o].sum(-1)
        R-=np.exp(-2*u0[...,j])*(2*H[...,o].sum(-1)+2*(D[...,o]**2).sum(-1)-2*S*D[...,j]+S**2-(D[...,o]**2).sum(-1))
    return R
star=lambda n:[()]+[(0,)]*n; line=lambda n:[()]+[(i,) for i in range(n-1)]; coll=lambda n:[()]*n+[tuple(range(n))]; comp=lambda n:[tuple(range(i)) for i in range(n)]
if __name__=='__main__':
    r=np.random.default_rng(0)
    print('pointwise tests (random interior points)')
    for name,pa in (('complete 2',comp(2)),('complete 3',comp(3))):
        _,d=metric_fn(pa); p=r.uniform(.3,1.2,(3,d)); print(' ',name,ricci(pa,p).round(5),'sphere value',d*(d-1)/4)
    for n in (1,2,3,4):
        _,d=metric_fn(star(n)); p=r.uniform(.3,1.2,(3,d)); v=(np.sin(p[:,0])*np.cos(p[:,0]))**2
        print('  star 1 +',n,ricci(star(n),p).round(5),'2004 formula',(n/2*(2*n+1-(n-1)/(2*v))).round(5))
    for n in (1,2,3,4,5):
        _,d=metric_fn(coll(n)); p=r.uniform(.3,1.2,(3,d)); v=(np.sin(p[:,:n])*np.cos(p[:,:n]))**2; b=2**(n-1)*(2**(n-1)-1)/4
        print('  collapsing star',n,'parents: a_n =',(ricci(coll(n),p)+b*(1/v).sum(1)).round(4),'my closed form n(4^(n-1)+2^(n-2)) =',n*(4**(n-1)+2.**(n-2)))
