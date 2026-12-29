import numpy as np, itertools, math
from scipy.special import gammaln
PI=math.pi
lB=lambda r: 2*gammaln(r/2+1)-gammaln(r+2)     # log int t^(r/2)(1-t)^(r/2) dt
def children(pa): return {i:[j for j in range(len(pa)) if i in pa[j]] for i in range(len(pa))}
def bounds(pa):
    ch=children(pa); L=U=0.
    for i,p in enumerate(pa):
        m=2**len(p); a=-1+sum(2.**(len(pa[j])-len(p)-1) for j in ch[i]); b=-1+sum(2.**(len(pa[j])-len(p)-1) for j in ch[i] if set(p)<=set(pa[j]))
        L+=m*lB(a); U+=m*lB(b)
    return L,U
def joint_terms(pa,th):
    """th: list of arrays (S, 2^|pa|). returns log of prod_{i,r} sqrt(P(pa_i=r)) for each sample"""
    n=len(pa); S=th[0].shape[0]; X=np.array(list(itertools.product((0,1),repeat=n)))
    P=np.ones((S,len(X))); out=np.zeros(S)
    idx=[sum(X[:,q]<<(len(p)-1-k) for k,q in enumerate(p)) if p else np.zeros(len(X),int) for p in pa]
    for i in range(n): t=th[i][:,idx[i]]; P*=np.where(X[:,i]==1,t,1-t)
    for i in range(n):
        for r in range(2**len(pa[i])):
            if pa[i]: out+=.5*np.log(np.maximum(P[:,idx[i]==r].sum(1),1e-300))
    return out
def mc(pa,S=400000,seed=0):
    """importance sampling: node i ~ Beta(e,e) with exponent halfway between the two bounds"""
    r=np.random.default_rng(seed); ch=children(pa); th=[]; lw=np.zeros(S)
    for i,p in enumerate(pa):
        a=-1+sum(2.**(len(pa[j])-len(p)-1) for j in ch[i]); b=-1+sum(2.**(len(pa[j])-len(p)-1) for j in ch[i] if set(p)<=set(pa[j])); e=(a+b)/4+1
        t=np.clip(r.beta(e,e,size=(S,2**len(p))),1e-12,1-1e-12); th.append(t)
        lw+=(-.5*np.log(t*(1-t))-(e-1)*np.log(t*(1-t))+2*gammaln(e)-gammaln(2*e)).sum(1)
    lw+=joint_terms(pa,th); M=lw.max(); w=np.exp(lw-M); return M+math.log(w.mean()), w.std()/w.mean()/math.sqrt(S)
if __name__=='__main__':
    C=lambda n:[tuple(range(i)) for i in range(n)]; Ln=lambda n:[()]+[(i,) for i in range(n-1)]; E=lambda n:[()]+[(0,)]*n; Co=lambda n:[()]*n+[tuple(range(n))]
    exact={**{f'complete {n}':(C(n),2**(n-1)*math.log(PI)-gammaln(2**(n-1))) for n in (2,3,4)},**{f'star 1+{n}':(E(n),2*n*math.log(PI)+lB(n-1)) for n in (2,3,5)},**{f'collapse {n}+1':(Co(n),2**n*math.log(PI)+n*lB(2**(n-1)-1)) for n in (2,3)},**{f'line {n}':(Ln(n),math.log(4)+(3*n-4)*math.log(PI/2)) for n in (3,4,5,6)}}
    print('name  paper  Monte Carlo(+-rel)  L  U  sqrt(LU)')
    for k,(pa,v) in exact.items(): l,u=bounds(pa); m,e=mc(pa); print(f"{k:14s} {math.exp(v):11.5f} {math.exp(m):11.5f} (+-{e:.4f}) {math.exp(l):10.4f} {math.exp(u):10.4f} {math.exp((l+u)/2):10.4f}")
    r=np.random.default_rng(1); er=[]
    for t in range(25):
        n=int(r.integers(4,8)); pa=[tuple(sorted(r.choice(i,size=min(i,int(r.integers(0,4))),replace=False).tolist())) if i else () for i in range(n)]
        l,u=bounds(pa); m,e=mc(pa,100000,t); er.append((m-l,u-m,(l+u)/2-m,e,sum(2**len(p) for p in pa)))
    er=np.array(er); print('random nets: L<=V',(er[:,0]>-3*er[:,3]).sum(),'V<=U',(er[:,1]>-3*er[:,3]).sum(),'of 25; error of sqrt(LU) in bits: mean',round(er[:,2].mean()/math.log(2),3),'worst',round(abs(er[:,2]).max()/math.log(2),3),'worst MC err',er[:,3].max().round(3))
