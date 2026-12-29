"""Scalar curvature of zero-mean Gaussian DAG models, exact rational arithmetic at random points (metric from the information matrix)."""
import sympy as sp, random, sys, itertools
def metric(pa):
    n=len(pa); v=sp.symbols(f'v0:{n}',positive=True); a={}; par=[]
    for k,p in enumerate(pa):
        for j in p: a[j,k]=sp.Symbol(f'a{j}{k}')
    S=sp.zeros(n)
    for k in range(n):
        for l in range(k): S[l,k]=S[k,l]=sum(a[j,k]*S[l,j] for j in pa[k])
        S[k,k]=v[k]+sum(a[i,k]*a[j,k]*S[i,j] for i in pa[k] for j in pa[k])
    X=list(v)+[a[k] for k in a]; ix={x:i for i,x in enumerate(X)}; G=sp.zeros(len(X))
    for k in range(n): G[k,k]=1/(2*v[k]**2)
    for k in range(n):
        for i in pa[k]:
            for j in pa[k]: G[ix[a[i,k]],ix[a[j,k]]]=S[i,j]/v[k]
    return X,G.applyfunc(sp.expand),S
def scalar(X,G,pt):
    d=len(X); num=lambda M:M.subs(pt); g=num(G); gi=g.inv()
    D=[num(G.diff(x)) for x in X]; DD=[[None]*d for _ in X]
    for i in range(d):
        for j in range(i,d): DD[i][j]=DD[j][i]=num(G.diff(X[i]).diff(X[j]))
    # Christoffel of first kind and Riemann R_{abcd}
    C1=[[[ (D[j][i,k]+D[k][i,j]-D[i][j,k])/2 for k in range(d)] for j in range(d)] for i in range(d)]
    C2=[[[ sum(gi[i,m]*C1[m][j][k] for m in range(d) if gi[i,m]!=0) for k in range(d)] for j in range(d)] for i in range(d)]
    R=0
    for a in range(d):
        for b in range(d):
            for c in range(d):
                if gi[a,c]==0: continue
                for e in range(d):
                    if gi[b,e]==0: continue
                    r=(DD[b][c][a,e]+DD[a][e][b,c]-DD[a][c][b,e]-DD[b][e][a,c])/2+sum(C1[m][b][c]*C2[m][a][e]-C1[m][b][e]*C2[m][a][c] for m in range(d))
                    R+=gi[a,c]*gi[b,e]*r
    return sp.nsimplify(R)
nets={'chain 2':[(),(0,)],'collider 2':[(),(),(0,1)],'chain 3':[(),(0,),(1,)],'fork 1<2>3':[(),(0,),(0,)],'collider 3':[(),(),(),(0,1,2)],'chain 4':[(),(0,),(1,),(2,)],'fork, 3 children':[(),(0,),(0,),(0,)],'complete 3':[(),(0,),(0,1)],'diamond':[(),(0,),(0,),(1,2)],'0>1, 0>2, 1>3':[(),(0,),(0,),(1,)],'2 parents, 2 children':[(),(),(0,1),(0,1)],'collider then child':[(),(),(0,1),(2,)]}
from multiprocessing import Pool
def job(q):
    nm,s=q; pa=nets[nm]; r=random.Random(s); X,G,S=metric(pa); pt={x:sp.Rational(r.randint(1,9),r.randint(1,5))*(1 if str(x)[0]=='v' else r.choice((-1,1))) for x in X}
    R=scalar(X,G,pt); extra=''
    if nm=='chain 4': extra=' paper -9+v3/E[X3^2] = '+str(-9+pt[X[2]]/S[2,2].subs(pt))
    return nm,len(X),str(R),round(float(R),4),extra
if __name__=='__main__':
    with Pool(16) as p:
        for r in p.imap(job,[(n,s) for n in nets for s in range(3)]): print(*r,flush=True)
