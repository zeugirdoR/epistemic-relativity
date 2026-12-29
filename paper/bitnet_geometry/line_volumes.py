import numpy as np, math
# V(L_n) = int_0^1 T^(n-2)[pi^2](q) dq,  T[h](q)= int int dt ds /sqrt(t(1-t)s(1-s)) sqrt(q'(1-q')) h(q'), q'=(1-q)t+q s
def run(m,deg=60):
    x,w=np.polynomial.legendre.leggauss(m); a=(x+1)*math.pi/4; wa=w*math.pi/4; s=np.sin(a)**2; c=np.cos(a)**2
    k=np.arange(deg); q=(1-np.cos((2*k+1)*math.pi/(2*deg)))/2      # Chebyshev nodes on (0,1)
    xg,wg=np.polynomial.legendre.leggauss(80); qg=(xg+1)/2
    fit=lambda h: np.polynomial.chebyshev.Chebyshev.fit(q,h,deg-1,domain=[0,1])
    h=fit(np.full(deg,math.pi**2)); out=[float((wg/2*h(qg)).sum())]
    for n in range(3,9):
        v=[]
        for qq in q:
            Q=(1-qq)*s[:,None]+qq*s[None,:]; R=(1-qq)*c[:,None]+qq*c[None,:]
            v.append(4*wa@(np.sqrt(Q*R)*h(Q))@wa)
        h=fit(np.array(v)); out.append(float((wg/2*h(qg)).sum()))
    return out
A=run(120); B=run(240)
for n,(a,b) in enumerate(zip(A,B),2): e=4*(math.pi/2)**(3*n-4); print('line',n,'computed',f'{b:.8f}','(coarser grid',f'{a:.8f})','conjecture',f'{e:.8f}','ratio',f'{b/e:.9f}')
