"""<R> of the line of 4 by deterministic quadrature, using the equivalent net 1<2>3>4. Coordinates: p=P(x2=1), s0,s1 = P(x3=1|x2)."""
import numpy as np, math
def f(m):
    x,w=np.polynomial.legendre.leggauss(m); u=(x+1)/2; wu=w/2
    z=u**3*(10-15*u+6*u*u); dz=30*u*u*(1-u)**2          # smooth map, crowds nodes at both ends
    a=z*math.pi/2; wa=wu*dz*math.pi/2; A,S0,S1=np.meshgrid(a,a,a,indexing='ij',sparse=True); W=wa[:,None,None]*wa[None,:,None]*wa[None,None,:]
    p=np.sin(A)**2; c=np.cos(A)**2; s0=np.sin(S0)**2; s1=np.sin(S1)**2; q=p*s1+c*s0; Q=p*np.cos(S1)**2+c*np.cos(S0)**2
    # u = 1/2 log g : fibres t1,s1 ~ p ; t0,s0 ~ 1-p ; u1 ~ q ; u0 ~ 1-q
    def term(dq,ddq,extra1,extra0,g):     # derivative along one angle; extra1 fibres of p, extra0 of 1-p
        D=[dq/(2*q),-dq/(2*Q)]; H=[ddq/(2*q)-dq**2/(2*q*q),-ddq/(2*Q)-dq**2/(2*Q*Q)]
        return D,H
    s2=lambda A:np.sin(2*A); c2=lambda A:2*np.cos(2*A)
    R=0
    # along A : p' = sin2A
    D,H=term(s2(A)*(s1-s0),c2(A)*(s1-s0),0,0,1); ct=np.cos(A)/np.sin(A); tn=1/ct
    d=[ct,ct,-tn,-tn]; h=[-1/np.sin(A)**2]*2+[-1/np.cos(A)**2]*2; D=D+d; H=H+h; S=sum(D); R=R-(2*sum(H)+S**2+sum(e*e for e in D))/4
    for B,wt in ((S1,p),(S0,c)):
        D,H=term(s2(B)*wt,c2(B)*wt,0,0,1); S=sum(D); R=R-(2*sum(H)+S**2+sum(e*e for e in D))/(4*wt)
    dens=p*c*np.sqrt(q*Q); V=(W*dens).sum(); return (W*dens*R).sum()/V, V*2**3*math.pi**4
for m in (60,120,240,360): r,v=f(m); print(m,'<R> =',round(r,7),' volume check (151.2055):',round(v,5))
