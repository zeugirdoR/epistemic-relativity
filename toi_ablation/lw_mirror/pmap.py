import numpy as np, sys
from mirror import traj, amps, Q
pi=np.pi
V=10.0; g0=1+V/0.51099895; t0=np.arccosh(g0); x=float(sys.argv[1]); nu=x/(2*pi)
oms=nu*np.array([0.1,0.2,0.33,0.5,0.7,1.0,1.5,2.0,3.0,5.0,10.0,20.0,39.0])
ths=np.radians([2,5,10,20,30,45,60,75,90,105,120,135,150,160,170,175,178])
print("free space, hard-edged 10 MV mirror, x=%g: per-mode Pc(omega,theta); ideal tanh(x/2)=%.3f"%(x,np.tanh(x/2)))
print("theta(deg): "+" ".join(f"{np.degrees(t):6.0f}" for t in ths))
for om in oms:
    npts=int(max(6000,2*om*g0*2*t0/0.2))|1; tau,t,z,uz=traj(g0,npts); kz=om*np.cos(ths)
    q={}
    for sg in (1,-1):
        T,Z=amps(om,kz,nu,sg,tau,t,z,uz,legs=True,g0=g0); q[sg]=Q(om,kz,T,Z)
    print(f"om/nu={om/nu:5.2f}: "+" ".join(f"{v:6.2f}" for v in (q[1]-q[-1])/(q[1]+q[-1])))
