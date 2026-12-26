import numpy as np, sys
from mirror import traj, amps, Q
pi=np.pi; V=10.0; g0=1+V/0.51099895; t0=np.arccosh(g0); zt=g0-1; x=float(sys.argv[1]); Lf=float(sys.argv[2]); nu=x/(2*pi); L=Lf*zt
print(f"two infinite plates, gap L={Lf} x turning distance, x={x}; tanh(x/2)={np.tanh(x/2):.3f}; cutoff of mode n: om/nu = n*{pi/L/nu:.3f}")
print("rows: om/nu ; entries: mode n (angle deg) Pc , share of N+ + N- at this frequency")
for r in [0.6,1.0,1.5,2.0,3.0,5.0,10.0]:
    om=r*nu; npts=int(max(6000,2*om*g0*2*t0/0.2))|1; tau,t,z,uz=traj(g0,npts)
    n=np.arange(0,int(np.floor(om*L/pi))+1); kz=n*pi/L; w=np.where(n==0,0.5,1.0); q={}
    for sg in (1,-1):
        Tp,Zp=amps(om,kz,nu,sg,tau,t,z,uz); Tm,Zm=amps(om,-kz,nu,sg,tau,t,z,uz); q[sg]=w*Q(om,kz,Tp-Tm,Zp+Zm)
    tot=(q[1]+q[-1]).sum(); pc=(q[1]-q[-1])/(q[1]+q[-1]+1e-300)
    idx=np.unique(np.round(np.linspace(0,len(n)-1,min(len(n),9))).astype(int))
    print(f"om/nu={r:5.1f} [all modes Pc={(q[1].sum()-q[-1].sum())/tot:5.2f}]: "+"  ".join(f"n={n[i]}({np.degrees(np.arccos(kz[i]/om)):.0f}°) {pc[i]:5.2f} {100*(q[1][i]+q[-1][i])/tot:4.1f}%" for i in idx))
