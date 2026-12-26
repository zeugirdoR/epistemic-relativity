# Lienard-Wiechert radiation, first order in transverse amplitude, from an electron gyrating in B_z while reflected
# by a uniform static E_z ("electrostatic mirror").  Units a=c=1 (length c^2/a, time c/a).
# Geometries: 'plates' = two infinite perfectly conducting planes z=0 (entrance) and z=Lgap  (exact image sum -> modes kz=n pi/L)
#             'plane'  = entrance plane only (far HV electrode)      'free' = no conductors, inertial legs, B confined to gap
# Sectors s=+1: photon rotation sense = gyration sense (N+);  s=-1: opposite sense (N-).
import numpy as np, sys, json
pi=np.pi; alpha=1/137.035999
def traj(g0,npts):
    t0=np.arccosh(g0); tau=np.linspace(-t0,t0,npts); return tau, np.sinh(tau), (g0-1)-(np.cosh(tau)-1), -np.sinh(tau)
def amps(om,kz,nu,sg,tau,t,z,uz,legs=None,g0=None):
    blk=max(1,int(3e6//tau.size))
    if kz.size>blk:
        parts=[amps(om,kz[i:i+blk],nu,sg,tau,t,z,uz,legs,g0) for i in range(0,kz.size,blk)]
        return np.concatenate([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
    # T=int c e^{i psi}, Zc=int (-i) u_z rho e^{i psi};  kz is an array
    c=np.exp(-1j*sg*nu*tau); rho=(1j*sg/nu)*c
    ph=np.exp(1j*(om*t[None,:]-kz[:,None]*z[None,:]))
    wts=np.full(tau.size,tau[1]-tau[0]); wts[0]*=0.5; wts[-1]*=0.5
    T=(ph*(c*wts)[None,:]).sum(1); Z=(ph*((-1j)*uz*rho*wts)[None,:]).sum(1)
    if legs:
        p0=np.sqrt(g0*g0-1)
        # outgoing leg (tau>t0): u_z=-p0 ; incoming leg (tau<-t0): u_z=+p0 ; transverse velocity frozen (B confined to gap)
        qo=om*g0+kz*p0; qi=om*g0-kz*p0
        T+=c[-1]*ph[:,-1]*(1j/qo);                 Z+=(-1j)*(-p0)*ph[:,-1]*(rho[-1]*(1j/qo)+c[-1]*(-1/qo**2))
        T+=c[0]*ph[:,0]*(-1j/qi);                  Z+=(-1j)*(+p0)*ph[:,0]*(rho[0]*(-1j/qi)+c[0]*(1/qi**2))
    return T,Z
def Q(om,kz,T,Z):
    ct=kz/om; st=np.sqrt(np.clip(1-ct*ct,0,None)); kp=om*st
    return 2*abs(T)**2+kp**2*abs(Z)**2-abs(st*T+ct*kp*Z)**2
def spectrum(x,g0,geom,Lgap=None,oms=None):
    nu=x/(2*pi); t0=np.arccosh(g0); res={+1:[], -1:[], 0:[]}
    for om in oms:
        npts=int(max(4000, 2*om*g0*2*t0/0.3))|1
        tau,t,z,uz=traj(g0,npts)
        if geom=='plates':
            n=np.arange(0,int(np.floor(om*Lgap/pi))+1); kz=n*pi/Lgap; w=np.where(n==0,0.5,1.0)*(pi/Lgap)
        else:
            m=max(200,int(40*om*g0)); m=min(m,6000)
            lo=0.0 if geom=='plane' else -om
            # nodes clustered toward |kz|->om where emission from the relativistic legs is beamed
            u=np.linspace(0,1,m); 
            if geom=='plane': kz=om*(1-(1-u)**3); 
            else: kz=om*np.sign(2*u-1)*(1-(1-abs(2*u-1))**3)
            w=np.gradient(kz); w[0]*=0.5; w[-1]*=0.5
        for sg in (+1,-1):
            Tp,Zp=amps(om,kz,nu,sg,tau,t,z,uz,legs=(geom=='free'),g0=g0)
            if geom in('plates','plane'):
                Tm,Zm=amps(om,-kz,nu,sg,tau,t,z,uz); T=Tp-Tm; Z=Zp+Zm
            else: T,Z=Tp,Zp
            res[sg].append(2*pi*np.sum(w*Q(om,kz,T,Z)))      # = om * int dOmega Q   (per unit (u0/2)^2 alpha/4pi^2)
        # m=0 background from the longitudinal motion itself (zeroth order in u_perp)
        wt=np.full(tau.size,tau[1]-tau[0]); wt[0]*=.5; wt[-1]*=.5; blk=max(1,int(3e6//tau.size)); Z0=np.zeros(kz.size,complex)
        for i in range(0,kz.size,blk):
            kk=kz[i:i+blk]; ph=np.exp(1j*(om*t[None,:]-kk[:,None]*z[None,:])); zz=(ph*(uz*wt)[None,:]).sum(1)
            if geom in('plates','plane'):
                zz=zz+(np.conj(ph)*np.exp(2j*om*t)[None,:]*(uz*wt)[None,:]).sum(1)
            else:
                p0=np.sqrt(g0*g0-1); zz=zz+(-p0)*ph[:,-1]*(1j/(om*g0+kk*p0))+(p0)*ph[:,0]*(-1j/(om*g0-kk*p0))
            Z0[i:i+blk]=zz
        res[0].append(2*pi*np.sum(w*(1-(kz/om)**2)*abs(Z0)**2))
    return {k:np.array(v) for k,v in res.items()}
if __name__=="__main__":
    V=float(sys.argv[1]); geom=sys.argv[2]; Lfac=float(sys.argv[3]); xs=[float(v) for v in sys.argv[4].split(',')]; nom=int(sys.argv[5])
    g0=1+V/0.51099895; t0=np.arccosh(g0); zt=g0-1; out={}
    for x in xs:
        nu=x/(2*pi); oms=np.geomspace(0.25*nu*np.exp(-t0) if geom!='plates' else 0.02, 2.5*nu*np.exp(t0), nom)
        r=spectrum(x,g0,geom,Lgap=Lfac*zt,oms=oms)
        out[x]=dict(om=oms.tolist(),Np=r[1].tolist(),Nm=r[-1].tolist(),N0=r[0].tolist())
        dl=np.gradient(np.log(oms))
        tot=lambda a,lo,hi:np.sum((a*dl)[(oms>=lo)&(oms<=hi)])      # photon number: int dN/dom dom = int (om dN/dom) dln om ; r = om*dN/dom
        band=(nu*np.exp(-t0),nu*np.exp(t0)); core=(nu/3,3*nu)
        P=lambda lo,hi:(tot(r[1],lo,hi)-tot(r[-1],lo,hi))/(tot(r[1],lo,hi)+tot(r[-1],lo,hi))
        print(f"{geom:6s} V={V:g}MV L/zt={Lfac} x={x}: Pc[Doppler band]={P(*band):.3f}  Pc[nu/3..3nu]={P(*core):.3f}  Pc[all computed]={P(oms[0],oms[-1]):.3f}   tanh(x/2)={np.tanh(x/2):.3f}   N+[band]/(u0/2c)^2={alpha/(4*pi**2)*tot(r[1],*band):.3e}  N0[band]={alpha/(4*pi**2)*tot(r[0],*band):.3e}",flush=True)
    json.dump(out,open(f"out_{geom}_{V:g}_{Lfac}.json","w"))
