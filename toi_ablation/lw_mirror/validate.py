# Validation: classical radiation from a gyrating charge on an eternal hyperbola with Gaussian-windowed dipole coupling,
# all angles, both rotation senses  ->  must reproduce N-/N+ = R(x,eta) of the v4.1 rate integrals (Eqs. 6-7).
# Units a=c=1. Modes labelled by (kperp, mode rapidity th): omega=kp cosh th, kz=kp sinh th; phase = kp sinh(tau-th).
import numpy as np, sys
from scipy import integrate
pi=np.pi
def R_ref(x,eta):
    nQ=lambda u:1/np.expm1(u); s=eta/(2*pi)
    up=lambda u:(u**3+4*pi**2*u)*(nQ(u)*np.exp(-(u-x)**2*s*s)+(1+nQ(u))*np.exp(-(u+x)**2*s*s))
    dn=lambda u:(u**3+4*pi**2*u)*((1+nQ(u))*np.exp(-(u-x)**2*s*s)+nQ(u)*np.exp(-(u+x)**2*s*s))
    return integrate.quad(up,1e-12,60,limit=400)[0]/integrate.quad(dn,1e-12,60,limit=400)[0]
def classical(x,eta,Nw=2**20,dw=0.01,nth=101):
    nu=x/(2*pi); w=(np.arange(Nw)-Nw//2)*dw; s=np.arcsinh(w); ch=np.sqrt(1+w*w)
    kp=2*pi*np.fft.fftshift(np.fft.fftfreq(Nw,dw)); sel=(kp>0)&(kp<12); kps=kp[sel]
    ths=np.linspace(-(3.5*eta+3),(3.5*eta+3),nth); out={}
    tap=np.where(abs(s)<6.5,1.0,np.cos(0.5*pi*np.clip((abs(s)-6.5)/2.7,0,1))**2)
    for sg in (+1,-1):
        tot=0.0
        for th in ths:
            tau=s+th; chi=np.exp(-tau**2/(2*eta**2)); rho=(1j*sg/nu)*np.exp(-1j*sg*nu*tau)
            # T=int chi psidot rho e^{i kp w} ds , psidot=kp cosh s, ds=dw/cosh s  -> kp * FT[chi rho]
            # Z=int chi u_z rho e^{i kp w} ds , u_z=-sinh(tau)
            fT=tap*chi*rho; fZ=tap*chi*(np.sinh(tau))*rho/ch
            FT=lambda f: np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(f)))*Nw*dw
            T=kps*FT(fT)[sel]; Z=FT(fZ)[sel]
            st=1/np.cosh(th); ct=np.tanh(th)
            Q=2*abs(T)**2+kps**2*abs(Z)**2-abs(st*T+ct*kps*Z)**2
            tot+=np.sum(kps*Q)*(kps[1]-kps[0])
        out[sg]=tot*(ths[1]-ths[0])
    return out[-1]/out[+1]
for x,eta in [(2.5,2.0),(1.5,2.0)]:
    print(flush=True,*[f"x={x} eta={eta}: classical all-angle N-/N+ = {classical(x,eta):.5f}   rate-integral R = {R_ref(x,eta):.5f}"])
