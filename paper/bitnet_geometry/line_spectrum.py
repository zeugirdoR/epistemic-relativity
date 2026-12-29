"""Line volumes from the spectrum of the Markov chain of marginals.
K(q,q') = pi^2 sum_j u_j^2 (4j+1) P_2j(2q-1) P_2j(2q'-1),  u_j = C(2j,j)/4^j ;  V(L_n) = pi^4 < f, (K M)^(n-3) f >,  M = multiply by f = sqrt(q(1-q))."""
import numpy as np, math
J=60; u=np.array([math.exp(math.lgamma(2*j+1)-2*math.lgamma(j+1)-2*j*math.log(2)) for j in range(J)])
# matrix of M in the orthonormal even Legendre basis, x=cos(a): Gauss-Legendre in the angle is exact enough
a,w=np.polynomial.legendre.leggauss(800); a=(a+1)*math.pi/2; w=w*math.pi/2; x=np.cos(a); w=w*np.sin(a)/2      # dq = dx/2
B=np.array([np.polynomial.legendre.Legendre.basis(2*j)(x)*math.sqrt(4*j+1) for j in range(J)]); f=np.sin(a)/2
M=(B*w*f)@B.T; lam=math.pi**2*u**2
line=lambda n: math.pi**4*(M[0]@np.linalg.matrix_power(lam[:,None]*M,n-3)[:,0]) if n>3 else math.pi**4*M[0,0]
old={3:38.25246,4:151.20550991,5:599.51304664,6:2378.29909248,7:9435.81148621,8:37436.97988752}
for n in range(3,9): print(n,f'spectral {line(n):.8f}  direct quadrature {old[n]:.8f}  2004 formula {4*(math.pi/2)**(3*n-4):.6f}')
j=np.arange(4000); lu=np.cumsum(np.concatenate([[0],np.log((2*j[1:]-1)/(2*j[1:]))])); s=((4*j+1)*np.exp(6*lu)/((2*j-1)**2*(j+1)**2)).sum()
print('V(L4) = pi^8/64 * sum_j (4j+1) u_j^6 / ((2j-1)^2 (j+1)^2) =',math.pi**8/64*s,'; first term alone =',math.pi**8/64)
A=np.sqrt(lam)[:,None]*M*np.sqrt(lam)[None,:]; print('growth per node ->',np.linalg.eigvalsh(A)[-1],' 2004 formula:',math.pi**3/8, ' star: ->',math.pi**2/2)
# kernel check by simulation: E[P_2(2q'-1)|q] = u_1^2 P_2(2q-1)
r=np.random.default_rng(0); t,s_=r.beta(.5,.5,(2,2000000)); q=.2; z=2*((1-q)*t+q*s_)-1; print('E[P2|q=.2]',(1.5*z*z-.5).mean().round(4),'predicted',round(.25*(1.5*.36-.5),4),' E[P4|q=.2]',((35*z**4-30*z*z+3)/8).mean().round(4),'predicted',round((3/8)**2*(35*.6**4-30*.36+3)/8,4))
