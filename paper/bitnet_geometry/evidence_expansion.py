import math
from scipy.special import betaln
# one coin, volume-uniform prior weight (unnormalised): log int th^{n1-1/2}(1-th)^{n0-1/2}
for n1,n0 in ((40,60),(5,95),(400,600)):
    N=n1+n0; p=n1/N; L=n1*math.log(p)+n0*math.log(1-p); ex=betaln(n1+.5,n0+.5); b=L+.5*math.log(2*math.pi/N); r=p*(1-p)
    print(n1,n0,'exact',round(ex,8),'mine (2pi/N, -1/12N)',round(b-1/(24*N*r)-1/(12*N),8),'paper sign +1/12N',round(b-1/(24*N*r)+1/(12*N),8), 'paper as printed',round(L+.5*math.log(N/2/math.pi)-.5*math.log(r)-1/(24*N*r)+1/(12*N),4))
lB=lambda r:2*math.lgamma(r/2+1)-math.lgamma(r+2)
print('collapsing star volumes',{n:round(math.exp(2**n*math.log(math.pi)+n*lB(2**(n-1)-1)),6) for n in range(1,7)})
