# Independent check of Part V, Section 10 (Table 2, numbers in the text)
import numpy as np
from math import sqrt, log, erf, pi
ph=(1+sqrt(5))/2
mu1=ph/sqrt(5); mu2=1/(ph*sqrt(5)); p11=1/ph; p12=1/ph**2
psibar=mu1; sig2=1/(5*sqrt(5)); sig=sqrt(sig2)
print("psibar",psibar,"sigma^2",sig2,"sigma",sig,"5^-3/4",5**-0.75)
print("1/(2 sigma sqrt(2pi))",1/(2*sig*sqrt(2*pi)),"phi^-2",ph**-2,"1/log phi",1/log(ph),"phi^-4",ph**-4)
def H(t): 
    r=t*log(t)-(1-t)*log(1-t)
    if 2*t-1>0: r-=(2*t-1)*log(2*t-1)
    return r
I=lambda t: log(ph)-H(t)
print("I(0.9)",I(0.9),"I(0.6)",I(0.6),"I(1/2)",log(ph)-0,"quad(0.6)",(0.6-psibar)**2/(2*sig2),"quad(0.9)",(0.9-psibar)**2/(2*sig2))
print("conc rates",2.5*(0.9-psibar)**2,2.5*(0.6-psibar)**2)
Phi=lambda x: 0.5*(1+erf(x/sqrt(2)))
def dist(n):
    # log-probabilities: L1[k] = log P(N_n = k, a_{n-1} = 0), L2 the same with a_{n-1} = 1 (k = number of the symbols 0 among a_0..a_{n-1})
    NEG=-np.inf
    L1=np.full(n+1,NEG); L2=np.full(n+1,NEG)
    L1[1]=log(mu1); L2[0]=log(mu2)
    lp11,lp12=log(p11),log(p12)
    for _ in range(n-1):
        n1=np.full(n+1,NEG); n2=np.full(n+1,NEG)
        # to the symbol 0: count + 1, from 0 (p11) or from 1 (probability 1)
        n1[1:]=np.logaddexp(L1[:-1]+lp11, L2[:-1])
        # to the symbol 1: same count, only from 0 (p12)
        n2[:]=L1+lp12
        L1,L2=n1,n2
    return np.logaddexp(L1,L2)
for n in (100,400,1600,6400):
    L=dist(n)
    P=np.exp(L)  # fine for central part
    k=np.arange(n+1)
    x=(k-n*psibar)/(sig*sqrt(n))
    F=np.cumsum(P)
    D=0.0
    for i in range(n+1):
        if P[i]==0 and (i==0 or F[i-1]==F[i]): continue
        Fl = F[i-1] if i>0 else 0.0
        D=max(D,abs(F[i]-Phi(x[i])),abs(Fl-Phi(x[i])))
    from numpy import logaddexp
    def logsum(a): 
        m=np.max(a); return m+np.log(np.sum(np.exp(a-m)))
    up=-logsum(L[k>=0.9*n])/n; lo=-logsum(L[k<=0.6*n])/n
    print(n,"D_n %.4f sqrt(n)D_n %.3f  up %.4f  lo %.4f"%(D,sqrt(n)*D,up,lo))
