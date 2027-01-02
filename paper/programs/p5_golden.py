# Part V, Section 10: the visits of f_B to the square R_0. Floating point data for Table 2 and Figures 3 to 5:
# the chain of the Parry measure, the rate function, the martingale decomposition and the exact law of N_n.
import numpy as np, math
from math import erf, sqrt, log, exp, pi
phi=(1+sqrt(5))/2
p1=phi/sqrt(5); p2=1/(phi*sqrt(5))
P=np.array([[1/phi,1/phi**2],[1.0,0.0]])
print("pi",p1,p2,"check stationarity",np.array([p1,p2])@P)
sig2=1/(5*sqrt(5)); sig=sqrt(sig2)
print("sigma^2",sig2,"sigma",sig)
# pressure derivatives
lam=lambda s:(exp(s)+sqrt(exp(2*s)+4*exp(s)))/2
Pp=lambda s:log(lam(s))-log(phi)
h=1e-4
print("P'(0)",(Pp(h)-Pp(-h))/(2*h),"P''(0)",(Pp(h)-2*Pp(0)+Pp(-h))/h**2)
H=lambda t: t*log(t)-(1-t)*log(1-t)-(2*t-1)*log(2*t-1)
def I_leg(t):
    # maximize s t - Pp(s)
    lo,hi=-60,60
    for _ in range(200):
        m1=lo+(hi-lo)/3; m2=hi-(hi-lo)/3
        if m1*t-Pp(m1) < m2*t-Pp(m2): lo=m1
        else: hi=m2
    s=(lo+hi)/2; return s*t-Pp(s), s
for t in [0.55,0.6,0.65,p1,0.8,0.9,0.95]:
    il,s=I_leg(t); print("t=%.4f I_leg=%.6f s=%.4f  logphi-H=%.6f"%(t,il,s,log(phi)-H(t)))
print("I''(mean) numeric",( (log(phi)-H(p1+1e-4)) -2*(log(phi)-H(p1)) + (log(phi)-H(p1-1e-4)))/1e-8, "5sqrt5",5*sqrt(5))
# exact distribution of S_n g under Parry measure: g = 1_{x_0=0}; d1, d2: last symbol 0, 1
Phi=lambda x:0.5*(1+erf(x/sqrt(2)))
def dist(n):
    # d[state][k] prob that X_{j}=state and count=k
    d1=np.zeros(n+1); d2=np.zeros(n+1)
    d1[1]=p1; d2[0]=p2
    for j in range(1,n):
        n1=np.zeros(n+1); n2=np.zeros(n+1)
        # to state 0: from 0 w.p. 1/phi, from 1 w.p. 1; count + 1
        n1[1:]=d1[:-1]/phi + d2[:-1]
        n2=d1/phi**2
        d1,d2=n1,n2
    return d1+d2
for n in [100,400,1600,6400,25600]:
    d=dist(n); ks=np.arange(n+1)
    mean=(d*ks).sum(); var=(d*ks**2).sum()-mean**2
    cdf=np.cumsum(d)
    x=(ks-n*p1)/(sig*sqrt(n))
    Ph=np.array([Phi(v) for v in x])
    Phm=Ph  # at the jump: sup of |F-Phi| is max(|F(k)-Phi(x_k)|, |F(k-1)-Phi(x_k)|)
    D=max(np.max(np.abs(cdf-Ph)), np.max(np.abs(np.concatenate(([0],cdf[:-1]))-Ph)))
    # large deviations
    kk=int(math.ceil(0.9*n)); tail=d[kk:].sum()
    kk2=int(math.floor(0.6*n)); tail2=d[:kk2+1].sum()
    print("n=%d mean/n=%.6f var/n=%.6f  D_n=%.5f sqrt(n)D_n=%.4f  -log P(S>=0.9n)/n=%.5f  -log P(S<=0.6n)/n=%.5f"%(n,mean/n,var/n,D,sqrt(n)*D,-log(tail)/n if tail>0 else float('nan'),-log(tail2)/n if tail2>0 else float('nan')))
print("I(0.9)",log(phi)-H(0.9),"I(0.6)",log(phi)-H(0.6))
print("lattice constant 1/(2 sigma sqrt(2pi))",1/(2*sig*sqrt(2*pi)))
print("mean",p1,"1-2phi/sqrt5",1-2*phi/sqrt(5),"-1/sqrt5",-1/sqrt(5),"1-p1",1-p1)
print("rho2",-1/phi**2,"gap",1-1/phi**2,"1/phi",1/phi, "log phi",log(phi))
# concentration constant: m = g - gbar + w - w o sigma, w = sum_{n>=1} Ltilde^n (g-gbar); for 2-state chain: w(x)=c(x_0)
# Ltilde f(x) = E[f(X_0)|X_1=x]: reversed chain. Solve w = sum_{n>=1} Q^n g0 where Q = reversed transition
pi_=np.array([p1,p2]); Q=(P.T*pi_[None,:])/pi_[:,None]  # Q[i,j]=pi_j P[j,i]/pi_i
g0=np.array([1-p1,-p1])
w=np.zeros(2); t=g0.copy()
for _ in range(2000):
    t=Q@t; w+=t
print("Q",Q,"w",w)
# m(x) = g0(x_0) + w(x_0) - w(x_1): values for the admissible pairs (x_0,x_1): (0,0), (0,1), (1,0)
mvals={ (0,0): g0[0]+w[0]-w[0], (0,1): g0[0]+w[0]-w[1], (1,0): g0[1]+w[1]-w[0]}
print("m values",mvals, "E m^2", p1*(1/phi)*mvals[(0,0)]**2 + p1*(1/phi**2)*mvals[(0,1)]**2 + p2*mvals[(1,0)]**2)
