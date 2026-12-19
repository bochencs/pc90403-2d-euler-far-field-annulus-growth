"""Diagnostic for the discrete leading-strain ODE.
The test includes neither local nonlinear deformations nor a certificate.
It compares adjacent-layer pole locations and tests the signs in (12) and (16)."""
from datetime import datetime,timezone
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import math

def discrete(last,eps=.02):
    # M_i sees exactly the first i-1 shells; add a test row for M_{last+1}.
    j=np.arange(1,last+1)
    H=np.sum(1./j)
    weights=np.r_[1./(H*j),0]
    def below(a):return np.r_[0,np.cumsum((a*weights)[:-1])]
    def fun(r,v):
        a,b,c,d=v.reshape(4,-1)
        p=1/(c*c+d*d);q=1/(a*a+b*b)
        g=below(p+eps*2*c*d*p**2)
        h=below(q-eps*2*a*b*q**2)
        return np.r_[-g*c,g*d,h*a,-h*b]
    one=weights*0+1
    v0=np.r_[one,one*0,one*0,one]
    ode=solve_ivp(fun,(0.,.817),v0,rtol=1e-12,atol=1e-14,dense_output=True,method='DOP853')
    assert ode.success
    reshape=lambda t:ode.sol(t).reshape(4,-1)
    root=brentq(lambda r:reshape(r)[0,-1]-reshape(r)[1,-1],.72,.817,xtol=1e-14)
    a,b,c,d=reshape(root)
    assert np.max(abs(a*d+b*c-1))<1e-10
    assert (d-c).min()>.00001
    Q=a-b
    assert np.min(-np.diff(Q))>0
    A,B,C,D=fun(root,ode.sol(root)).reshape(4,-1)
    sl=B-A
    assert sl[1:].min()>0
    choose=np.arange(last//2,last+1)
    tau=root+Q[choose]/sl[choose]
    spacing=-np.diff(tau)*(last*H)
    assert spacing.min()>.45 and spacing.max()<5.
    exact=brentq(lambda r:reshape(r)[0,-2]-reshape(r)[1,-2],root,.817)
    logratio=np.log(exact/root)*last*H
    assert .78<logratio<1.24
    print(last,"T",round(root,10),"gap other row",round((d-c)[-1],8),
          "adjacent ratio / b_m",round(logratio,8),
          "tangent min/max",np.round([spacing.min(),spacing.max()],7))
    return root

def bridge():
    # Numerical contour coefficient tests without identifying the actual pole.
    for n in [128,256,512,1024,2048,4096]:
        # root outside unit circle with a nonlinear denominator
        x=np.exp(2j*math.pi*np.arange(n*8)/(8*n))
        y=x/1j
        delta=6/n
        q=delta+(1-y)+.38*(1-y)**2
        assert abs(q).min()>=.9999*delta
        rel=[]
        for k in [1,2]:
            coeff=(np.fft.fft(1/q**k)/(8*n))[n]
            prediction=(n+1 if k==2 else 1)*(1j)**(-n)*(1+delta)**(-n-k)
            rel.append(abs(coeff/prediction-1))
        print("pole comparison",n,"simple/double relative errors",np.round(rel,7))
    assert max(rel)<.01

if __name__=="__main__":
    print(datetime.now(timezone.utc).isoformat())
    roots=[discrete(m) for m in [64,128,256,512,1024,2048,4096]]
    assert abs(roots[-1]-.7807465997)<.005
    bridge()
    print(datetime.now(timezone.utc).isoformat())

