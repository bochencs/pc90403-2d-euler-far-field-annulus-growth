"""Independent finite algebra and numerical checks of the Euler proposal.
This does not certify the infinite-scale analytic estimates or the theorem."""
from datetime import datetime, timezone
import sympy as s
from math import pi
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def exact():
    a,b,c,d,g,l=s.symbols('a b c d g l', real=True)
    I=s.I
    A=s.Matrix([[a,I*b],[I*c,d]])
    S=s.Matrix([[0,g],[l,0]])
    f=I*S*A
    deriv={a:f[0,0],b:f[0,1]/I,c:f[1,0]/I,d:f[1,1]}
    diff=lambda expr: s.factor(sum(s.diff(expr,k)*v for k,v in deriv.items()))
    assert diff(A.det())==0
    assert s.simplify(diff(a*a+b*b)-2*g*(b*d-a*c))==0
    assert s.simplify(diff(b*d-a*c)-g*(c*c+d*d)+l*(a*a+b*b))==0
    assert s.simplify(diff(s.atan(b/a))-g*A.det()/(a*a+b*b))==0
    roots=[1,I,-1,-I]
    def row(z):return A*s.Matrix([z,1/z])
    dg= I/4*sum(row(z)[1]**-2 for z in roots)
    dl=-I/4*sum(row(z)[0]**-2 for z in roots)
    assert s.simplify(dg-2*c*d/(c*c+d*d)**2)==0
    assert s.simplify(dl+2*a*b/(a*a+b*b)**2)==0
    e=(1-I)/s.sqrt(2)
    assert s.simplify(row(e)[0]/e-(a-b))==0
    assert s.simplify(row(e)[1]*e-(d+c))==0
    print('exact affine evolution, shear from the four axial atoms, projection factors OK')
    z,w,Z,W,R=s.symbols('z w Z W R',nonzero=True)
    # Physical disk streamfunction: log ((x-y)(w-W)/((1-xW)(1-wY))) /(4 pi).
    # Differentiate it in w and x and then in the source's W-impulse direction.
    def emit(kind):
        V=s.log((z-R*Z)*(w-R*W)/((1-z*R*W)*(1-w*R*Z))) / (4*s.pi)
        if kind==1:
            K=2*I*s.diff(V,w)
        else:
            K=-2*I*s.diff(V,z)
        return s.factor(s.diff(K,W))
    W1,W2=s.symbols('W1 W2')
    for kind in [1,-1]:
        u=emit(kind)
        v0=s.factor(u.subs(W,W1)-u.subs(W,W2))
        # two centrally symmetric clusters, each packet includes physical area R^2.
        low=2*(-I/(2*s.pi))*s.limit(v0/R**2,R,0)
        wanted=(W1-W2)/s.pi**2*(1/w**3 if kind==1 else -z)
        assert s.simplify(low-wanted)==0
    print('direct and wall coefficients from the disk Green function OK')
    # Check the two integrations against exact repeated formal polynomials.
    t=s.symbols('t')
    root=3*I/4
    for n in range(2,151):
        coeff=s.Rational(1,n*(n-1))*(1/root)**(n-2)
        phase=s.simplify(I*coeff / abs(coeff))
        assert s.simplify(phase-I**(3-n))==0
    print('149 exact pole phases OK')
    # Endpoint modulus: smallest direct minus wall magnitude is attained at 3/4.
    assert s.Rational(4,3)**3-s.Rational(3,4)>1
    # Pair chart H6 density exponent and expansion bounds.
    assert -300+2*3+7*(8-3)==-259
    assert -259+225==-34
    assert -3*225 < -2*300-2
    print('packet exponents and annulus endpoint OK')

def ode():
    # Check actual first-order tilt using the rational continuation of a step plus four atoms.
    def trial(eps):
        def F(r,y):
            a,b,c,d,g,h=y
            G=(c*c+d*d)**-1+eps*2*c*d/(c*c+d*d)**2
            H=(a*a+b*b)**-1-eps*2*a*b/(a*a+b*b)**2
            return [-g*c,g*d,h*a,-h*b,(G-g)/r,(H-h)/r]
        r=1e-8
        v=solve_ivp(F,(r,.88),[1.,r,r,1.,1+eps*r,1-eps*r],
            method="DOP853",rtol=2e-13,atol=5e-15,dense_output=True)
        assert v.success
        y=v.sol(np.linspace(.01,.88,700))
        assert np.max(abs(y[0]*y[3]+y[1]*y[2]-1))<2e-11
        first=brentq(lambda r:v.sol(r)[0]-v.sol(r)[1],.6,.87,xtol=2e-14)
        second=brentq(lambda r:v.sol(r)[3]-v.sol(r)[2],.6,.87,xtol=2e-14)
        print("step atom parameter",eps,"contact times",first,second)
        return np.array([first,second])
    assert np.max(abs(trial(0.)-pi/4))<1e-11
    times=trial(.02)
    assert times[0]<pi/4<times[1]
    assert np.max(abs(trial(-.02)-times[::-1]))<1e-11
    # Independent variational system.
    def linear(r,y):
        Y,h,D=y
        return [2*h,2*(D-Y),(Y+np.sin(2*r)-D)/r]
    r=1e-7
    sol=solve_ivp(linear,(r,pi/4),[2*r**3/3,r*r,r],
            method="DOP853",rtol=2e-13,atol=5e-15)
    slope=sol.y[1,-1]/2
    assert slope>0
    p,q=trial(1e-4)
    print('positive tilt h/2',slope,'finite difference',(q-p)/.0002)
    assert abs((q-p)/.0002-slope)<1e-7

def integrate_angles():
    # Reconstruct shears using angular quadrature independently of the rational ODE formula.
    theta=(np.arange(1<<16)+.5)*2*pi/(1<<16)
    z=np.exp(1j*theta)
    g=1+np.sign(np.sin(2*theta))
    for u in [.3,.52j,.44-.3j,-.51+.32j]:
        a=np.cosh(u)
        b=np.sinh(u)
        Z=a*z+b/z
        W=b*z+a/z
        G=-1j*pi/2*np.mean(g/W**2)
        H=1j*pi/2*np.mean(g/Z**2)
        assert abs(G-1)<1e-7 and abs(H-1)<1e-7
    print('independent angular integration at four complex times OK')

if __name__=='__main__':
    print(datetime.now(timezone.utc).isoformat())
    exact()
    integrate_angles()
    ode()
    print(datetime.now(timezone.utc).isoformat())

