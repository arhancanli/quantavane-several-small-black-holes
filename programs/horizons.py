# The contribution of one small black hole to the integral identity of Li and Xia, the identity itself for Schwarzschild-de Sitter,
# the first order change of both horizons of a Schwarzschild-de Sitter solution, and the constants of the paper. No proof depends on it.
import numpy as np
from fractions import Fraction as Q
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
good=True
def check(name,ok):
    global good; good&=bool(ok); print("%-118s %s"%(name,"ok" if ok else "FAILED"))

# 1. Schwarzschild, mass m, lapse sqrt(F): y = (r - m/2) cos(angle) solves div(V^2 grad y) = 0, and int V |P|^2 = 8 pi m. Exact.
# Laurent polynomials in x = 1/r with m = 1, as dictionaries {exponent: coefficient}; d/dr = - x^2 d/dx.
def add(*l):
    o={}
    for p in l:
        for k,v in p.items(): o[k]=o.get(k,0)+v
    return {k:v for k,v in o.items() if v}
def mul(p,*l):
    for q in l: p=add(*[{k+j:v*w} for k,v in p.items() for j,w in q.items()]) if p and q else {}
    return p
num=lambda c:{0:Q(c)}; d=lambda p:{k+1:-k*v for k,v in p.items() if k}; X={1:Q(1)}; F={0:Q(1),1:Q(-2)}
def tensor(f):     # P = V Hess y + dV dy + dy dV for y = f(r) cos(angle); rr and tt = pp divided by sqrt(F), times cos; rt times -sin
    return add(mul(F,d(d(f))),mul(num(Q(3,2)),d(F),d(f))), add(mul(F,d(f),X),mul(num(-1),f,X,X)), add(mul(F,X,add(d(f),mul(num(-1),f,X))),mul(num(Q(1,2)),d(F),f,X))
f={-1:Q(1),0:Q(-1,2)}; a,b,c=tensor(f); trace=lambda f:add(tensor(f)[0],mul(num(2),tensor(f)[1]))
check("y is a solution (the trace of P vanishes)",trace(f)=={})
check("control: r cos(angle) is not a solution",trace({-1:Q(1)})!={})
dens=mul({-2:Q(1)},add(mul(num(Q(4,3)),F,add(mul(a,a),mul(num(2),b,b))),mul(num(Q(16,3)),c,c)))   # V |P|^2 times the volume element, angles integrated, over pi
val=sum(v*Q(1,2)**(k-1)/(k-1) for k,v in dens.items())                                              # int_{r=2}^oo dr = int_{x=0}^{1/2} dx/x^2
check("int V |P|^2 = %s pi m"%val,min(dens)>=2 and val==8)

# 2. Schwarzschild-de Sitter, Lambda = 3: int V |P|^2 = kappa_c (4 pi - A_c) for the solution with values cos(angle) on the large horizon and 0 on the small one
def horizons(M): z=np.sort(np.roots([-1,0,1,-2*M]).real); return z[1],z[2]
def lhs(M):
    r1,rc=horizons(M); f=lambda x:(rc-x)*(x-r1)*(x+r1+rc)/x; fp=lambda x:2*M/x**2-2*x
    def rhs(x,Y):
        y,yp,_=Y; F=f(x); ypp=(2*y/x**2-2*F*yp/x-1.5*fp(x)*yp)/F
        a=F*ypp+1.5*fp(x)*yp; b=F*yp/x-y/x**2; c=F*(yp-y/x)/x+fp(x)*y/(2*x)
        return [yp,ypp,x*x*(4*np.pi/3*F*(a*a+2*b*b)+16*np.pi/3*c*c)]
    # near the large horizon y = k/sqrt(F) (1 + O(sqrt(r_c - r))), so the error of a cut-off h is of the order sqrt(h); two cut-offs h and 4h remove it
    h=1e-8; e=1e-7*r1; s0=4/(3*r1**2*fp(r1)); so=solve_ivp(rhs,[r1+e,rc-h],[1+s0*e,s0,0.],method='LSODA',rtol=1e-10,atol=1e-14,t_eval=[rc-4*h,rc-h])
    q=[so.y[2,i]/(so.y[0,i]**2*f(x)) for i,x in enumerate(so.t)]; return 2*q[1]-q[0],-fp(rc)/2*4*np.pi*(1-rc*rc)
ok=True; txt=[]
for M in (.15,.08,.02,.004):
    I,R=lhs(M); ok&=abs(I/R-1)<1e-4; txt.append("%.5f"%(I/R)); q=I/(8*np.pi*M)
check("identity of Li and Xia, quotient of the two sides for four masses: "+", ".join(txt),ok)
check("for M = 0.004 the integral is %.4f times 8 pi M"%q,abs(q-1)<.02)

# 3. A shell of dust with small mass mu at the radius where the lapse is maximal, surface gravities of both horizons fixed. Exact junction conditions.
def shell(M,mu):
    r1,rc=horizons(M); f=lambda x,N:1-2*N/x-x*x; fp=lambda x,N:2*N/x**2-2*x; k1,kc=fp(r1,M)/2,fp(rc,M)/2
    def eq(Y):
        d1,d2,a,b,R=Y; N1,N2=M+mu*d1,M+mu*d2; a,b,R=1+mu*a,1+mu*b,M**(1/3)+mu*R; A,B=np.sqrt(f(R,N1)),np.sqrt(f(R,N2))
        return [(a*A-b*B)/mu,(A-B)/mu-1/R,((fp(R,N1)/2+f(R,N1)/R)/A-(fp(R,N2)/2+f(R,N2)/R)/B)/mu,(a*fp(horizons(N1)[0],N1)/2-k1)/mu,(b*fp(horizons(N2)[1],N2)/2-kc)/mu]
    d=fsolve(eq,[0,.5,0,0,0],xtol=1e-12,epsfcn=1e-4);   # steps of 0.01 in the scaled unknowns: smaller ones are lost in rounding. A warning about slow progress only says that xtol is below the rounding; the residual is tested
    N1,N2=M+mu*d[0],M+mu*d[1]; res=np.abs(eq(d)).max()
    n1,nc=horizons(N1)[0],horizons(N2)[1]; V=np.sqrt(1-3*M**(2/3)); return r1,rc,(n1-r1)/(mu*V),(nc-rc)/(mu*V),((n1*n1+nc*nc+n1*nc)-1)/(mu*V),res
def predicted(M):
    r1,rc=horizons(M); fp=lambda x:2*M/x**2-2*x; dr=lambda x:2/(1-3*x*x); k=lambda x,s:s*fp(x)/2; kp=lambda x,s:-s*(1/x**2+3)*dr(x)/2
    A=np.array([[k(r1,1)*r1,k(rc,-1)*rc],[kp(r1,1)*r1,kp(rc,-1)*rc]]); V2=1-3*M**(2/3); return np.linalg.solve(A,[-1,1/(M**(1/3)*V2)])
ok=True
for x in (.1,.3,.5):
    M=x*(1-x*x)/2; r1,rc,d1,dc,dphi,res=shell(M,1e-5); p=predicted(M); w=-2/(rc-r1)
    print("   r_1 = %.1f: change of r_1 and r_c divided by m V: %.4f %.4f, predicted %.4f %.4f; sum of the areas/4 pi: %.4f, predicted %.4f"%(x,d1,dc,p[0],p[1],dphi,w))
    ok&=res<1e-6 and abs(d1-p[0])<2e-3*(1+abs(p[0])) and abs(dc-p[1])<2e-3*(1+abs(p[1])) and abs(dphi/w-1)<2e-3
    if x==.3: bad=abs(dc+3.8)>1 and abs(d1-2.4)>1; three=(d1,dc)
check("first order change of both horizons: exact shells against the linear formulas",ok)
check("for r_1 = 0.3: %.3f and %.3f; control: the values 2.4 and -3.8 of a wrong assumption are rejected"%three,bad and abs(three[0]+.673)<.01 and abs(three[1]+1.515)<.01)

# 4. Constants: two black holes away from the centre, Corollary 3(iii); the inequality that gives (T) from the size of the horizon
t=8-63**.5; g=lambda t:2*2**.5/3*(1+t)-np.hypot(1,t)
check("(2 sqrt 2/3)(m_1 + m_2) > |m| exactly for m_2/m_1 > 8 - sqrt(63) = %.4f"%t,abs(g(t))<1e-12 and g(1.01*t)>0>g(.99*t))
ok=True
for M in (.01,.1,.18):
    r1,rc=horizons(M); k0=(3*rc**2-1)/(2*rc); mK=r1*(1-3*r1**2)/2; ok&=abs(rc**3-r1**3-k0*(rc**2+mK/k0))<1e-12
check("Schwarzschild-de Sitter: equality in R^3 - r^3 >= kappa_0 (R^2 + m_K/kappa_c)",ok)
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECKS FAILED")
