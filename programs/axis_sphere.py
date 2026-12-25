# The identity for a sphere with an axis: f = 2 alpha - 1, alpha = fraction of the area south of a circle:
#   int f = 0,  int f^2 = A/3,  int |df|^2 + K f^2 = 4 pi.
# Part 1: exact rational arithmetic in the coordinate f, metric (A/4pi)(df^2/F + F dphi^2) with polynomials F. All integrals are divided by pi.
# Part 2: floating point, metric ds^2 + rho(s)^2 dphi^2 for given profiles rho, without the coordinate f.
from fractions import Fraction as Q
from math import pi,sin,cos
import random
good=True
def check(name,ok):
    global good; good&=bool(ok); print("%-118s %s"%(name,"ok" if ok else "FAILED"))
def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
D=lambda a:[i*c for i,c in enumerate(a)][1:] or [Q(0)]
I=lambda a:sum(2*c/(i+1) for i,c in enumerate(a) if i%2==0)          # integral over [-1,1]
at=lambda a,x:sum(c*x**i for i,c in enumerate(a))
def value(F): return 2*I(F)-I(mul(D(D(F)),[0,0,Q(1)]))                 # (int |df|^2 + K f^2)/pi = 2 int F - int F'' f^2
random.seed(3); ok=neg=0; n=200
for _ in range(n):
    h=[Q(random.randint(-9,9),10) for _ in range(5)]                   # F = (1-f^2)(1 + (1-f^2) h): F(+-1)=0, F'(-1)=2, F'(1)=-2
    w=[Q(1),Q(0),Q(-1)]; g=mul(w,h); g[0]+=1; F=mul(w,g); ok+=(value(F)==4 and at(F,Q(1))==0 and at(D(F),Q(1))==-2 and at(D(F),Q(-1))==2)
    neg+=any(at(D(D(F)),Q(i,10))>0 for i in range(-10,11))
check("exact: value 4 pi for %d polynomials F, in %d cases with K < 0 somewhere"%(n,neg),ok==n and neg>20)
check("control: F = 1/2 (1 - f^2), a cone at each pole, gives 2 pi and not 4 pi",value([Q(1,2),Q(0),Q(-1,2)])==2)
def profile(rho,L,m=20000):                                            # Simpson; rho'' from a difference quotient
    h=L/m; e=1e-4; v=[rho(i*h) for i in range(m+1)]; al=[0.]
    for i in range(m): al.append(al[-1]+h/6*(v[i]+4*rho((i+.5)*h)+v[i+1]))
    A=2*pi*al[-1]; f=[2*x/al[-1]-1 for x in al]; w=[1 if i in (0,m) else (4 if i%2 else 2) for i in range(m+1)]
    S=lambda y:h/3*sum(a*b for a,b in zip(w,y)); df=[4*pi*x/A for x in v]
    d2=[(rho(i*h+e)-2*v[i]+rho(i*h-e))/e**2 for i in range(m+1)]
    return A,2*pi*S([a*b for a,b in zip(f,v)]),2*pi*S([a*a*b for a,b in zip(f,v)]),2*pi*S([a*a*b-c*x*x for a,b,c,x in zip(df,v,d2,f)])
P=(("round",lambda s:sin(s)),("pear",lambda s:sin(s)*(1+.5*sin(s)**2*(1+cos(s)))),("dumbbell",lambda s:sin(s)*(1-.75*sin(s)**2+.2*sin(s)**2*cos(s))))
for name,rho in P:
    A,a,b,c=profile(rho,pi); check("%s: A = %.4f, int f = %.1e, 3 int f^2/A = %.8f, identity/4 pi = %.8f"%(name,A,a,3*b/A,c/4/pi),abs(a)<1e-8 and abs(3*b/A-1)<1e-8 and abs(c/4/pi-1)<1e-6)
A,a,b,c=profile(lambda s:.7*sin(s),pi); check("control: cones, slope .7 at the poles: identity/4 pi = %.6f, not 1"%(c/4/pi),abs(c/4/pi-.7)<1e-5)
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECK FAILED")
