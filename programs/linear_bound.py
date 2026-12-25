# Linear theory in the static patch of de Sitter space (Lambda = 3, radius 1): the energy identity, the examples with equality,
# the bound for the sum of the squares of the masses, and the C-metric as an exact control. No proof depends on this program.
from fractions import Fraction as Q
import random
import numpy as np
good=True
def check(name,ok):
    global good; good&=bool(ok); print("%-118s %s"%(name,"ok" if ok else "FAILED"))
random.seed(7); rng=np.random.default_rng(7)

# 1. The identity for smooth spherically symmetric matter without point masses, c = 0, exact arithmetic. Polynomials in t = r^2.
# rho and w are free, p_r = (1-t) w - rho, p_t from the conservation law; then
# E = int V rho = int V h' (rho + p(e,e)) + int_{horizon} z^2 rho, and the first integrand is r^2 [(rho + p_t)(1-u^2) + w u^2].
def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def add(a,b,s=1):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else Q(0))+s*(b[i] if i<len(b) else Q(0)) for i in range(n)]
radial=lambda a:sum(c/(2*i+3) for i,c in enumerate(a))          # int_0^1 a(r^2) r^2 dr
ok=wrong=0
for _ in range(200):
    rho=[Q(random.randint(-9,9),random.randint(1,5)) for _ in range(4)]; w=[Q(random.randint(-9,9),random.randint(1,5)) for _ in range(3)]
    P=add(mul([Q(1),Q(-1)],w),rho,-1)
    rdP=[2*i*c for i,c in enumerate(P)]                            # r dP/dr
    T=add(P,[x/2 for x in add(rdP,[Q(0)]+w,-1)])                   # p_t = P + (r/2)(P' - r w)
    E=radial(rho); inner=Q(2,3)*radial(add(rho,T))+Q(1,3)*radial(w); edge=sum(rho)/3   # unit 4 pi
    ok+=(E==inner+edge); wrong+=(E==inner and edge!=0)
check("identity for the energy with the horizon term, exact, 200 random matter distributions",ok==200)
check("control: without the horizon term the identity is wrong",wrong==0)

# 2. Black holes on an axis at the angles chi, joined by strings with tension = density; f = m tan(chi) is the outward force
def strings(m,chi):
    f=m*np.tan(chi); mu=max(0.,f.sum()); s=np.concatenate(([-1.],np.sin(chi),[1.])); E=(m*np.cos(chi)).sum(); low=mu
    for j in range(len(m)+1):
        if j: mu-=f[j-1]
        low=min(low,mu); E+=mu*(s[j+1]-s[j])
    return E,low
err=0; low=0
for _ in range(2000):
    n=rng.integers(1,6); chi=np.sort(rng.uniform(-1.5,1.5,n)); m=rng.uniform(.1,1,n); E,l=strings(m,chi); low=min(low,l)
    err=max(err,abs(E/((m/np.cos(chi)).sum()+abs((m*np.tan(chi)).sum()))-1))
check("strings: E = sum m/V + |sum m z/V|, largest relative error %.1e, all tensions >= 0"%err,err<1e-10 and low>-1e-10)
chi=.7; strut=np.cos(chi)-np.tan(chi)*(1-np.sin(chi))
check("control: a strut on the outer side (negative density) gives E = %.4f m, below the bound %.4f m"%(strut,(1+np.sin(chi))/np.cos(chi)),strut<1/np.cos(chi) and abs(strut-(1-np.sin(chi))/np.cos(chi))<1e-12)

# 3. Shell of dust around a ball with p = -rho: equality in the averaged bound
x=np.linspace(.05,1.5,300); V=np.cos(x); shell=V+np.tan(x)*np.sin(x)/3
check("shell: E/M = (1 + 2 V^2)/(3 V), smallest value %.5f = 2 sqrt(2)/3"%shell.min(),np.abs(shell-(1+2*V*V)/(3*V)).max()<1e-12 and abs(shell.min()-2*2**.5/3)<1e-4)
check("control: E >= sum m is false for the shell",shell.min()<.95)

# 4. All positions: E >= E_low = sum m V + largest eigenvalue of sum m x x^T/V >= m_1 + (sqrt 3/2) sum' m >= |m| + ((sqrt 3 - 1)/2) sum' m
k=3**.5/2; d1=d2=9.
for _ in range(20000):
    n=rng.integers(2,9); x=rng.normal(size=(n,3)); x*=(np.sin(np.arccos(rng.uniform(.01,1,n)))/np.linalg.norm(x,axis=1))[:,None]
    V=np.sqrt(np.maximum(1-(x*x).sum(1),1e-12)); m=np.exp(rng.uniform(-6,0,n)); low=(m*V).sum()+np.linalg.eigvalsh((x.T*(m/V))@x)[-1]
    rest=m.sum()-m.max(); d1=min(d1,(low-m.max()-k*rest)/m.sum()); d2=min(d2,(m.max()+k*rest-np.linalg.norm(m)-(k-.5)*rest)/m.sum())
check("20000 random configurations: both inequalities hold, smallest differences %.4f and %.4f"%(d1,d2),d1>-1e-9 and d2>-1e-9)
y=rng.normal(size=(4000,3)); y*=(.5**.5/np.linalg.norm(y,axis=1))[:,None]; low=.5**.5+np.linalg.eigvalsh(y.T@y/4000*2**.5)[-1]
check("control: with 0.99 in the place of sqrt(3)/2 the bound is false (4000 equal masses at V^2 = 1/2: %.4f)"%low,low<.99)

# 5. The C-metric with Lambda = 3 and one string: A_c = 4 pi (1 - 2 m (1 + sin)/cos) + O(m^2), A = tan
# The Einstein equations are tested exactly at random rational points, with rational 2-jets (value, gradient, Hessian) in the variables (y,x).
class Jet:
    def __init__(s,v,g=(0,0),h=(0,0,0)): s.v,s.g,s.h=Q(v),tuple(map(Q,g)),tuple(map(Q,h))      # h = (yy, yx, xx)
    def __add__(s,o): o=o if isinstance(o,Jet) else Jet(o); return Jet(s.v+o.v,[a+b for a,b in zip(s.g,o.g)],[a+b for a,b in zip(s.h,o.h)])
    __radd__=__add__
    def __neg__(s): return s*(-1)
    def __sub__(s,o): return s+(-o if isinstance(o,Jet) else -Q(o))
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        o=o if isinstance(o,Jet) else Jet(o); (a,b),(c,d)=s.g,o.g
        return Jet(s.v*o.v,[s.v*x+o.v*y for x,y in zip(o.g,s.g)],[s.v*o.h[0]+o.v*s.h[0]+2*a*c,s.v*o.h[1]+o.v*s.h[1]+a*d+b*c,s.v*o.h[2]+o.v*s.h[2]+2*b*d])
    __rmul__=__mul__
    def inv(s):
        v=1/s.v; a,b=s.g; return Jet(v,[-a*v*v,-b*v*v],[2*a*a*v**3-s.h[0]*v*v,2*a*b*v**3-s.h[1]*v*v,2*b*b*v**3-s.h[2]*v*v])
def einstein(L,y0,x0,m,A):
    # diagonal metric in the coordinates (t,y,x,phi) that depends on y and x only; the largest component of Ric - 3 g
    y,x=Jet(y0,(1,0)),Jet(x0,(0,1)); G=lambda s:1-s*s-2*m*A*s*s*s; F=y*y-2*m*A*y*y*y-(1+Q(L)/(3*A*A)); c=(A*A*(x+y)*(x+y)).inv()
    g=[-F*c,c*F.inv(),c*G(x).inv(),c*G(x)]; v=[a.v for a in g]; R4=range(4); Z=Q(0)
    d1=lambda i,k:g[i].g[k-1] if k in (1,2) else Z                                   # derivative of g_ii in the coordinate k
    d2=lambda i,k,l:g[i].h[k+l-2] if k in (1,2) and l in (1,2) else Z
    def low(a,b,c): return ((d1(a,c) if a==b else Z)+(d1(a,b) if a==c else Z)-(d1(b,a) if b==c else Z))/2
    def dlow(a,b,c,k): return ((d2(a,c,k) if a==b else Z)+(d2(a,b,k) if a==c else Z)-(d2(b,a,k) if b==c else Z))/2
    Ga=[[[low(a,b,c)/v[a] for c in R4] for b in R4] for a in R4]
    dGa=lambda a,b,c,k:dlow(a,b,c,k)/v[a]-low(a,b,c)*d1(a,k)/v[a]**2
    return max(abs(sum(dGa(a,b,c,a)-dGa(a,b,a,c)+sum(Ga[a][a][d]*Ga[d][b][c]-Ga[a][c][d]*Ga[d][b][a] for d in R4) for a in R4)-(3*v[b] if b==c else 0)) for b in R4 for c in R4)
pts=[(Q(random.randint(21,60),20),Q(random.randint(-9,9),10),Q(random.randint(1,9),100),Q(random.randint(5,20),10)) for _ in range(25)]
check("the C-metric solves the Einstein equations with Lambda = 3, exact at 25 rational points",all(einstein(3,*q)==0 for q in pts))
check("control: with Lambda = 2 in the metric it does not",all(einstein(2,*q)!=0 for q in pts))
def areas(m,a,side):
    xr=np.sort(np.roots([-2*m*a,-1,0,1]).real); xs,xn=xr[-2],xr[-1]                  # roots near -1 and 1
    yr=np.sort(np.roots([-2*m*a,1,0,-1-1/a**2]).real); yc,yh=yr[-2],yr[-1]
    reg=xn if side>0 else xs; per=4*np.pi/abs(-2*reg-6*m*a*reg**2)
    f=lambda y:per/a**2*(1/(xs+y)-1/(xn+y)); return f(yc),f(yh)
ok=True; txt=[]
for th in (.3,.8,1.2):
    m=1e-6; a=np.tan(th); s=[]
    for side in (1,-1):
        Ac,Ah=areas(m,a,side); s.append((4*np.pi-Ac)/(8*np.pi*np.sqrt(Ah/(16*np.pi))))
    e=[(1+np.sin(th))/np.cos(th),(1-np.sin(th))/np.cos(th)]; txt.append("%.4f/%.4f"%(s[0],e[0])); ok&=abs(s[0]/e[0]-1)<1e-3 and abs(s[1]/e[1]-1)<1e-3
check("C-metric with a string, loss of area/(8 pi m) against (1 + sin)/cos: "+", ".join(txt)+"; with a strut (1 - sin)/cos",ok)
print("RESULT ALL CHECKS PASSED" if good else "RESULT SOME CHECKS FAILED")
