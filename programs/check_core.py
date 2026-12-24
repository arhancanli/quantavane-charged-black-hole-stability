"""Program 11. Second, separate exact check of the core of Section 9. It starts from the long potential as printed in arXiv:1001.0019, eq. (7), (9), (11),
and shares no code with programs 9 and 10. G is the Theta of the paper, K0 the varkappa, B the script B. No numpy."""
# Dual numbers (value, derivative) give exact derivatives with respect to the charge.
import sys
from fractions import Fraction as F
import random
random.seed(20261224)
def rq(a,b,d=97): return F(random.randint(a*d+1,b*d-1),d)
class Du:                      # a + b*eps
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def _(o): return o if isinstance(o,Du) else Du(o)
    def __add__(s,o): o=Du._(o); return Du(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return Du(-s.a,-s.b)
    def __sub__(s,o): return s+(-Du._(o))
    def __rsub__(s,o): return Du._(o)-s
    def __mul__(s,o): o=Du._(o); return Du(s.a*o.a,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def inv(s): return Du(1/s.a,-s.b/s.a**2)
    def __truediv__(s,o): return s*Du._(o).inv()
    def __rtruediv__(s,o): return Du._(o)*s.inv()
    def __pow__(s,k):
        r=Du(1)
        for _ in range(k): r=r*s
        return r
def printed_V_over_f(n,m,lam,M2,dl,r):           # V_-/f = U/(64 r^2 H^2), K=1; M2 = 2M, dl = delta
    N=n-1; X=M2/r**N; Y=lam*r*r; e=1+m*dl
    U=(-4*n**3*(n+2)*(n+1)**2*e**2*X**2+48*n*n*(n+1)*(n-2)*m*e*X-16*(n-2)*(n-4)*m*m)*Y \
      -n**3*(3*n-2)*(n+1)**4*dl*e**3*X**4-4*n*n*(n+1)**2*e**2*((n+1)*(3*n-2)*m*dl-n*n)*X**3 \
      +4*(n+1)*e*(m*(n-2)*(n-4)*(n+1)*(m+n*n)*dl+4*n*(2*n*n-3*n+4)*m+n*n*(n-2)*(n-4)*(n+1))*X**2 \
      -16*m*((n+1)*m*(-4*m+3*n*n*(n-2))*dl+3*n*(n-4)*m+3*n*n*(n+1)*(n-2))*X+64*m**3+16*n*(n+2)*m*m
    H=m+F(n*(n+1),2)*e*X
    return U/(64*r*r*H*H)
def hole(n,m,A,rc=None,lam=None,mass=None):
    """horizon at 1, charge from A. rc fixed, or lam fixed."""
    N=n-1
    if rc is not None:
        sc=1/F(rc)**N; l0=(1-sc)/(F(rc)**2-sc)
        q=(A*A-(n+1)*A*(1-l0))/(4*m+(n+1)*A*(1+l0*sc)); lam=l0*(1-q*sc)
    else: q=(A*A-(n+1)*A*(1-lam))/(4*m+(n+1)*A)
    x=1-lam+q
    return dict(n=n,m=m,A=A,q=q,lam=lam,x=x,dl=(A/((n+1)*x)-1)/m)
def geo(h,r):
    n,m,A,q,lam,x=[h[k] for k in ('n','m','A','q','lam','x')]; N=n-1; s=1/(r if isinstance(r,Du) else F(r))**N
    f=1-lam*r*r-x*s+q*s*s; fp=-2*lam*r+N*(x*s-2*q*s*s)/r
    H=m+A*s*F(n,2); w=A*s*F(n,2)/H; k2=m+n; U=k2*(1-w*F(2*N,n))
    hh=(F(n,2)-1-N*w)/r; wp=-N*w*(1-w)/r                   # h'/h, w'
    return dict(s=s,f=f,fp=fp,w=w,U=U,hh=hh,wp=wp,hhp=-hh/r-N*wp/r)   # (h'/h)'
def static_jet(h,r,a,b):
    """Phi=a, Phi'=b at r, Phi'' from f(f Phi')'=V Phi with the PRINTED V. returns u,u',u'' for u=h Phi with h(r)=1"""
    g=geo(h,r); V=printed_V_over_f(h['n'],h['m'],h['lam'],h['x'],h['dl'],r)
    c=(V*a-g['fp']*b)/g['f']
    h1=g['hh']; h2=g['hhp']+h1*h1
    return g,a,b+h1*a,c+2*h1*b+h2*a
cnt={}
def ok(name,z): cnt.setdefault(name,[0,0]); cnt[name][0 if z==0 else 1]+=1
def Cprinted(h,r,P,Pp):        # C from V + f S' - S^2 = f C/r^2, S = f h'/h + P/r, V printed
    g=geo(h,r); V=printed_V_over_f(h['n'],h['m'],h['lam'],h['x'],h['dl'],r); f=g['f']
    S=f*g['hh']+P/r; Sp=g['fp']*g['hh']+f*g['hhp']+Pp/r-P/(r*r)
    return r*r*(V+Sp-S*S/f)
for n in range(3,14):
  N=n-1
  for _ in range(4):
    m=rq(1,30); K0=(m+n)/F(n); rc=1+rq(0,3); r=1+(rc-1)*rq(0,1); A2=rq(1,40); A1=A2*rq(0,1)
    h2=hole(n,m,A2,rc=rc); g2,u,u1,u2=static_jet(h2,r,rq(-3,3),rq(-3,3)); f=g2['f']; w=g2['w']
    if f==0 or u==0 or u1==0: continue
    # 1 static equation in the short form
    y_p=g2['fp']*u1+f*u2-2*g2['hh']*f*u1
    ok('1 static equation, printed V = short form',y_p-g2['U']*u/r**2)
    # 2 linear equation of G = K0 u + r f u'
    G=K0*u+r*f*u1; Gp=K0*u1+f*u1+r*g2['fp']*u1+r*f*u2
    ok('2 r G\' = [K0/f+N(1-2w)]G - K0(K0/f-1)u',r*Gp-((K0/f+N*(1-2*w))*G-K0*(K0/f-1)*u))
    ok('  control: K0 replaced by K0+1/7',0 if r*Gp-(((K0+F(1,7))/f+N*(1-2*w))*G-K0*(K0/f-1)*u)!=0 else 1)
    # 3 deformation built from the static solution, tested on ANOTHER hole with the printed V of that hole
    P=-r*f*u1/u; Pp=-(f*u1+r*g2['fp']*u1+r*f*u2)/u+r*f*u1*u1/u**2
    ok('3 C=0 at its own hole',Cprinted(h2,r,P,Pp))
    h1=hole(n,m,A1,rc=rc); g1=geo(h1,r)
    ok('4 C(P;hole 1)=2N(w2-w1)(K0-P)+P^2(1/f2-1/f1), same r_c',Cprinted(h1,r,P,Pp)-(2*N*(w-g1['w'])*(K0-P)+P*P*(1/f-1/g1['f'])))
    ok('  control: K0-P replaced by K0+P',0 if Cprinted(h1,r,P,Pp)-(2*N*(w-g1['w'])*(K0+P)+P*P*(1/f-1/g1['f']))!=0 else 1)
    h3=hole(n,m,A1,lam=h2['lam']); g3=geo(h3,r)
    if g3['f']!=0: ok('5 the same at equal Lambda',Cprinted(h3,r,P,Pp)-(2*N*(w-g3['w'])*(K0-P)+P*P*(1/f-1/g3['f'])))
    # 6 derivative with respect to the charge at fixed r_c, exact, by dual numbers in A
    hd=hole(n,m,Du(A2,1),rc=rc); gd=geo(hd,Du(r)); qA=hd['q'].b
    Cd=Cprinted(hd,Du(r),Du(P),Du(Pp)).b/qA; fq=gd['f'].b/qA; wq=gd['w'].b/qA
    ok('6 dC/dq at fixed P = -2N w_q (K0-P) + P^2 f_q/f^2',Cd-(-2*N*wq*(K0-P)+P*P*fq/f**2))
    # 7 density of dE/dq at fixed u: = f_q u'^2/h^2 - 2N w_q uG/(r^2h^2) + d/dr[-2 (H_q/H) u y], h(r)=1, h_q/h = w A_q/A
    Aq=1/qA; e0=f*u1*u1+g2['U']*u*u/r**2
    dens=fq*u1*u1+gd['U'].b/qA*u*u/r**2-2*(w*Aq/A2)*e0
    tot=-2*Aq/A2*(g2['wp']*u*f*u1+w*(u1*f*u1+u*y_p))
    ok('7 density of dE/dq',dens-(fq*u1*u1-2*N*wq*u*G/r**2+tot))
    # 8 signs between the horizons, for q in (0,1) only
    if h2['q']>0 and h2['q']<1 and N*(1-h2['q'])-(n+1)*h2['lam']>=0: ok('8 0<f<1, f_q<0, w_q>0 (true holes)',0 if 0<f<1 and fq<0 and wq>0 else 1)
    # 9 fixed mass and Lambda, same g=P/f: C1 = 2N(w2-w1)(K0-f1 g)+th s^2 Z/f2, printed V of both
    th=rq(0,1)
    X1=dict(h2); q1=h2['q']-th; X1['q']=q1; a1=rq(1,20)       # A free: the formula is algebra in (f,w); use the short form of C
    f1=f-th*g2['s']**2; H1=m+a1*g2['s']*F(n,2); w1=a1*g2['s']*F(n,2)/H1; gg=P/f; ggp=Pp/f-P*g2['fp']/f**2
    f1p=g2['fp']+2*N*th*g2['s']**2/r
    if f1!=0:
        C1=(m+n)*(1-w1*F(2*N,n))+r*(f1p*gg+f1*ggp)-N*f1*gg+2*N*w1*f1*gg-f1*gg*gg
        Z=g2['U']+(r*g2['fp']+2*N*f)*gg
        ok('9 fixed mass, formula for C with the same g',C1-(2*N*(w-w1)*(K0-f1*gg)+th*g2['s']**2*Z/f))
        ok('  B has no charge',r*g2['fp']+2*N*f-(2*N-2*n*h2['lam']*r*r-N*h2['x']*g2['s']))
for k,v in cnt.items(): print('%-70s pass %3d fail %d'%(k,*v))
bad=[k for k,v in cnt.items() if v[1]>0 or v[0]==0]
print('RESULT ALL CHECKS PASSED' if not bad and len(cnt)>=12 else 'RESULT NOT PASSED: '+', '.join(bad)); sys.exit(0 if not bad and len(cnt)>=12 else 1)
