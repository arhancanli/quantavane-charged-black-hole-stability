# Static scalar-type mode (Phi_-, sigma = 0) of a charged round hole with Lambda > 0; U may be replaced by U - eps k^2. NUMERICAL (floating point), not a proof.
# Units r_h = 1, y = r^N - 1, s = 1/(1+y). Data: n = D-2, l, A, delta = lam_e(A) - lam. A hole is unstable iff theta_end > 0.
import numpy as np
def hole(n,l,A,d):
    N=n-1.; m=(l-1.)*(l+n); k2=l*(l+N)
    qe=A*(A-2)/(2*n*A+4*m); le=N*(1-qe)/(n+1); be=4*m/((n+1)*A)       # be = c/a
    lam=le-d; q=qe-d/(1+be)
    return N,m,k2,qe,le,be,lam,q
def fK(n,y,qe,be,d):
    """f/y without cancellation: f = f_e + d*g"""
    N=n-1.; s=1/(1+y); v=y*s; phi=((n+2)*qe-1)/(n+1)
    z=2./N; r2m=np.expm1(z*np.log1p(y))                                # r^2-1
    t=N*r2m-2*v-v*v                                                    # O(v^3)
    c3=N*z*(z+1)*(z+2)/6; c4=c3*(z+3)/4; c5=c4*(z+4)/5
    c2=N*z*(z+1)/2-1                                                   # = (N+2)/N - 1 = 2/N
    ser=v**2*(c2+v*(c3+v*(c4+v*c5)))
    t=np.where(v<1e-3,ser,t)
    fe=phi*v*v-(1-qe)/(n+1)*t
    g=r2m+(be*v+2*v-v*v)/(1+be)
    return (fe+d*g)/y
def yc_of(n,qe,be,d):
    lo=np.full_like(d,1e-14); hi=np.full_like(d,1e17)
    # f/y positive near 0 (if f'(1)>0), one zero: cosmological horizon
    for _ in range(80):
        mid=np.sqrt(lo*hi); p=fK(n,mid,qe,be,d)>0
        lo=np.where(p,mid,lo); hi=np.where(p,hi,mid)
    yc=np.sqrt(lo*hi); assert np.all(yc<1e16),'cosmological horizon not found: r_c^N above 1e16'
    return yc
def theta_end(n,l,A,d,h=0.05,tmax=14.,eps=0.,path=False):
    A,d,eps=np.broadcast_arrays(np.asarray(A,float),np.asarray(d,float),np.asarray(eps,float)); A=A.ravel(); d=d.ravel(); eps=eps.ravel()
    N,m,k2,qe,le,be,lam,q=hole(n,l,A,d)
    assert np.all(d>0) and np.all(A>0),'only non-extremal holes'
    yc=yc_of(n,qe,be,d); phi=np.abs((n+2)*qe-1)/(n+1)
    kap=d*(2+N*(be+2)/(1+be)); v0=kap/N/np.maximum(phi,1e-3)
    t0=np.log(np.minimum(v0,1.)*1e-5/yc); steps=int(np.ceil((tmax-t0.min())/h)); H=(tmax-t0)/steps
    def co(t):
        e=np.exp(t); y=yc*e/(1+e); w1=yc/(1+e)                          # yc-y
        F=fK(n,y,qe,be,d); s=1/(1+y)
        K=yc*(1+y)*N*F/w1
        Hm=m+n*A*s/2; U=k2*(2*m-(n-2)*A*s)/(2*Hm)-eps*k2; w=n*A*s/2/Hm
        return y,F,K,U,w
    def rhs(t,th):
        y,F,K,U,w=co(t); e=1e-4
        dl=(np.log(co(t+e)[2])-np.log(co(t-e)[2]))/(2*e)
        S,C=np.sin(th),np.cos(th)
        return S*S-(F*y*U/K**2)*C*C-((F*y/K)*(2*N*w-N)+dl)*S*C
    th=np.zeros_like(A); t=t0.copy()
    y,F,K,U,w=co(t); th=np.arctan(-U*y*F/kap/K)
    Ys,Gs=[],[]
    for i in range(steps):
        a=rhs(t,th); b=rhs(t+H/2,th+H/2*a); c=rhs(t+H/2,th+H/2*b); dd=rhs(t+H,th+H*c)
        th=th+H/6*(a+2*b+2*c+dd); t=t+H
        if path: y,F,K,U,w=co(t); Ys.append(y); Gs.append(K*np.tan(th)/(y*F)/(N*(1+y)))   # -d log(u)/dy
    if path: return np.array(Ys).T,np.array(Gs).T,yc,th
    assert np.all(np.isfinite(th)),'integration failed'
    return th,yc,q,lam,le,qe
def threshold(n,l,A,lo,hi,passes=4,k=9,**kw):
    """largest delta/lam_e in [lo,hi] with an instability, by sign only (4 passes of refinement); 0 if none, hi if always"""
    A=np.asarray(A,float); N,m,k2,qe,le,be,_,_=hole(n,l,A,0*A)
    a=np.full(len(A),np.log(lo)); b=np.full(len(A),np.log(hi)); g=np.linspace(0,1,k)
    for p in range(passes):
        X=a[:,None]+(b-a)[:,None]*g[None,:]
        th=theta_end(n,l,A[:,None],le[:,None]*np.exp(X),**kw)[0].reshape(len(A),-1)>0
        cnt=th.sum(1); j=np.clip(cnt-1,0,k-2); r=np.arange(len(A))
        if p==0: none=cnt==0; alle=cnt==k
        a,b=X[r,j],X[r,j+1]
    t=np.exp((a+b)/2); t[none]=0; t[alle]=hi
    return t,le,qe,be
def coords(n,A,d,le,qe,be):
    q=qe-d/(1+be); yc=yc_of(n,qe,be,d); N=n-1.
    sc=1/(1+yc); rc=(1+yc)**(1/N)
    # Q_ext^2 at the same r_c: N(1-q)/(n+1) = (1-sc)(1-q sc)/(rc^2-sc)
    a=N/(n+1.); b=(1-sc)/(rc**2-sc); qx=(a-b)/(a-b*sc)
    return 1/rc,np.sqrt(q/qx),q,sc
def at_ratio(n,l,rho,q):
    """A and delta of the hole with r_h/r_c = rho and charge q"""
    N=n-1; m=(l-1)*(l+n); sc=rho**N; l0=(1-sc)/(rho**-2-sc); lam=l0*(1-q*sc); b=(n+1)*(1-lam+q); A=(b+np.sqrt(b*b+16*m*q))/2
    return A,N*(1-A*(A-2)/(2*n*A+4*m))/(n+1)-lam
def selftest():
    """controls: (1) the closed threshold q = 2/((D-3)(D-4)) for r_h -> r_c; (2) a shift of U by -+0.3 k^2 must turn 'stable' into 'unstable' and back;
    (3) the computed g = -r u'/u satisfies r g' = g^2+N(1-2w)g-(U+r f' g)/f, and does not satisfy the same equation with 1-w instead of 1-2w"""
    for n in (5,9):
        c=2/((n-1)*(n-2)); A,d=at_ratio(n,2,.998,np.array([.96*c,1.04*c,.96*c,1.04*c])); a=theta_end(n,2,A,d,h=.2,eps=np.array([0.,0.,.3,-.3]))[0]>0
        if list(a)!=[False,True,True,False]: return False
    n,l=6,2; N=n-1.; A,d=at_ratio(n,l,.6,np.array([.3])); Y,G,yc,_=theta_end(n,l,A,d,h=.05,path=True); _,m,k2,qe,le,be,lam,q=hole(n,l,A,d)
    y,g=Y[0],N*(1+Y[0])*G[0]; j=np.where((y>.02*yc[0])&(y<.6*yc[0]))[0]; rg=N*(1+y[j])*(g[j+1]-g[j-1])/(y[j+1]-y[j-1]); y,g=y[j],g[j]; s=1/(1+y); r2=(1+y)**(2/N); x=1-lam+q
    f=1-lam*r2-x*s+q*s*s; rf=-2*lam*r2+N*x*s-2*N*q*s*s; w=(n*A*s/2)/(m+n*A*s/2); U=k2*(1-2*N*w/n)
    res=lambda c:np.abs(rg-(g*g+N*(1-c*w)*g-(U+rf*g)/f)).max()/np.abs(U).max()
    return bool(res(2)<1e-2 and res(1)>.1)
if __name__=='__main__':
    import sys; ok=selftest(); print('static_mode.py: controls',ok); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT NOT PASSED'); sys.exit(0 if ok else 1)
