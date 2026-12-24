#!/usr/bin/env python3
"""Program 12. NUMERICAL (floating point, proves nothing). Tries to refute the theorem 'one critical charge' and looks at two open questions.
The static equation is solved from the event horizon by static_mode.py; no deformation is used.  usage: numerics_unique.py D [grid]
 A  number of changes stable -> unstable along lines of fixed r_h/r_c, for every l = 2 .. D-4 (theorem: at most one, never back)
 B  the critical charge of each l at the same r_h/r_c: is l = 2 always the first to grow?
 C  lines of fixed M and Lambda, all l = 2 .. D-4 (theorem: at most one change; for l = 2 every hole grows if M >= M_c, else exactly one
    change, and the holes with little charge do not grow)"""
import sys,time; import numpy as np
from static_mode import theta_end,hole,selftest
t0=time.time(); D=int(sys.argv[1]); G=int(sys.argv[2]) if len(sys.argv)>2 else 48; n=D-2; N=n-1; good=selftest(); print('controls of static_mode.py:',good)
def line(rho,l,X):
    """A, delta for Q/Q_ext = X at r_h/r_c = rho"""
    m=(l-1)*(l+n); sc=rho**N; l0=(1-sc)/(rho**-2-sc); a=N/(n+1); q=X*X*(a-l0)/(a-l0*sc); lam=l0*(1-q*sc); b=(n+1)*(1-lam+q); A=(b+np.sqrt(b*b+16*m*q))/2
    qe=A*(A-2)/(2*n*A+4*m); return A,a*(1-qe)-lam,q,lam
def grows(rho,l,X,h=.08): A,d,_,_=line(rho,l,X); return theta_end(n,l,A,np.maximum(d,1e-13),h=h)[0]>0
rhos=np.array([.15,.25,.35,.45,.55,.65,.75,.85,.93,.98]); rhos=rhos[rhos**(-float(N))<1e8]   # keep r_c^N moderate
Xs=1-np.exp(np.linspace(np.log(1.),np.log(1e-6),G))
Ql={}
for l in range(2,max(3,D-3)):
    row=[]
    for rho in rhos:
        g=grows(rho,l,Xs); ch=np.where(g[1:]!=g[:-1])[0]
        if len(ch)>1 or (len(ch)==1 and not g[-1]): good=False; print('A VIOLATED',D,l,rho,Xs[ch])
        if len(ch)==0: row.append(0. if g[0] else np.nan); continue
        lo,hi=Xs[ch[0]],Xs[ch[0]+1]
        for _ in range(3): z=np.linspace(lo,hi,9); k=int((~grows(rho,l,z)).sum()); k=min(max(k,1),8); lo,hi=z[k-1],z[k]
        row.append((lo+hi)/2)
    Ql[l]=np.array(row); print(f'D={D} l={l}: 1-Q_l/Q_ext at r_h/r_c={list(map(float,rhos))}:',' '.join('never' if np.isnan(v) else f'{1-v:.3e}' for v in Ql[l]),flush=True)
print(f'A D={D}: at most one change on every line:',good)
ok2=~np.isnan(Ql[2]); first=all(np.all(np.isnan(Ql[l][ok2])|(Ql[l][ok2]>Ql[2][ok2])) for l in Ql if l>2); print(f'B D={D}: l=2 grows first at all these ratios where it is resolved (Q within 1e-6 of extremal is not):',first)
a=N/(n+1); qc=2/(N*(n-2)); mu_=lambda q:(2*(1+n*q)/(n+1))*(a*(1-q))**(N/2)                      # x lam^(N/2) on the lines r_h = r_c and extremal
def bis(F,lo,hi):
    for _ in range(80): c=(lo+hi)/2; lo,hi=(c,hi) if F(c)>0 else (lo,c)
    return (lo+hi)/2
top,muc=mu_(1/n),mu_(qc); okC=True; unres=0
for frac in (.02,.1,.3,.5,.7,.85,.95,.99,1.005,1.02):
    mu=frac*muc
    if mu>=top: continue
    qe=bis(lambda q:mu_(q)-mu,1/n,1.); le=a*(1-qe)                                                    # extremal end
    if mu<mu_(0): lb=bis(lambda L:mu-(1-L)*L**(N/2),0.,a)                                            # neutral end
    else: lb=a*(1-bis(lambda q:mu-mu_(q),0.,1/n))                                                   # end r_h = r_c
    t=np.exp(np.linspace(np.log(1e-6),np.log(1-1e-3),G)); lam=le+(lb-le)*t; q=mu*lam**(-N/2)-1+lam
    for l in range(2,max(3,D-3)):
        m=(l-1)*(l+n); b=(n+1)*(1-lam+q); A=(b+np.sqrt(b*b+16*m*q))/2; QE=A*(A-2)/(2*n*A+4*m); d=a*(1-QE)-lam
        g=theta_end(n,l,A,np.maximum(d,1e-13),h=.08)[0]>0; ch=np.where(g[1:]!=g[:-1])[0]                # t grows = less charge
        bad=len(ch)>1 or (len(ch)==1 and not g[0]) or (l==2 and frac>1 and not g.all()); unres+=int(l==2 and frac<1 and len(ch)!=1)
        if bad: okC=False; print('C VIOLATED',D,l,frac,g.astype(int))
        if l==2: print(f'C D={D} M/M_c={frac}: l=2 changes {len(ch)}'+(f", at q between {q[ch[0]+1]:.5f} and {q[ch[0]]:.5f}, extremal q {qe:.5f}" if len(ch) else ', every hole grows' if g.all() else ', no growth seen'),flush=True)
print(f'C D={D}: at most one change on every line of fixed mass and Lambda, as the theorem says:',okC,'; lines with M < M_c where the one change was not resolved:',unres); good&=okC
print(f'seconds {time.time()-t0:.1f}'); print('RESULT ALL CHECKS PASSED' if good else 'RESULT NOT PASSED'); sys.exit(0 if good else 1)
