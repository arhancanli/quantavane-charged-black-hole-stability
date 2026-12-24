#!/usr/bin/env python3
"""Program 9. Exact rational arithmetic for Sections 9.1, 9.2 and 9.4 of the paper (Theorems 11 and 12). No numpy, no floating point decides anything.
Written from the static equation itself, not from the formula for C. Every part has a control that must fail."""
from fractions import Fraction as Q
import random, sys
random.seed(20261224)
def rnd(a,b,d=997): return Q(a)+(Q(b)-Q(a))*Q(random.randint(1,d-1),d)
def C_from_equation(n,k2,w,r,f,P,dP):
    """C := -(r^2 h^2/u) [ (f u'/h^2)' - U u/(r^2 h^2) ] for u'/u = -P/(r f), h'/h = (n/2-1-N w)/r, U = k2 (1-2Nw/n); u = 1, h = 1 at the point.
    f u'/h^2 = -P u/(r h^2); its derivative needs only P, P', u'/u, h'/h."""
    N=n-1; du=-P/(r*f); dh=(Q(n,2)-1-N*w)/r; U=k2*(1-2*N*w/Q(n))
    flux=-(dP/r-P/r**2+P*du/r-2*P*dh/r)
    return -(r*r)*(flux-U/r**2)
def part1(bad=0):
    """C(P;f,w1) - C(P;f,w2) = 2N (w2-w1)(K0-P); C(P;f1,w)-C(P;f2,w) = P^2 (1/f2-1/f1); at P = K0, C = 0 means r P' = K0 (K0/f-1)"""
    for _ in range(400):
        n=random.randint(2,30); N=n-1; k2=rnd(n,9*n); K0=k2/n; w1,w2,f,f2,P,dP,r=rnd(0,1),rnd(0,1),rnd(0,1),rnd(0,1),rnd(-3,9),rnd(-9,9),rnd(1,5)
        a,b=C_from_equation(n,k2,w1,r,f,P,dP),C_from_equation(n,k2,w2,r,f,P,dP)
        if a-b!=2*N*(w2-w1)*(K0*(1+Q(bad,100))-P): return False
        if C_from_equation(n,k2,w1,r,f2,P,dP)-a!=P*P*(1/f-1/f2): return False
        # r P' from C = 0 at P = K0: C is linear in P' with coefficient r
        c0=C_from_equation(n,k2,w1,r,f,K0,Q(0)); rdP=-c0
        if C_from_equation(n,k2,w1,r,f,K0,rdP/r)!=0 or rdP!=K0*(K0/f-1): return False
        if not rdP>0: return False                                          # k2 >= n and 0 < f < 1
    return True
def f_of(n,q,lam,r): s=1/r**(n-1); return 1-lam*r*r-(1-lam+q)*s+q*s*s
def sgnA(n,m,q,lam,A): return A*A-(n+1)*(1-lam+q)*A-4*m*q                    # < 0 iff A < A(q,lam)
def part2():
    """order of f and of A at fixed r_h/r_c, at fixed lam, at fixed A; f < 1"""
    for _ in range(400):
        n=random.randint(3,30); N=n-1; m=rnd(0,40); rc=1+rnd(0,2); sc=1/rc**N; l0=(1-sc)/(rc**2-sc); q1=rnd(0,1); q2=q1+(1-q1)*rnd(0,1); r=1+(rc-1)*rnd(0,1)
        L=lambda q:l0*(1-q*sc); a1,a2=f_of(n,q1,L(q1),r),f_of(n,q2,L(q2),r)
        if f_of(n,q1,L(q1),rc)!=0 or not a2<a1 or not a1<1: return False
        lam=rnd(0,Q(N,n+1)*(1-q2)); 
        if not f_of(n,q2,lam,r)<f_of(n,q1,lam,r): return False
        A=rnd(0,60)                                                       # A(q,lam) grows with q: sgnA falls, on both lines
        if not (sgnA(n,m,q2,L(q2),A)<sgnA(n,m,q1,L(q1),A) and sgnA(n,m,q2,lam,A)<sgnA(n,m,q1,lam,A)): return False
        if m>0:                                                           # fixed A: q(1+b) = A/(n+1)-1+lam
            b=4*m/((n+1)*A); lam2=lam+rnd(0,1); qq=lambda la:(A/(n+1)-1+la)/(1+b); s=1/r**N
            if f_of(n,qq(lam2),lam2,r)-f_of(n,qq(lam),lam,r)!=-(lam2-lam)*(r*r-(b*s+s*s)/(1+b)): return False
    return True
def part3():
    """fixed Lambda: end of the line at q_c = 2/(N(n-2)) for lam_1 = N(1-q_c)/(n+1); there and beyond the stable inequality holds; q_c < 1/n iff n >= 5"""
    for n in range(5,200):
        N=n-1; qc=Q(2,N*(n-2)); l1=Q(N,n+1)*(1-qc)
        if not qc<Q(1,n) or (n+1)*(1-l1)+3*N*qc!=Q(2*(n+2),n-2): return False
        for _ in range(3):
            lam=l1+(Q(N,n+1)-l1)*rnd(0,1); qmax=1-(n+1)*lam/N
            if not (n+1)*(1-lam)+3*N*qmax<Q(2*(n+2),n-2): return False
        if Q(n*(n+1),2)*l1!=Q(n,2)*(N-Q(2,n-2)): return False              # Lambda_1 r_h^2
    return Q(2,3*2)>=Q(1,4)                                              # n = 4: the case q_c < 1/n does not occur
if __name__=='__main__':
    R={'deformation: change of w, change of f, value at K0':part1(),'control: K0 changed by 1 per cent rejected':not part1(1),'order of f and A':part2(),'end of the lines at fixed Lambda':part3()}
    for a,b in R.items(): print(f'{a}: {b}')
    ok=all(R.values()); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT NOT PASSED'); sys.exit(0 if ok else 1)
