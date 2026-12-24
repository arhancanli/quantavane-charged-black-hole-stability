#!/usr/bin/env python3
"""Program 10. Exact rational arithmetic for Section 9.5 of the paper (Theorem 14, fixed mass and Lambda). No floating point decides anything.
In this file S, B, J, U are the Sigma, B, j, U of the paper, G = -U/B is g_0, z = r_U/r.
Point data: r = 1 by scaling, w in (0,1), Y = lam r^2, X = x s = 2M/r^N, Z0 = q s^2 = Q^2/r^(2N). U = k2(1-2Nw/n), r U' = (2N^2 k2/n) w(1-w)."""
from fractions import Fraction as Q
import random, sys
random.seed(777)
def rnd(a,b,d=997): return Q(a)+(Q(b)-Q(a))*Q(random.randint(1,d-1),d)
def Cdef(n,k2,w,f,rfp,g,rgp):
    """C for u'/u = -g/r: C = -(r^2h^2/u)[(f u'/h^2)' - U u/(r^2 h^2)], from the flux -f g u/(r h^2), at r = 1"""
    N=n-1; dh=Q(n,2)-1-N*w; U=k2*(1-2*N*w/Q(n))
    dflux=-(rfp*g+f*rgp-f*g*g-f*g-2*f*g*dh)               # ( f g u /(r h^2) )' / (u/h^2)
    return -(dflux-U)
def part_a(bad=0):
    """S B^2 = U(U+J)+2N k2(1-w)(3Nw/n-1)B ; C(f G0) = -f S for G0 = -U/B"""
    for _ in range(400):
        n=random.randint(3,30); N=n-1; k2=rnd(n,9*n); w,Y,X,Z0=rnd(0,1),rnd(0,2),rnd(0,2),rnd(0,1)
        U=k2*(1-Q(2*N,n)*w); rU=Q(2*N*N,n)*k2*w*(1-w); B=2*N-2*n*Y-N*X; rB=N*N*X-4*n*Y; J=2*n*(n+1)*Y-2*N*N
        if B==0: continue
        G=-U/B; rG=-rU/B+U*rB/B**2; S=G*G+N*(3-2*w)*G-rG
        if S*B*B!=U*(U+J)+2*N*k2*(1-w)*((3+Q(bad,100))*N*w/Q(n)-1)*B: return False
        f=1-Y-X+Z0; rf=-2*Y+N*X-2*N*Z0
        if rf+2*N*f!=B or Cdef(n,k2,w,f,rf,G,rG)!=-f*S: return False
    return True
def part_b(constraint=True):
    """S B^2 >= U^2 in the zones U<0<B and B<0<U if B(r_U) >= 0; r_U/r = z rational, tau = z^N"""
    c=[0,0]
    for _ in range(6000):
        n=random.randint(3,16); N=n-1; k2=rnd(n,9*n); z=rnd(Q(1,2),2); tau=z**N; w=tau*n/(n-2+n*tau); Y,X=rnd(0,Q(3,2)),rnd(0,3)*min(tau,1)
        U=k2*(1-Q(2*N,n)*w); B=2*N-2*n*Y-N*X; J=2*n*(n+1)*Y-2*N*N
        if U!=-k2*(tau-1)*(1-w): return False,c
        if constraint and 2*N-2*n*Y*z*z-N*X/tau<0: continue
        zone=0 if U<0<B else 1 if B<0<U else None
        if zone is None: continue
        c[zone]+=1
        if U*(U+J)+2*N*k2*(1-w)*(3*N*w/Q(n)-1)*B<U*U: return False,c
    return min(c)>100,c
def part_c():
    """finite transport: f1 = f2 - th s^2, same g: C(f1 g; f1,w1) = C(f2 g; f2,w2) + 2N(w2-w1)(K0-f1 g) + th s^2 [2N g + (U2 + r f2' g - C2)/f2]"""
    for _ in range(400):
        n=random.randint(3,30); N=n-1; k2=rnd(n,9*n); w1,w2,f2,th=rnd(0,1),rnd(0,1),rnd(0,1),rnd(0,1); rf2,g,rg=rnd(-5,5),rnd(-3,9),rnd(-9,9)
        C2=Cdef(n,k2,w2,f2,rf2,g,rg); C1=Cdef(n,k2,w1,f2-th,rf2+2*N*th,g,rg); U2=k2*(1-Q(2*N,n)*w2)
        if C1!=C2+2*N*(w2-w1)*(k2/n-(f2-th)*g)+th*(2*N*g+(U2+rf2*g-C2)/f2): return False
    return True
def part_d():
    """neutral holes: r_U > 1 implies B(r_U) > 0 (m > n-2); Nariai line: log derivative of x lam^(N/2) is (n+1)(1-nq)/(2(1+nq)(1-q)) > 0 for q < 1/n;
    at q_c = 2/(N(n-2)) on the Nariai line A = 2m/(n-2) for l = 2, that is r_U = r_B = r_h"""
    c=0
    for _ in range(4000):
        n=random.randint(3,14); N=n-1; m=rnd(n-2,6*n); z=1+rnd(0,Q(6,10)); X=z**N; x=X*2*m/((n+1)*(n-2))          # A = (n+1)x, r_U^N = A(n-2)/(2m) = X
        if x>=1 or (n+1)*x<2: continue
        c+=1
        if not 2*N-2*n*(1-x)*z*z-N*x/X>0: return False
    for n in range(5,120):
        N=n-1; q=rnd(0,Q(1,n)); d=Q(n)/(1+n*q)-Q(N,2)/(1-q)
        if d!=Q(n+1)*(1-n*q)/(2*(1+n*q)*(1-q)): return False
        qc=Q(2,N*(n-2)); A=Q(2*(n+2),n-2)
        if A*A-2*(1+n*qc)*A!=4*(n+2)*qc: return False
    return c>200
if __name__=='__main__':
    b,cb=part_b(); nb,_=part_b(False)
    R={'S formula and C(f G0) = -f S':part_a(),'control: factor 3.01 rejected':not part_a(1),f'S B^2 >= U^2 at random points of both zones {cb}':b,'control: without r_U <= r_B it fails':not nb,'finite transport at fixed mass':part_c(),'neutral line, Nariai line':part_d()}
    for a,v in R.items(): print(f'{a}: {v}')
    ok=all(R.values()); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT NOT PASSED'); sys.exit(0 if ok else 1)
