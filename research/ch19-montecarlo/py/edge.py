"""Two-dimensional conduction at the edge of a plate (Chapter 19): meat 0.51 mm, cladding 0.38 mm, margin 1.75 mm without fuel.

Half thickness x, width y; h = 17011 W/(m2 K) on the face, k = 50 (meat) and 180 (cladding), adiabatic ends.
Reads results/strip-above-trap.txt (py/power.py) for the plates whose edge faces the water trap. Writes results/edge.txt.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.optimize import curve_fit
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
a=.255e-3;t=.38e-3;km=50.;kc=180.;h=17011.;b=1.75e-3;qm=2.2926e5
def solve(F,Ly=31.5e-3,ny=700,nx1=8,nx2=8):
    dx=np.r_[np.full(nx1,a/nx1),np.full(nx2,t/nx2)]
    # graded y: fine near edge
    yf=np.r_[np.linspace(-b,0,36)[:-1],np.linspace(0,8e-3,161)[:-1],np.linspace(8e-3,Ly,120)]
    dy=np.diff(yf);yc=(yf[1:]+yf[:-1])/2;NX=len(dx);NY=len(dy);K=np.full((NX,NY),kc);K[:nx1,yc>0]=km
    S=np.zeros((NX,NY));S[:nx1,:]=np.where(yc>0,F(np.maximum(yc,0)),0)*qm/a
    id=np.arange(NX*NY).reshape(NX,NY);R=[];C=[];V=[];D=np.zeros(NX*NY);B=(S*dx[:,None]*dy[None]).ravel()
    def link(i,j,g):
        R.extend([i,j]);C.extend([j,i]);V.extend([-g,-g]);np.add.at(D,i,g);np.add.at(D,j,g)
    g=dy[None]/(dx[:-1,None]/2/K[:-1]+dx[1:,None]/2/K[1:]);link(id[:-1].ravel(),id[1:].ravel(),g.ravel())
    g=dx[:,None]/(dy[None,:-1]/2/K[:,:-1]+dy[None,1:]/2/K[:,1:]);link(id[:,:-1].ravel(),id[:,1:].ravel(),g.ravel())
    D[id[-1]]+=dy/(1/h+dx[-1]/2/kc)
    A=sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(NX*NY,)*2)+sp.diags(D)
    T=sl.spsolve(A.tocsc(),B).reshape(NX,NY); q=T[-1]/(1/h+dx[-1]/2/kc); return yc,T[0],q/h,q/qm

out = open(f"{RES}/edge.txt", "w", encoding="utf-8", newline="\n")
P = lambda *a: print(*a, file=out)
y, Tc, Tw, q = solve(lambda y: 1 + 0 * y); mid = Tc[-1]
P("uniform power: rise of the centre of the meat above the water, middle of the plate", f"{mid:.3f} K at the mean flux")
P("mm from the meat edge | centre cooler than the one-dimensional value (K): at the mean flux, at 2.52 times")
for d in (0, 1, 2, 3, 4, 5, 6, 8):
    j = np.searchsorted(y, d * 1e-3); P(f"{d:3d} {mid - Tc[j]:8.2f} {2.52 * (mid - Tc[j]):8.2f}")
yy, f = np.loadtxt(f"{RES}/strip-above-trap.txt").T; yy = yy * 1e-3
G = lambda y, A1, l1, A2, l2, c: c + A1 * np.exp(-y / l1) + A2 * np.exp(-y / l2)
po, _ = curve_fit(G, yy, f, p0=(.5, 3e-3, .9, 9e-3, .95), maxfev=40000)
P(f"\nplates above the water trap: two exponentials through the strips, largest deviation {np.abs(G(yy, *po) - f).max():.3f}; at the edge F = {G(0, *po):.2f}")
P("\npower                         F at the edge | wall flux / mean: largest, mm from the edge, at the edge | centre / 1-D value at the mean flux: largest, at the edge")
for nm, F in (("above the trap (Monte Carlo)", lambda y: G(y, *po)), ("+20 % at the edge, 5 mm", lambda y: 1 + .2 * np.exp(-y / 5e-3)), ("+20 % at the edge, 3 mm", lambda y: 1 + .2 * np.exp(-y / 3e-3))):
    y, Tc, Tw, q = solve(F); k = q.argmax(); i = np.searchsorted(y, 0)
    P(f"{nm:30s} {F(0):5.2f} | {q[k]:6.2f} {1e3 * y[k]:6.1f} {q[i]:6.2f} | {Tc.max() / mid:6.2f} {Tc[i] / mid:6.2f}")
out.close()
