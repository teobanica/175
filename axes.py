# the part of the energy which depends on the direction, for parallel spins at random places: how much it changes with the direction, and the domains which follow
import numpy as np
from clusters import D
B,Bd,J=.655,.265,4.0;d=2.77
U=np.random.default_rng(9).normal(size=(200,3));U/=np.linalg.norm(U,axis=1)[:,None]
def near(L,p,rng):            # energy per atom^(1/2) of the tensor sum over occupied bonds (B/4)(1-3 (u.r)^2), for 200 random directions u, neighbors only
    M=np.array([[0,1,1],[1,0,1],[1,1,0]])/2**.5   # e1,e2,e3 are neighbors, at distance 1
    X=(rng.random((L,L,L))<p).astype(float);e=np.zeros(200)
    for v in D:
        r=np.array(v)@M;e+=(X*np.roll(X,[-i for i in v],(0,1,2))).sum()*(1-3*(U@r)**2)
    return B/4*e/L**1.5
if __name__=="__main__":
    rng=np.random.default_rng(4);sig={1:1,.97:.9334,.338:.046}
    R=np.array([v for v in np.ndindex(13,13,13)])-6;R=R[np.abs(R).sum(1)>0]@(np.array([[0,1,1],[1,0,1],[1,1,0]])/2**.5);r=np.linalg.norm(R,axis=1);far=((r>1.01)&(r<4))
    for p in (.338,.97):
        x=np.array([near(16,p,rng) for _ in range(3000)]);a=(x.std(0)**2).mean()**.5;m=x.mean()
        ex=B/4*(6*.8)**.5*p*(1-p);tail=Bd/4*((.8*r[far]**-6.).sum()/2)**.5*p*(1-p);w=np.hypot(ex,tail)
        l=(2**.5*np.pi**2*sig[p]*J/4/(2**.25*w))**2
        print("p %.3f  mean %.4f  fluctuation per atom^(1/2): %.5f kHz, formula %.5f, far neighbors add %.5f ; domains without iron %.3g d = %.3g nm"%(p,m,a,ex,tail,l,l*d/10))
        for ppm,b in ((1,.0501),(2.3,.1129),(11,.5443)): print("   iron %.1f ppm: fluctuation %.4f kHz"%(ppm,b*9.094/3**.5/2*p**.5))
