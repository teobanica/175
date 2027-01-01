# field of the iron on the nuclei, from the formula B=alpha F1+beta F2 fitted in Bayreuth, the moments of the iron being frozen in random directions
import numpy as np
a0=3.92;kF=1.95;al=4.0e-5*1e10;be=9.3e3   # alpha in T.angstrom
def B(r):
    x=2*kF*r;return al/r*np.exp(-x/np.sqrt(3.9/3))+be*(np.sin(x)-x*np.cos(x))/x**4
gam=9.094e6
if __name__=="__main__": print("coupling 4.0 kHz = %.3f mT"%(4e3/gam*1e3));print("field at 8 lattice parameters, amplitude %.2f mT"%(be/(2*kF*8*a0)**3*1e3))
if __name__=="__main__":
    rng=np.random.default_rng(3)
    for ppm in (1,2.3,11,41):
        R=(3*400/(4*np.pi*ppm*1e-6*4))**(1/3)*a0;f=[]             # sphere with 400 iron atoms on average
        for _ in range(20000):
            n=rng.poisson(400);r=R*rng.random(n)**(1/3);r=r[r>a0/2**.5];e=rng.normal(size=(len(r),3));e/=np.linalg.norm(e,axis=1)[:,None];f.append(np.linalg.norm((B(r)[:,None]*e).sum(0)))
        f=np.array(f)*1e3;print("iron %.1f ppm: distance between iron atoms %.0f A, median field %.4f mT, in units of the coupling %.4f, part of the nuclei above the coupling %.3f"%(ppm,(4/a0**3*ppm*1e-6)**(-1/3),np.median(f),np.median(f)/(4e3/gam*1e3),(f>4e3/gam*1e3).mean()))
def part(ppm,b,n=6000,rng=np.random.default_rng(8)):       # part of the nuclei with field bigger than the values b, in mT
    R=(3*400/(4*np.pi*ppm*1e-6*4))**(1/3)*a0;f=[]
    for _ in range(n):
        k=rng.poisson(400);r=R*rng.random(k)**(1/3);r=r[r>a0/2**.5];e=rng.normal(size=(len(r),3));e/=np.linalg.norm(e,axis=1)[:,None];f.append(np.linalg.norm((B(r)[:,None]*e).sum(0))*1e3)
    f=np.array(f);return np.array([(f>x).mean() for x in b])
