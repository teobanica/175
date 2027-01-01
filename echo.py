# echo of platinum in alloys, from the product formula, for the 12 neighbors, averaged over the directions of the field, and line of the pure metal
import numpy as np
J,B=4.0,.655                                       # kHz, exchange and direction-dependent part (dipolar 0.265 + pseudodipolar 0.39)
V=np.array([v for v in np.ndindex(3,3,3)])-1;V=V[(np.abs(V).sum(1)==2)]/2**.5;rng=np.random.default_rng(1);u=rng.normal(size=(4000,3));u/=np.linalg.norm(u,axis=1)[:,None]
f=J+B*(1-3*(u@V.T)**2)
s0=np.arange(.35,.65,.001)
E=lambda c,t:np.prod(1-c+c*np.cos(np.pi*f*t),1).mean()      # t = 2 tau in ms
if __name__=="__main__":
    t=np.arange(0,1.2001,.02)
    for c in (.338,.97): print("c",c," ".join("(%.2f,%.3f)"%(x,E(c,x)) for x in t))
    s=np.arange(.35,.6,.001);print("first maximum at %.3f ms (measured 0.480+-0.010)"%s[np.argmax([E(.338,x) for x in s])]);s=np.arange(.15,.35,.001);print("97%%: extra maximum at %.3f ms, value %.3f"%(s[np.argmax([E(.97,x) for x in s])],max(E(.97,x) for x in s)))
    for c in (.338,.97): print("pure metal, c %.3f: T2 = %.3f ms"%(c,1/(2*np.pi*2.36*B**2/J*c**.5)))
    x=2*1.95*3.92/2**.5;print("2 kF d = %.2f, x cos x - sin x = %.2f"%(x,x*np.cos(x)-np.sin(x)))
    print("both signs of J, with B>0: first maximum for a powder, and for a crystal with the field along the axes (1,0,0), (1,1,0), (1,1,1)")
    for J1 in (-4.,4.):
        g=lambda U:(lambda q:(lambda t:np.prod(.662+.338*np.cos(np.pi*q*t),1).mean()))(J1+B*(1-3*(U@V.T)**2));o=[]
        for U in (u,np.array([[1.,0,0]]),np.array([[1.,1,0]])/2**.5,np.array([[1.,1,1]])/3**.5): e=g(U);y=[e(x) for x in s0];o.append("%.3f ms (%.2f)"%(s0[int(np.argmax(y))],max(y)))
        print("J =",J1,o)
def axis(J,B,p,t): return (1-p+p*np.cos(np.pi*(J+B)*t))**4*(1-p+p*np.cos(np.pi*(J-B/2)*t))**8      # field along an axis of the cube
