# ordering temperatures, from the crossing of L^1.036 m2 for 2 sizes, and entropy by integrating the energy from infinite temperature
import numpy as np,os
K=4.0e3*6.62607015e-34/1.380649e-23*1e6;pc=.1992                                  # the coupling in microkelvins
def rd(f): return np.array([[float(x) for x in l.split()] for l in open("%s.txt"%f)]) if os.path.exists("%s.txt"%f) else np.zeros((0,7))
def Tc(A,p,rng=np.random.default_rng(1),c=None,w=.075):      # quadratic fit, in a window of 7.5% around a first value c
    a=A[A[:,1]==p];a=a if c is None else a[abs(a[:,2]/c-1)<w];L=sorted(set(a[:,0]))
    if len(L)<2: return None
    x=a[a[:,0]==L[0]];y=a[a[:,0]==L[1]];k=sorted(set(x[:,2])&set(y[:,2]));n=len(k);x=np.array([x[x[:,2]==t][0] for t in k]);y=np.array([y[y[:,2]==t][0] for t in k])
    if n<4: return Tc(A,p,c=c,w=.25) if c and w<.2 else None
    r=[]
    for k in range(400):
        e=0 if k==0 else rng.normal(size=(2,n));u,v=(x[:,3],y[:,3]) if k==0 else (x[:,3]+e[0]*x[:,4],y[:,3]+e[1]*y[:,4])
        q=np.polyfit(np.log(x[:,2]),np.log(u/v)-1.036*np.log(L[1]/L[0]),2);z=np.roots(q);z=z[np.isreal(z)].real;z=z[(z>np.log(x[0,2])-.3)&(z<np.log(x[-1,2])+.3)]
        if len(z): r.append(np.exp(z[np.argmin(abs(z-np.log(c or x[2,2])))]))
    return (r[0],np.std(r[1:])) if c else Tc(A,p,c=r[0])
def boot(p,f="sizes.txt",k=1000,rng=np.random.default_rng(2)):   # the same with the values of each sample, by resampling the samples, which are the same at all temperatures
    d=[l.split() for l in open(f)];d=[l for l in d if float(l[1])==p];L=sorted({int(l[0]) for l in d});T=sorted({float(l[2]) for l in d})
    if len(L)<2 or len(d)<2*len(T): return None
    X=[np.array([[float(x) for x in l[7:]] for t in T for l in d if int(l[0])==a and float(l[2])==t]) for a in L];o=[]
    for i in range(k):
        u,v=[x.mean(1) if i==0 else x[:,rng.integers(0,x.shape[1],x.shape[1])].mean(1) for x in X]
        z=np.roots(np.polyfit(np.log(T),np.log(u/v)-1.036*np.log(L[1]/L[0]),2));z=z[np.isreal(z)].real;z=z[(z>np.log(T[0])-.1)&(z<np.log(T[-1])+.1)]
        if len(z): o.append(np.exp(z[np.argmin(abs(z-np.log(T[1]*T[2])/2))]))
    return o[0],np.std(o[1:])
def S(A,p):                                # part of ln 2 which is removed, as a function of T, exact order 2 at high temperature
    a=A[A[:,1]==p];a=a[np.argsort(-a[:,2])];b=np.append(0,1/a[:,2]);e=np.append(0,a[:,5]);k2=9/8*p
    I=0;r=[0.]
    from scipy.interpolate import CubicSpline
    f=CubicSpline(b,e,bc_type=((1,-k2),(2,0)));g=f.antiderivative();return b,-(b*e-(g(b)-g(0)))/np.log(2),f,g
def removed(A,p,T): b,r,f,g=S(A,p);x=1/T;return -(x*f(x)-(g(x)-g(0)))/np.log(2)
field=lambda r:float(np.interp(r,[1-(np.log(2*np.cosh(x))-x*np.tanh(x))/np.log(2) for x in np.linspace(0,4,4001)],np.linspace(0,4,4001)))/(9.094e6*6.62607015e-34/2/1.380649e-23)*1e-4  # tesla at 100 microkelvin
if __name__=="__main__":
    A,B=rd("entropy"),np.vstack((rd("order"),rd("near")));P=sorted(set(A[:,1]))
    for p in P:
        t=Tc(B,p)
        if t: r=[removed(A,p,t[0]+s*t[1]) for s in (0,1,-1)];print("p %.3f  Tc/J %.4f +- %.4f = %.4f muK  entropy removed %.3f (%.3f..%.3f)  field at 100 muK %.3f T"%(p,*t,t[0]*K,*r,field(r[0])))
    for p in P:
        t=boot(p)
        if t: print("p %.3f  sizes 12 and 24: Tc/J %.4f +- %.4f  = %.4f muK  entropy removed %.3f  field at 100 muK %.3f T"%(p,*t,t[0]*K,removed(A,p,t[0]),field(removed(A,p,t[0]))))
    for p in P: b,r,_,_=S(A,p);print(p," ".join("(%.3f,%.3f)"%(1/x*K,y) for x,y in zip(b[1:],r[1:])))
