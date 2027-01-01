# entropy above its limit at T=0, for small ferromagnets on random connected graphs: S-ln(n+1) compared with n (T/|J|)^(1/2), the constant coming from the proof, and the path
import numpy as np
rng=np.random.default_rng(6)
def levels(n,bonds):                       # H-E0 in units of |J|, sum of (1-P)/2 over the bonds
    N=2**n;H=np.zeros((N,N));I=np.arange(N)
    for i,j in bonds:
        a=(I>>i)&1;b=(I>>j)&1;K=np.where(a!=b,I^(1<<i)^(1<<j),I);H[I,I]+=.5;H[I,K]-=.5
    return np.linalg.eigvalsh(H)
def S(e,t): w=np.exp(-e/t);Z=w.sum();return np.log(Z)+(w*e).sum()/Z/t
g=lambda u:np.log1p(u)+u*np.log1p(1/u)
def C1():                                  # sup over d of d^(-1/3) sum over M=2,4,8,... of (4/M) g(4 M^3 d) ; periodic when d is multiplied by 8, except for the lower end
    M=2.**np.arange(1,60);return max((4/M*g(4*M**3*d)).sum()/d**(1/3) for d in 10.**np.arange(-20,1,.01))
if __name__=="__main__":
    c=C1();print("constants in the proof: C1 = %.1f, C = C1^(3/2) = %.0f"%(c,c**1.5));m=0;T=10.**np.arange(-3,2,.05)
    for k in range(60):
        n=int(rng.integers(2,10));B={(int(rng.integers(0,i)),i) for i in range(1,n)}
        for _ in range(int(rng.integers(0,n))):
            i,j=sorted(rng.choice(n,2,replace=False));B.add((int(i),int(j)))
        e=levels(n,B);e-=e[0];x=[(S(e,t)-np.log(n+1))/n/t**.5 for t in T];assert min(x)>-1e-9;m=max(m,max(x))
    print("60 random graphs with 2 to 9 spins: biggest value of (S-ln(n+1))/(n t^(1/2)) = %.3f"%m)
    for n in (3,5,7,9,11):
        e=levels(n,[(i,i+1) for i in range(n-1)]);e-=e[0];t=1-np.cos(np.pi/n);print("path with %d spins, t=1-cos(pi/n)=%.4f: value %.3f, lower bound %.3f"%(n,t,(S(e,t)-np.log(n+1))/n/t**.5,np.log(1+np.exp(-1)*(n-1)/(n+1))/n/t**.5))
