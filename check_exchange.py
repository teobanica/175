# exact test of exchange.c on the 8 atoms of the box L=2, averaged over all the choices of places: energy and square of the magnetization
import numpy as np,itertools,subprocess
D=[(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,0,-1),(0,1,-1)];S=list(itertools.product(range(2),repeat=3));B=[(S.index(a),S.index(tuple((a[i]+d[i])%2 for i in range(3)))) for a in S for d in D]
sp=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2]
def exact(p,T):
    w=m=e=0
    for X in itertools.product((0,1),repeat=8):
        I=[i for i in range(8) if X[i]];n=len(I)
        if not n: continue
        op=lambda i,k:np.kron(np.kron(np.eye(2**i),sp[k]),np.eye(2**(n-1-i)));H=np.zeros((2**n,2**n),complex)
        for a,b in B:
            if X[a] and X[b]: H-=sum(op(I.index(a),k)@op(I.index(b),k) for k in range(3))
        E,U=np.linalg.eigh(H);q=np.exp(-(E-E[0])/T);q/=q.sum();Z=sum(op(i,2) for i in range(n))*2/n;P=p**n*(1-p)**(8-n);w+=P;e+=P*(q*E).sum()/n;m+=P*(q*np.einsum('ij,jk,ki->i',U.conj().T,Z@Z,U).real).sum()
    return m/w,e/w
for p,T in ((1,1.),(.5,.5),(.338,.3)):
    print(p,T,"exact m2 %.5f E %.5f"%exact(p,T)," program",subprocess.run(["./exchange","2",str(p),str(T),"3000","1500" if p<1 else "20","1"],capture_output=True,text=True).stdout.strip())
