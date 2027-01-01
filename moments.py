# second and fourth moments of the line for 5 random spins: the part of the fourth moment which is quadratic in the exchange needs 3 different spins
import numpy as np
rng=np.random.default_rng(1);sp=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2]
def M(n,J,B):
    op=[[np.kron(np.kron(np.eye(2**i),sp[k]),np.eye(2**(n-1-i))) for k in range(3)] for i in range(n)]
    H=sum(J[i,j]*sum(op[i][k]@op[j][k] for k in range(3))+B[i,j]*(sum(op[i][k]@op[j][k] for k in range(3))-3*op[i][2]@op[j][2]) for i in range(n) for j in range(i))
    X=sum(o[0] for o in op);A=H@X-X@H;C=H@A-A@H;q=np.trace(X@X).real;return np.trace(A@A.conj().T).real/q,np.trace(C@C.conj().T).real/q
n=5;J,B=(np.tril(rng.normal(size=(n,n)),-1) for _ in range(2));J+=J.T;B+=B.T;Q=lambda f:(M(n,J,B)[1]+M(n,-J,B)[1])/2-M(n,0*J,B)[1]
a=sum(B[i,j]**2 for i in range(n) for j in range(n) if i!=j)*9/4/n
b=sum(J[i,j]**2*(B[i,k]-B[j,k])**2+J[i,j]*J[i,k]*(B[i,k]-B[j,k])*(B[i,j]-B[k,j]) for i in range(n) for j in range(n) for k in range(n) if len({i,j,k})==3)
print("second moment %.6f, formula %.6f"%(M(n,J,B)[0],a));print("part of the fourth moment quadratic in J: %.6f, sum over 3 different spins %.6f, quotient %.6f"%(Q(0),b,Q(0)*n/b));print("2 spins: %.2e"%((lambda j,k:M(2,j,k)[1]-M(2,0*j,k)[1])(np.array([[0,1.3],[1.3,0]]),np.array([[0,.7],[.7,0]]))))
