# test, on small random clusters in random fields, of the inequality used for the random fields: when the spins are twisted by angles +-theta,
# the free energies satisfy (F(+)+F(-))/2-F <= sum over bonds |J|(1-cos(difference of angles))/2 + field term
import numpy as np
rng=np.random.default_rng(5);sp=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2];n=6
op=[[np.kron(np.kron(np.eye(2**i),sp[k]),np.eye(2**(n-1-i))) for k in range(3)] for i in range(n)]
def F(R,g,h,B,T):     # spins turned by the rotations R[i], fields g turned with them, uniform field h along z not turned
    S=[[sum(R[i][k,l]*op[i][l] for l in range(3)) for k in range(3)] for i in range(n)]
    H=-sum(S[i][k]@S[j][k] for i,j in B for k in range(3))-sum((R[i]@g[i])[k]*S[i][k] for i in range(n) for k in range(3))-h*sum(S[i][2] for i in range(n))
    E=np.linalg.eigvalsh(H);return E[0]-T*np.log(np.exp(-(E-E[0])/T).sum())
rot=lambda t:np.array([[1,0,0],[0,np.cos(t),-np.sin(t)],[0,np.sin(t),np.cos(t)]]);w=9
for _ in range(300):
    B=[(i,j) for i in range(n) for j in range(i) if rng.random()<.5];g=rng.normal(size=(n,3))*rng.random();h=rng.random()*.5;T=rng.random()+.05;t=rng.uniform(-np.pi,np.pi,n)
    f=lambda s:F([rot(s*x) for x in t],g,h,B,T);b=sum(1-np.cos(t[i]-t[j]) for i,j in B)/2+h*n*0+h*sum(np.sqrt(2-2*np.cos(x))/2 for x in t)
    w=min(w,b-((f(1)+f(-1))/2-f(0)))
print("smallest margin, 300 cases: %.4f"%w)
