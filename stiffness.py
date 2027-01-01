# energy needed for turning slowly the spins: conductance of the network of occupied atoms, compared with the full crystal
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import cg
from clusters import D
def sig(L,p,rng):                       # unit slope along the first axis, periodic corrections
    X=rng.random((L,L,L))<p;I=np.arange(L**3).reshape(L,L,L);a=[];b=[];s=[]
    for d in D:
        Y=np.roll(X,[-i for i in d],(0,1,2))&X;a.append(I[Y]);b.append(np.roll(I,[-i for i in d],(0,1,2))[Y]);s.append(np.full(Y.sum(),d[0]))
    a,b,s=map(np.concatenate,(a,b,s));V=L**3;W=coo_matrix((np.ones(len(a)),(a,b)),(V,V)).tocsr();W=W+W.T;K=diags(np.asarray(W.sum(1)).ravel()+1e-9)-W
    r=np.bincount(a,s,V)-np.bincount(b,s,V);u,_=cg(K,r,rtol=1e-6,maxiter=5000);return ((s-(u[a]-u[b]))**2).sum()/V/3   # 1 for p=1
if __name__=="__main__":
    rng=np.random.default_rng(2)
    for p in (1,.97,.8,.6,.5,.4,.338,.3,.25,.22): x=[sig(40,p,rng) for _ in range(6)];print("p %.3f  stiffness %.4f +- %.4f"%(p,np.mean(x),np.std(x)/5**.5))
