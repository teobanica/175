# clusters of occupied atoms, face-centered cubic crystal: entropy left at zero temperature, isolated spins, biggest cluster
import numpy as np,sys
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
D=[(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(1,0,-1),(0,1,-1)]
def cl(L,p,rng):
    X=rng.random((L,L,L))<p;I=np.arange(L**3).reshape(L,L,L);a=[];b=[]
    for d in D:
        Y=np.roll(X,[-i for i in d],(0,1,2))&X;a.append(I[Y]);b.append(np.roll(I,[-i for i in d],(0,1,2))[Y])
    a=np.concatenate(a);b=np.concatenate(b);n,l=connected_components(coo_matrix((np.ones(len(a)),(a,b)),shape=(L**3,)*2),False);return np.bincount(l[I[X]]),X.sum()
if __name__=="__main__":
    rng=np.random.default_rng(1)
    for p in (.1,.15,.1992,.221,.25,.28,.3,.338,.4,.5,.6,.8,.97):
        r=[]
        for _ in range(4):
            n,N=cl(110,p,rng);n=n[n>0];r.append((np.log(n+1).sum()/N/np.log(2),(n==1).sum()/N,n.max()/N))
        print("p %.4f  entropy left/ln2 %.4f  isolated %.4f (exact %.4f)  biggest cluster %.4f"%(p,*np.mean(r,0)[:2],(1-p)**12,np.mean(r,0)[2]))
