# domains coming from the iron: the spins where the field of one atom of iron is bigger than |J| follow it, and the other ones add their fields, in regions of size l
import numpy as np
from iron import B
d=2.77;J=4.0;g=9.094            # kHz per mT
v=(np.array(np.meshgrid(*[np.arange(-75,76)]*3,indexing="ij")).reshape(3,-1).T).astype(np.int32);v=v[v.sum(1)%2==0];r=np.linalg.norm(v,axis=1)*d/2**.5;r=r[(r>0)&(r<140)]
def sums(c,R=130.,k=1):             # sum of the squares, and sum, of the field f in mT, replaced by f/(1+(f/c)^2)^k, which is small when f is bigger than c, with a smooth cut at the distance R
    f=B(r)*1e3;f=f/(1+(f/c)**2)**k*np.clip((R-r)/40,0,1);return (f**2).sum(),f.sum()
def size(p,sig,q,c,R=130.,k=1):
    s2,s1=sums(c,R,k);w=g/2*(q*1e-6/3*(p*(1-p)*s2+p*p*s1**2))**.5      # energy in kHz, for one atom^(1/2)
    return (2**.5*np.pi**2*sig*J/4/(2**.25*w))**2,s2,s1
if __name__=="__main__":
    c=J/g;a=abs(B(r))*1e3;print("field equal to |J| = %.3f mT: last atom at %.1f A ; number of atoms with a bigger field, around one atom of iron: %d"%(c,r[a>c].max(),(a>c).sum()))
    for q in (1,2.3,11,41,180,420): print("iron %.1f ppm: part of the spins which follow the closest iron, at most %.3f"%(q,1-np.exp(-q*1e-6*(a>c).sum())))
    o=[]
    for k in (1,2):
        for c1 in (c/2,c,2*c):
            for R in (70.,100.,130.):
                s2,s1=sums(c1,R,k);x,y=size(.338,.046,1,c1,R,k)[0],size(.97,.933,1,c1,R,k)[0];o.append((x,y));print("k %d, c %.2f mT, R %d A: sum f^2 %.0f, sum f %.0f ; domains in units of d, for 1 ppm: natural %.0f, 97%% %.0f"%(k,c1,R,s2,s1,x,y))
    o=np.array(o);print("smallest, median, biggest:",np.percentile(o,[0,50,100],axis=0).round(1).tolist(),"; only the sum of squares:",[round((2**.5*np.pi**2*z*J/4/(2**.25*g/2*(1e-6/3*p*sums(c)[0])**.5))**2) for p,z in ((.338,.046),(.97,.933))])
