# second and fourth moments of the line of the face-centered cubic crystal, averaged over the directions of the field: exact traces for 2 and 3 atoms, all pairs and triples being enumerated
import numpy as np
from itertools import combinations
x,w=np.polynomial.legendre.leggauss(6);ph=np.arange(12)*2*np.pi/12+.1;U=np.array([[np.sqrt(1-z*z)*np.cos(a),np.sqrt(1-z*z)*np.sin(a),z] for z in x for a in ph]);W=np.repeat(w,12)/24   # exact up to degree 11
N=[v for v in np.ndindex(3,3,3)];N=[tuple(np.array(v)-1) for v in N if sum(abs(np.array(v)-1))==2]
sp=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([1,-1])/2]
op=[[np.kron(np.kron(np.eye(2**i),sp[k]),np.eye(2**(2-i))) for k in range(3)] for i in range(3)]
SS={(i,j):sum(op[i][k]@op[j][k] for k in range(3)) for i,j in combinations(range(3),2)};ZZ={(i,j):op[i][2]@op[j][2] for i,j in SS};M=sum(o[0] for o in op)
def tr(at,J,B):                            # averages of the squares of [H,M] and [H,[H,M]], divided by Tr of one (S^x)^2
    r=np.zeros(2)
    for u,w0 in zip(U,W):
        H=np.zeros((8,8),complex)
        for (i,j) in SS:
            if at[i] is None or at[j] is None: continue
            d=np.subtract(at[i],at[j])
            if sorted(abs(d))==[0,1,1]: b=B*(1-3*(u@d)**2/2)/2;H+=J*SS[i,j]+b*(3*ZZ[i,j]-SS[i,j])
        A=H@M-M@H;C=H@A-A@H;r+=w0*np.array([np.trace(A@A.conj().T).real,np.trace(C@C.conj().T).real])/2
    return r
def moments(J,B):                          # coefficients of p and p^2
    o=(0,0,0);two=tr((o,N[0],None),J,B);a=12*two/2;t=np.zeros(2);seen={}
    S=set()
    for y in N:                            # connected triples containing o
        for z in N:
            for q in (z,tuple(np.add(y,z))):
                if q not in (o,y): S.add(frozenset((o,y,q)))
    for s in S:
        at=sorted(s);D=tuple(sorted(tuple(sorted(abs(np.subtract(i,j)))) for i,j in combinations(at,2)));n=sum(d==(0,1,1) for d in D)
        if D not in seen: seen[D]=tr(at,J,B)-n*two
        t+=seen[D]/3
    return a,t
if __name__=="__main__":
    for J,B in ((4,.655),(1,1),(-2,.7)):
        a,b=moments(J,B);print("J %g B %g: m2 = %.6f p + %.6f p^2, expected %.6f p ; m4 = %.6f p + %.6f p^2, expected %.6f p + %.6f p^2"%(J,B,a[0],b[0],27/5*B*B,a[1],b[1],729/140*B**4,729/10*J*J*B*B+729*11/140*B**4))
    f=lambda p:(27/5*p*.655**2,729/10*(p*4*.655)**2+729/140*p*(1+11*p)*.655**4)
    q=[f(p)[0]**1.5/f(p)[1]**.5 for p in (.338,.97)];print("quotient of the rates m2^(3/2)/m4^(1/2): %.3f, and (0.97/0.338)^(1/2) = %.3f"%(q[1]/q[0],(.97/.338)**.5))
