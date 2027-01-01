# the echo of platinum with 6% of gold, read on the figure 1 of Froidevaux and Weger (1964), compared with the product formula, for both signs of J/B
import numpy as np
from scipy.optimize import least_squares
from echo import V
px=[(115,155),(131,244),(152,400),(167,517),(184,679),(202,820),(220,973),(235,1062),(252,1095),(284,1189),(316,1189),(345,1093),(373,926),(404,800),(441,743),(481,729),(520,851),(561,1129),(602,1213),(642,1318),(680,1391),(719,1319),(756,1288),(796,1288),(834,1320),(875,1436)]
x,y=np.array(px,float).T;t=(x-85-17*(y-52)/1531)/.771/1000;yy=y+7*(x-102)/925;e=10**(-2*(yy-52)/1531)       # ms, amplitude
k=np.arange(300)+.5;c=1-2*k/300;ph=np.pi*(1+5**.5)*k;u=np.c_[np.sqrt(1-c*c)*np.cos(ph),np.sqrt(1-c*c)*np.sin(ph),c];G=1-3*(u@V.T)**2
def E(J,B,p): return np.array([np.prod(1-p+p*np.cos(np.pi*(J+B*G)*s),1).mean()for s in t])
def model(q,m): J,B,w,T=q[:4];return ((1-abs(w))*E(J,B,q[4] if m else .338)+abs(w))*np.exp(-t/T)
if __name__=="__main__":
    print(" ".join("(%.3f,%.4f)"%z for z in zip(t,e)))
    for m in (0,1):
        for s in (-1,1):
            best=None
            for B in (.2,.5,.8):
                for J in (3.9,4.2):
                    for T in (.25,.45):
                        r=least_squares(lambda q:np.log(model(q,m)/e),[s*J,B,.05,T]+[.25]*m,bounds=([-5 if s<0 else 3,.0,0,.1]+[.05]*m,[-3 if s<0 else 5,1.5,.5,3]+[.338]*m))
                        if best is None or r.cost<best.cost: best=r
            print("p free (only the pairs with different frequencies give beats)" if m else "p=0.338","J/B",">0" if s>0 else "<0","J,B (kHz), constant part, T2 (ms)",np.round(best.x,3)," error in log %.4f"%np.sqrt(2*best.cost/len(t)))
    print("curve for 70% of gold, concentration 0.101, figure 2 of the same paper")
    P=np.array([(196,501),(241,646),(285,708),(330,742),(373,720),(417,664),(461,585),(506,497),(549,432),(592,428),(661,535),(715,576),(771,625),(826,614),(880,572),(936,498),(989,475),(1053,508),(1101,525),(1211,545)],float);t=(P[:,0]-106)/221.2/4.95;e=(824-P[:,1])/552
    print(" ".join("(%.3f,%.3f)"%z for z in zip(t,e)))
    for m in (0,1,2):                   # in the last case the decay must be positive, with a free amplitude
        for s in (-1,1):
            best=None
            for B in (.2,.5,.8,1.2):
                for J in (4.4,4.9,5.4):
                    f=lambda q:((1-q[2])*E(q[0],q[1],q[4] if m==1 else .101)+q[2])*np.exp(-t*q[3])*(q[4] if m==2 else 1)-e
                    r=least_squares(f,[s*J,B,.05,.1]+[[],[.1],[1.]][m],bounds=([-6.5 if s<0 else 3.5,0,0,0 if m==2 else -1]+[[],[.05],[.5]][m],[-3.5 if s<0 else 6.5,2.5,.6,3]+[[],[.3],[1.5]][m]))
                    if best is None or r.cost<best.cost: best=r
            print(("p=0.101","p free ","p=0.101, 1/T2>0, free amplitude")[m],"J/B",">0" if s>0 else "<0","J,B (kHz), constant part, 1/T2 (1/ms)",np.round(best.x,3)," error %.4f"%np.sqrt(2*best.cost/len(t)))
