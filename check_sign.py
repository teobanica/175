# the first term of the echo which depends on the sign of J, with exact averages over the directions, compared with the full formula
import numpy as np
from echo import V
x,w=np.polynomial.legendre.leggauss(40);ph=(np.arange(80)+.5)*2*np.pi/80;U=np.array([[np.sqrt(1-z*z)*np.cos(a),np.sqrt(1-z*z)*np.sin(a),z] for z in x for a in ph]);W=np.repeat(w,80)/160
def E(J,B,p,t): return (W*np.prod(1-p+p*np.cos(np.pi*(J+B*(1-3*(U@V.T)**2))*t),1)).sum()
c=1-3*(U@V.T)**2
if __name__=="__main__":
    print("averages of 1-3cos^2 and powers 2,3: ",[round(float((W*(c**k).mean(1)).sum()),6) for k in (1,2,3)],"expected 0, 4/5, -16/35 =",round(-16/35,6))
    for p in (.1,.338,.97):
        for t in (.01,.02): print("p %.3f t %.2f ms: difference %.4e, formula %.4e"%(p,t,E(4,.655,p,t)-E(-4,.655,p,t),-64/35*p*(1-3*p)*4*.655**3*(np.pi*t)**4))
    t=np.arange(0,1.2,.002)
    for p in (.1,.2,.338,.6,.97): d=np.array([E(4,.655,p,s)-E(-4,.655,p,s) for s in t]);k=np.argmax(abs(d));print("p %.3f: biggest difference between the 2 signs, up to 1.2 ms: %.3f at %.2f ms"%(p,d[k],t[k]))
