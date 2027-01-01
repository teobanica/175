# all the simulations: "order" for the ordering temperatures (2 sizes, 5 temperatures), "near" and "sizes" for more precise values, "entropy" for the energies on a grid of temperatures
import subprocess,sys,numpy as np
from concurrent.futures import ProcessPoolExecutor as P
G={.25:.055,.3:.15,.338:.24,.4:.40,.5:.67,.6:.94,.8:1.48,.97:1.93,1:2.01}        # guesses
def go(a): return subprocess.run(["./exchange"]+[str(x) for x in a],capture_output=True,text=True).stdout.strip()
if sys.argv[1]=="order":
    J=[(L,p,round(t*f,5),500,n,11) for p,t in G.items() for f in (.8,.9,1,1.1,1.2) for L,n in (((8,400),(16,100)) if p<.5 else ((8,80),(16,30)))]
elif sys.argv[1]=="near":      # more points, close to the values found with "order"
    N={1:2.01,.97:1.93,.8:1.46,.6:.905,.5:.630,.4:.390,.338:.2516,.3:.173,.25:.086}
    J=[(L,p,round(t*f,5),500,n,12) for p,t in N.items() for f in (.94,.98,1.02,1.06) for L,n in (((8,400),(16,100)) if p<.5 else ((8,300),(16,80)))]
elif sys.argv[1]=="sizes":     # 2 other sizes, with the values for each sample, the samples being the same at all temperatures
    N={1:2.005,.97:1.925,.8:1.46,.6:.914,.5:.640,.4:.389,.338:.250,.3:.172,.25:.081}
    J=[(L,p,round(t*f,5),600,n,21,1) for p,t in N.items() for f in (.94,.98,1.02,1.06) for L,n in ((12,200 if p<.5 else 100),(24,50 if p<.5 else 24))]
else:
    J=[(12,p,round(1/b,5),500,40 if p<.5 else 12,5) for p,t in G.items() for b in np.unique(np.round(np.append(np.linspace(0,1,9)[1:]*min(2/p/3,1/t),np.linspace(min(2/p/3,1/t),1/t/.8,12)),5))]
with P(2) as e:
    for r in e.map(go,J): print(r,flush=True)
