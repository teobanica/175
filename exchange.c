/* Ferromagnetic spins 1/2 at random places of the face-centered cubic crystal, energy J S_i S_j for the 12 neighbors, J<0.
   Random exchanges during a time 1/T, continuous time, no approximation. The spins being in the cycles of the resulting permutation, up or down.
   usage: exchange L p T sweeps samples seed [1]  (T in units of |J| ; the places depend only on L, p, seed and the number of the sample)
   sites (i,j,k) in Z^3, periodic, neighbors: the 3 axes and the 3 differences of axes.
   with the last argument 1, the values of m2 for the samples are added at the end of the line
   output: L p T, average of the square of the magnetization (in units of the maximal one) with error, energy per spin with error */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static inline uint64_t nx(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static inline double U(){return(nx()>>11)*(1.0/9007199254740992.0);}
static void sd(uint64_t z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s[i]=y^(y>>31);}}
typedef struct{double t;int i,j,k;}Ev;                       /* k=1: old exchange, seen in the spins, k=0: candidate */
static int cmp(const void*a,const void*b){double x=((Ev*)a)->t,y=((Ev*)b)->t;return(x>y)-(x<y);}
static int*par;static int fnd(int x){while(par[x]!=x)x=par[x]=par[par[x]];return x;}
static void uni(int x,int y){x=fnd(x);y=fnd(y);if(x!=y){if(nx()&1)par[x]=y;else par[y]=x;}}
int main(int c,char**v){int L=atoi(v[1]);double p=atof(v[2]),T=atof(v[3]);int sw=atoi(v[4]),ns=atoi(v[5]),sq=atoi(v[6]);double b=1/T;int V=L*L*L;
 static const int D[6][3]={{1,0,0},{0,1,0},{0,0,1},{1,-1,0},{1,0,-1},{0,1,-1}};int*id=malloc(V*4),*bi=malloc(V*24),*bj=malloc(V*24);double M=0,M2=0,E=0,E2=0;int n0=0;double*all=calloc(ns+1000,8);
 for(int is=0;is<ns;is++){sd(sq*100003ULL+is);int N=0,nb=0;for(int x=0;x<V;x++)id[x]=U()<p?N++:-1;if(!N){ns++;n0++;continue;}
  for(int x=0;x<L;x++)for(int y=0;y<L;y++)for(int z=0;z<L;z++){int a=id[(x*L+y)*L+z];if(a<0)continue;for(int d=0;d<6;d++){
    int q=id[(((x+D[d][0]+L)%L)*L+(y+D[d][1]+L)%L)*L+(z+D[d][2]+L)%L];if(q>=0){bi[nb]=a;bj[nb]=q;nb++;}}}
  int cap=1<<14,ne=0,pc=0;Ev*ev=malloc(cap*sizeof(Ev)),*nv=malloc(cap*sizeof(Ev));char*s0=malloc(N),*cur=malloc(N),*fl=0;int*sg=malloc(N*4);double*lt=malloc(N*8),*w=0,*len=0;par=0;
  for(int i=0;i<N;i++)s0[i]=1;double m2=0,e=0;int cnt=0;
  for(int it=0;it<sw+sw/4;it++){int nc=ne;double tt=0,R=nb*.5;                                  /* total rate |J|/2 for each bond */
   while(nb){tt-=log(1-U())/R;if(tt>=b)break;if(nc>=cap){cap*=2;ev=realloc(ev,cap*sizeof(Ev));nv=realloc(nv,cap*sizeof(Ev));}int k=nx()%nb;ev[nc++]=(Ev){tt,bi[k],bj[k],0};}
   qsort(ev,nc,sizeof(Ev),cmp);memcpy(cur,s0,N);int m=0;
   for(int k=0;k<nc;k++){Ev z=ev[k];if(z.k){char q=cur[z.i];cur[z.i]=cur[z.j];cur[z.j]=q;nv[m++]=z;}else if(cur[z.i]==cur[z.j])nv[m++]=z;}
   int nn=N+2*m;if(nn>pc){pc=2*nn;par=realloc(par,pc*4);fl=realloc(fl,pc);w=realloc(w,pc*8);len=realloc(len,pc*8);}
   for(int i=0;i<nn;i++){par[i]=i;len[i]=w[i]=0;fl[i]=0;}for(int i=0;i<N;i++){sg[i]=i;lt[i]=0;}int o=N;
   for(int k=0;k<m;k++){int i=nv[k].i,j=nv[k].j,u=o++,z=o++;double t=nv[k].t;len[sg[i]]+=t-lt[i];len[sg[j]]+=t-lt[j];lt[i]=lt[j]=t;uni(sg[i],z);uni(sg[j],u);sg[i]=u;sg[j]=z;}
   for(int i=0;i<N;i++){len[sg[i]]+=b-lt[i];uni(sg[i],i);}for(int i=0;i<nn;i++)w[fnd(i)]+=len[i]*T;
   if(it>=sw/4){double a=0;for(int i=0;i<nn;i++)a+=w[i]*w[i];m2+=a/N/N;e+=(nb*.25-m*T)/N;cnt++;}
   for(int i=0;i<nn;i++)if(par[i]==i)fl[i]=nx()>>40&1;
   for(int i=0;i<N;i++){s0[i]=fl[fnd(i)];sg[i]=i;}o=N;ne=0;
   for(int k=0;k<m;k++){Ev z=nv[k];int u=o++,y=o++;if(fl[fnd(sg[z.i])]!=fl[fnd(sg[z.j])]){z.k=1;ev[ne++]=z;}sg[z.i]=u;sg[z.j]=y;}}
  m2/=cnt;e/=cnt;if(c>7)all[is]=m2;M+=m2;M2+=m2*m2;E+=e;E2+=e*e;free(ev);free(nv);free(s0);free(cur);free(sg);free(lt);free(par);free(fl);free(w);free(len);}
 ns-=n0;M/=ns;E/=ns;double d=ns>1?ns-1:1;printf("%d %.4f %.5f  %.6f %.6f  %.6f %.6f",L,p,T,M,sqrt(fmax(0,M2/ns-M*M)/d),E,sqrt(fmax(0,E2/ns-E*E)/d));if(c>7)for(int i=0;i<ns+n0;i++)printf(" %.5f",all[i]);puts("");}
