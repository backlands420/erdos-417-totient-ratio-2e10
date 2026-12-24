/* Independent checker for Erdos #417 (written separately from src/tot417.c).
   phi(m) computed multiplicatively from exact prime-power factorisation in each segment;
   cutoff from Rosser-Schoenfeld: m/phi(m) < e^gamma*lnln m + 2.50637/lnln m (m>=3, m != 223092870),
   so phi(m) > X for all m >= Y once Y/(that bound at Y) > X (bound increasing in m for m >= 30).
   Bit arrays: tot[v] (v totient), odd[v] (odd preimage), seen[v]; first-occurrence counted per checkpoint. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>
typedef unsigned long long ull;
static ull X,Y,*tot,*odd,*seen,*first; static unsigned*P; static long nP;
#define CH (1ull<<21)
#define NT 4
static inline void bset(ull*a,ull i){__sync_fetch_and_or(&a[i>>6],1ull<<(i&63));}
static inline int bget(ull*a,ull i){return (a[i>>6]>>(i&63))&1;}
typedef struct{ull lo,n; ull*ph,*r;}job;
static void compute(ull lo,ull n,ull*ph,ull*r){
  for(ull i=0;i<n;i++){ph[i]=1;r[i]=lo+i;}
  ull hi=lo+n;
  for(long k=0;k<nP;k++){ull p=P[k]; if(p*p>=hi) break;
    for(ull j=((lo+p-1)/p)*p;j<hi;j+=p){ull i=j-lo; ull q=r[i]/p, pk=1; while(q%p==0){q/=p;pk*=p;} r[i]=q; ph[i]*=pk*(p-1);}
  }
  for(ull i=0;i<n;i++) if(r[i]>1) ph[i]*=r[i]-1;
}
static ull base; static ull *PH[NT],*R[NT];
static void* worker(void*a){long t=(long)a; ull lo=base+t*CH; if(lo>Y) return 0; ull n=CH; if(lo+n>Y+1) n=Y+1-lo;
  compute(lo,n,PH[t],R[t]); for(ull i=0;i<n;i++){ull v=PH[t][i]; if(v<=X){bset(tot,v); if((lo+i)%2==1) bset(odd,v);}} return 0;}
int main(int c,char**v){
  X=strtoull(v[1],0,10);
  double y=X*8.0; for(int it=0;it<100;it++){double ll=log(log(y)); y=X*(exp(0.5772156649015329)*ll+2.50637/ll)+1;} Y=(ull)y+1;
  if(Y<223092871ull && X>=223092870ull/4) Y=223092871ull*8; // crude guard for the exceptional m (not hit for our X)
  fprintf(stderr,"X=%llu Y=%llu\n",X,Y);
  ull lim=(ull)sqrt((double)Y)+2; char*s=calloc(lim+1,1); P=malloc(4*(lim+1)); nP=0;
  for(ull i=2;i<=lim;i++) if(!s[i]){P[nP++]=i; for(ull j=i*i;j<=lim;j+=i) s[j]=1;}
  ull W=X/64+1; tot=calloc(W,8);odd=calloc(W,8);seen=calloc(W,8);first=calloc(W,8);
  for(int t=0;t<NT;t++){PH[t]=malloc(8*CH);R[t]=malloc(8*CH);}
  for(base=1;base<=Y;base+=NT*CH){ pthread_t th[NT]; for(long t=0;t<NT;t++) pthread_create(&th[t],0,worker,(void*)t); for(int t=0;t<NT;t++) pthread_join(th[t],0);
    for(int t=0;t<NT;t++){ull lo=base+t*CH; if(lo>X) break; ull n=CH; if(lo+n>X+1) n=X+1-lo;
      for(ull i=0;i<n;i++){ull vv=PH[t][i]; if(!bget(seen,vv)){seen[vv>>6]|=1ull<<(vv&63); first[(lo+i)>>6]|=1ull<<((lo+i)&63);}}}
  }
  // checkpoints via word popcounts: V(x), V'(x), noodd(x)
  int nc=c-2; ull V=0,Vp=0,E=0; ull x=0; 
  for(int k=0;k<nc;k++){ull ck=strtoull(v[2+k],0,10);
    while(x<ck){ x++; if(bget(tot,x)){V++; if(!bget(odd,x)) E++;} if(bget(first,x)) Vp++; }
    printf("%llu %llu %llu noodd=%llu\n",ck,V,Vp,E); fflush(stdout);}
  return 0;}
