// Erdos #417: V(x)=#{totients <= x}, V'(x)=#{phi(m): m<=x}; exact for all x <= X.
// Segmented totient sieve over m <= Y (rigorous cutoff: m>Y => phi(m)>X).
// Bitsets over values v<=X: T (any preimage), S (preimage seen so far in increasing m, m<=X),
// O (odd preimage). Bitset N over m<=X: N[m]=1 iff phi(m) not attained by any m'<m.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64;
static u64 *T,*S,*O,*Nb; static u64 X,Y;

static unsigned *pr; static long np;
#define SEG (1u<<22)
static inline void setb(u64*b,u64 i){__atomic_fetch_or(&b[i>>6],1ULL<<(i&63),__ATOMIC_RELAXED);}
static inline int getb(const u64*b,u64 i){return (b[i>>6]>>(i&63))&1;}
static void phiseg(u64 lo,u64 len,u64*ph,u64*rem){
  for(u64 i=0;i<len;i++){ph[i]=lo+i;rem[i]=lo+i;}
  u64 hi=lo+len;
  for(long k=0;k<np;k++){u64 p=pr[k]; if(p*p>=hi) break;
    u64 s=(lo+p-1)/p*p;
    for(u64 j=s;j<hi;j+=p){u64 i=j-lo; ph[i]-=ph[i]/p; u64 r=rem[i]/p; while(r%p==0) r/=p; rem[i]=r;}
  }
  for(u64 i=0;i<len;i++) if(rem[i]>1) ph[i]-=ph[i]/rem[i];
}
int main(int argc,char**argv){
  X=strtoull(argv[1],0,10); int nck=argc-2; u64 ck[64]; for(int i=0;i<nck;i++) ck[i]=strtoull(argv[2+i],0,10);
  // primes up to 2^20 and cutoff Y: smallest y with m/c(m) > X for all m>=y, c = prod p/(p-1) over primorial <= m
  long L=1<<21; char*c=calloc(L,1); pr=malloc(sizeof(unsigned)*L); np=0;
  for(long i=2;i<L;i++) if(!c[i]){pr[np++]=i; for(long j=2*i;j<L;j+=i) c[j]=1;}
  // c(m) piecewise constant on [P_k, P_{k+1}); m/c(m) increasing inside. Y = max over k of (X*c_k+1) clipped to interval.
  { long double P=1, cc=1; Y=1; for(int k=0;k<20;k++){ long double Pn=P*pr[k]; // interval [P,Pn) has c=cc
        long double need=floorl(X*cc)+1; // m> X*cc  => m/cc > X
        if(need>P && need<=Pn) { if(need>Y) Y=(u64)need; }
        else if(need>Pn) Y=(u64)Pn; // whole interval may fail
        cc*= (long double)pr[k]/(pr[k]-1); P=Pn; if(P>1e19L) break; } }
  // ensure Y covers: also check that for m>=Y, m > X*c(m) (verify at primorial boundaries above Y)
  fprintf(stderr,"X=%llu Y=%llu (Y/X=%.6f)\n",(unsigned long long)X,(unsigned long long)Y,(double)Y/X);
  u64 W=X/64+2; T=calloc(W,8);S=calloc(W,8);O=calloc(W,8);Nb=calloc(W,8);
  if(!T||!S||!O||!Nb){fprintf(stderr,"oom\n");return 1;}
  int nt=omp_get_max_threads(); u64 B=(u64)SEG*nt;
  u64 **PH=malloc(nt*sizeof(u64*)),**RM=malloc(nt*sizeof(u64*));
  for(int t=0;t<nt;t++){PH[t]=malloc(8ull*SEG);RM[t]=malloc(8ull*SEG);}
  double t0=omp_get_wtime();
  for(u64 base=1;base<=Y;base+=B){
    #pragma omp parallel
    { int t=omp_get_thread_num(); u64 lo=base+(u64)t*SEG; if(lo<=Y){ u64 len=SEG; if(lo+len>Y+1) len=Y+1-lo;
        phiseg(lo,len,PH[t],RM[t]);
        for(u64 i=0;i<len;i++){u64 v=PH[t][i]; if(v<=X){ setb(T,v); if((lo+i)&1) setb(O,v);} } } }
    // sequential first-occurrence for m<=X
    if(base<=X) for(int t=0;t<nt;t++){ u64 lo=base+(u64)t*SEG; if(lo>X) break; u64 len=SEG; if(lo+len>X+1) len=X+1-lo;
        u64*ph=PH[t]; for(u64 i=0;i<len;i++){u64 v=ph[i]; if(!getb(S,v)){S[v>>6]|=1ULL<<(v&63); Nb[(lo+i)>>6]|=1ULL<<((lo+i)&63);} } }
    if(((base-1)/B)%200==0) fprintf(stderr,"  m=%llu  %.0fs\n",(unsigned long long)base,omp_get_wtime()-t0);
  }
  fprintf(stderr,"sieve done %.0fs\n",omp_get_wtime()-t0);
  // final pass over x=1..X: V(x)=#T[1..x], V'(x)=#N[1..x]; record checkpoints, first all-even totient, extrema of V/V' per decade
  FILE*fe=getenv("EVENFILE")?fopen(getenv("EVENFILE"),"w"):0;
  u64 V=0,Vp=0; int ci=0; u64 firstEven=0; u64 nEven=0;
  double rmin=1e9,rmax=0; u64 xmin=0,xmax=0; u64 dec=10;
  printf("x V(x) V'(x) V-V' V/V' allEvenCount\n");
  for(u64 x=1;x<=X;x++){
    if(getb(T,x)){V++; if(!getb(O,x)){ nEven++; if(!firstEven) firstEven=x; if(fe) fprintf(fe,"%llu\n",(unsigned long long)x); }}
    if(getb(Nb,x)) Vp++;
    if(x>=1000000){ double r=(double)V/Vp; if(r<rmin){rmin=r;xmin=x;} if(r>rmax){rmax=r;xmax=x;} }
    if(ci<nck && x==ck[ci]){ printf("%llu %llu %llu %llu %.12f %llu\n",(unsigned long long)x,(unsigned long long)V,(unsigned long long)Vp,(unsigned long long)(V-Vp),(double)V/Vp,(unsigned long long)nEven); ci++; fflush(stdout);}
    if(x==dec*10 || x==X){ if(x>=10000000) printf("# interval up to %llu: min V/V' %.12f at %llu, max %.12f at %llu\n",(unsigned long long)x,rmin,(unsigned long long)xmin,rmax,(unsigned long long)xmax); if(x==dec*10){dec*=10; rmin=1e9;rmax=0;} }
  }
  printf("# first totient with no odd preimage (<=X): %llu ; count of such <=X: %llu\n",(unsigned long long)firstEven,(unsigned long long)nEven);
  if(fe) fclose(fe);
  fprintf(stderr,"total %.0fs\n",omp_get_wtime()-t0);
  return 0;
}
