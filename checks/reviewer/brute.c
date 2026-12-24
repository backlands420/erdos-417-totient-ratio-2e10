/* brute: phi by trial-division-free sieve up to Y; X<=1e5, Y=1e6 (phi(m)>1e5 for m>1e6 by Rosser-Schoenfeld) */
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char**argv){
  long X=atol(argv[1]), Y=atol(argv[2]), lo=atol(argv[3]), hi=atol(argv[4]);
  long *ph=malloc((Y+1)*sizeof(long));
  for(long i=0;i<=Y;i++) ph[i]=i;
  for(long p=2;p<=Y;p++) if(ph[p]==p) for(long k=p;k<=Y;k+=p) ph[k]-=ph[k]/p;
  char *tot=calloc(X+1,1),*odd=calloc(X+1,1),*seen=calloc(X+1,1);
  long nm=0;
  for(long m=1;m<=Y;m++) if(ph[m]<=X){nm++; tot[ph[m]]=1; if(m&1) odd[ph[m]]=1; if(m>Y/2) {fprintf(stderr,"cutoff too small? m=%ld\n",m);} }
  printf("#m with phi<=X: %ld\n",nm); {long c=0; for(long v=1;v<=X;v++) c+=odd[v]; printf("#values with odd preimage: %ld\n",c);}
  long V=0,Vp=0,E=0; double mn=1e9,mx=0; long mnx=0,mxx=0;
  for(long x=1;x<=X;x++){
    V+=tot[x]; if(tot[x]&&!odd[x]) {E++; printf("  no-odd %ld\n",x);}
    long v=ph[x]; if(!seen[v]){seen[v]=1;Vp++;}
    double r=(double)V/Vp;
    if(x>=lo&&x<=hi){ if(r<mn){mn=r;mnx=x;} if(r>mx){mx=r;mxx=x;} }
    if(x==10||x==100||x==1000||x==10000||x==12345||x==54321||x==99999||x==X) printf("x=%ld V=%ld V'=%ld E=%ld\n",x,V,Vp,E);
  }
  printf("min %.15f at %ld, max %.15f at %ld\n",mn,mnx,mx,mxx);
}
