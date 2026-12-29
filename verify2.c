// Second implementation: plain segmented sieve marking multiples of p^2 for ALL
// primes p (no small-prime pattern, no large-prime bucketing), single thread.
// Usage: ./verify2 X   prints count, hist, maxgap, exceedance count/list.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
int main(int argc,char**argv){
  u64 X=atoll(argv[1]); int lim=2000000;
  unsigned char *c=calloc(lim+1,1); int *pr=malloc(200000*sizeof(int)); int np=0;
  for(int i=2;i<=lim;i++) if(!c[i]){pr[np++]=i; if(1LL*i*i<=lim) for(long long j=1LL*i;j<=lim;j+=i)c[j]=1;}
  const u64 SEG=1<<23; unsigned char *seg=malloc(SEG);
  u64 count=0,prev=0,maxgap=0,maxstart=0,hist[64]={0}; long nexc=0;
  const double C=M_PI*M_PI/6.0;
  for(u64 slo=1;slo<=X;slo+=SEG){
    u64 shi=slo+SEG-1; if(shi>X)shi=X; u64 len=shi-slo+1; memset(seg,1,len);
    for(int i=0;i<np;i++){u64 p=pr[i],q=p*p; if(q>shi)break;
      for(u64 m=((slo+q-1)/q)*q;m<=shi;m+=q) seg[m-slo]=0;}
    for(u64 i=0;i<len;i++) if(seg[i]){u64 n=slo+i;count++;
      if(prev){u64 g=n-prev;hist[g]++; if(g>maxgap){maxgap=g;maxstart=prev;}
        if(g>=5&&prev>16&&g*log(log((double)prev))/log((double)prev)>C){nexc++;printf("exc %llu %llu\n",(unsigned long long)prev,(unsigned long long)g);}}
      prev=n;}
  }
  printf("X %llu Q %llu last %llu maxgap %llu maxstart %llu nexc %ld\n",(unsigned long long)X,
    (unsigned long long)count,(unsigned long long)prev,(unsigned long long)maxgap,(unsigned long long)maxstart,nexc);
  printf("hist"); for(int g=1;g<64;g++) if(hist[g])printf(" %d:%llu",g,(unsigned long long)hist[g]); printf("\n");
  return 0;
}
