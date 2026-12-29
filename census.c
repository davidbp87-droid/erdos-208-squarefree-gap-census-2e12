// Exact squarefree-gap census, bitset version.
// Bit i of segment = squarefree(slo+i). Template from period 44100=4*9*25*49
// (p=2,3,5,7); clear multiples of p^2 for 11<=p<=4096 in segment and p>4096
// via sorted hit list per block. Gap hist g=1..7 by word masks
// popcount(A & (A>>g) & ~OR_{i<g}(A>>i)); gaps>=8 from A & ~OR_{i<=7}(A>>i),
// resolved individually. Checkpoint per block (existing block file = resume).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64;
static int cmp_u64(const void*a,const void*b){u64 x=*(const u64*)a,y=*(const u64*)b;return (x>y)-(x<y);}
static int *primes; static int nprimes;
static u64 Pext[3000]; // pattern bits duplicated, bit j = residue j mod 44100 survives p=2,3,5,7
int main(int argc,char**argv){
  u64 X=atoll(argv[1]), B=atoll(argv[2]); const char*dir=argv[3];
  int threads=argc>4?atoi(argv[4]):4; omp_set_num_threads(threads);
  int lim=2000000; unsigned char*c=calloc(lim+1,1); primes=malloc(200000*sizeof(int));
  for(int i=2;i<=lim;i++) if(!c[i]){primes[nprimes++]=i; if(1LL*i*i<=lim) for(long long j=1LL*i;j<=lim;j+=i)c[j]=1;}
  for(int j=0;j<88200;j++) if(j%4&&j%9&&j%25&&j%49) Pext[j/64]|=1ULL<<(j%64);
  const u64 L=705600ULL*32; const u64 W=L/64;
  u64 nblocks=(X+B-1)/B;
  #pragma omp parallel
  {
    u64 *seg=malloc(W*sizeof(u64)), *tmpl=malloc(W*sizeof(u64));
    #pragma omp for schedule(dynamic,1)
    for(u64 b=0;b<nblocks;b++){
      char path[512],tmp[600]; snprintf(path,sizeof path,"%s/block-%04llu.txt",dir,(unsigned long long)b);
      FILE*f=fopen(path,"r"); if(f){fclose(f);continue;}
      u64 lo=b*B+1, hi=(b+1)*B; if(hi>X)hi=X;
      // template for segment starting at slo with slo%44100 == lo%44100 (L multiple of 44100)
      u64 r=lo%44100;
      for(u64 w=0;w<W;w++){u64 idx=(r+64*w)%44100; int sh=idx%64;
        tmpl[w]=Pext[idx/64]>>sh | (sh?Pext[idx/64+1]<<(64-sh):0);}
      // large-prime hits
      size_t hcap=1<<20,nhit=0; u64*hits=malloc(hcap*sizeof(u64));
      for(int pi=0;pi<nprimes;pi++){u64 p=primes[pi]; if(p<=4096)continue; u64 q=p*p; if(q>hi)break;
        for(u64 m=((lo+q-1)/q)*q;m<=hi;m+=q){if(nhit==hcap){hcap*=2;hits=realloc(hits,hcap*sizeof(u64));}hits[nhit++]=m;}}
      qsort(hits,nhit,sizeof(u64),cmp_u64); size_t hptr=0;
      u64 count=0,first=0,last=0,hist[64]={0};
      size_t cap=4096,ecap=4096,nbig=0,nexc=0; u64*big=malloc(cap*2*sizeof(u64)),*exc=malloc(ecap*2*sizeof(u64));
      const double C=M_PI*M_PI/6.0;
      u64 prevword=0; int haveprev=0; u64 prevwordpos=0; // absolute position of bit0 of prevword
      u64 pending[64]; int npend=0;
      for(u64 slo=lo;slo<=hi;slo+=L){
        u64 shi=slo+L-1; if(shi>hi)shi=hi; u64 len=shi-slo+1; u64 words=(len+63)/64;
        memcpy(seg,tmpl,W*sizeof(u64));
        if(len<L){ // zero bits >=len
          if(len%64) seg[words-1]&= (1ULL<<(len%64))-1;
          for(u64 w=words;w<W;w++) seg[w]=0;
        }
        while(hptr<nhit&&hits[hptr]<=shi){u64 i=hits[hptr]-slo; seg[i/64]&=~(1ULL<<(i%64)); hptr++;}
        for(int pi=0;pi<nprimes;pi++){u64 p=primes[pi]; if(p<11)continue; if(p>4096)break; u64 q=p*p; if(q>shi)break;
          for(u64 m=((slo+q-1)/q)*q;m<=shi;m+=q){u64 i=m-slo; seg[i/64]&=~(1ULL<<(i%64));}}
        // first/last/count
        for(u64 w=0;w<words;w++) count+=__builtin_popcountll(seg[w]);
        if(!first){for(u64 w=0;w<words;w++) if(seg[w]){first=slo+64*w+__builtin_ctzll(seg[w]);break;}}
        for(u64 w=words;w-- >0;) if(seg[w]){last=slo+64*w+63-__builtin_clzll(seg[w]);break;}
        // resolve pending gap>=8 starts from previous segment
        if(npend){
          // find first set bit in this segment
          u64 fb=0; for(u64 w=0;w<words;w++) if(seg[w]){fb=slo+64*w+__builtin_ctzll(seg[w]);break;}
          for(int i=0;i<npend;i++){u64 s=pending[i]; if(fb&&fb>s){u64 g=fb-s; hist[g]++;
            if(g>=12){if(nbig==cap){cap*=2;big=realloc(big,cap*2*sizeof(u64));}big[2*nbig]=s;big[2*nbig+1]=g;nbig++;}
            if(s>16&&g*log(log((double)s))/log((double)s)>C){if(nexc==ecap){ecap*=2;exc=realloc(exc,ecap*2*sizeof(u64));}exc[2*nexc]=s;exc[2*nexc+1]=g;nexc++;}
          }}
          npend=0;
        }
        // word-mask scan; process prevword with seg[0] as next, then seg[0..words-2]
        // unify: iterate w from -1..words-2 conceptually via arrays
        for(long wi=-1;wi<(long)words-1;wi++){
          u64 A,next; u64 pos; // pos = absolute number of bit0
          if(wi<0){ if(!haveprev) continue; A=prevword; next=seg[0]; pos=prevwordpos; }
          else { A=seg[wi]; next=seg[wi+1]; pos=slo+64*wi; }
          if(!A) continue;
          u64 U=0;
          for(int g=1;g<=7;g++){
            u64 sh=(A>>g)|(next<<(64-g));
            u64 mm=A&sh&~U; hist[g]+=__builtin_popcountll(mm);
            if(g>=5&&pos<100000) while(mm){int bit=__builtin_ctzll(mm);mm&=mm-1;u64 s=pos+bit;
              if(s>16&&g*log(log((double)s))/log((double)s)>C){
                if(nexc==ecap){ecap*=2;exc=realloc(exc,ecap*2*sizeof(u64));}
                exc[2*nexc]=s;exc[2*nexc+1]=g;nexc++;}}
            U|=sh;
          }
          u64 M=A&~U; // gap>=8 starts (or near block end)
          while(M){int bit=__builtin_ctzll(M); M&=M-1; u64 s=pos+bit;
            if(s>hi-7) continue; // boundary handled by aggregate / last
            // find next set bit after s+7 within segment (or pending)
            u64 found=0;
            if(wi>=0){
              u64 startbit=bit+8;
              for(u64 w=wi+startbit/64;w<words;w++){
                u64 word=seg[w]; if(w==(u64)wi+startbit/64&&startbit%64) word&=~((1ULL<<(startbit%64))-1);
                if(word){found=slo+64*w+__builtin_ctzll(word);break;}
              }
            } else {
              // s in prevword; next set bit is in seg (first set bit) since gap>=8>word remainder? not necessarily:
              // search seg from bit (s+8)-(slo) 
              long off=(long)(s+8)-(long)slo;
              if(off<0){ /* next could be in prevword after s+8: impossible, M ensured none within 7, but bits s+8..end of prevword */
                u64 word=prevword; int sb=bit+8; if(sb<64){word&=~((1ULL<<sb)-1); if(word)found=pos+__builtin_ctzll(word);}
                off=0;
              }
              if(!found) for(u64 w=off/64;w<words;w++){u64 word=seg[w];
                if(w==(u64)(off/64)&&off%64)word&=~((1ULL<<(off%64))-1);
                if(word){found=slo+64*w+__builtin_ctzll(word);break;}}
            }
            if(!found){ if(npend<64) pending[npend++]=s; continue; }
            u64 g=found-s; hist[g]++;
            if(g>=12){if(nbig==cap){cap*=2;big=realloc(big,cap*2*sizeof(u64));}big[2*nbig]=s;big[2*nbig+1]=g;nbig++;}
            if(s>16&&g*log(log((double)s))/log((double)s)>C){if(nexc==ecap){ecap*=2;exc=realloc(exc,ecap*2*sizeof(u64));}exc[2*nexc]=s;exc[2*nexc+1]=g;nexc++;}
          }
        }
        prevword=seg[words-1]; prevwordpos=slo+64*(words-1); haveprev=1;
        if(shi==hi){ // process final word with next=0
          u64 A=prevword,pos=prevwordpos,U=0;
          for(int g=1;g<=7;g++){u64 sh=A>>g; hist[g]+=__builtin_popcountll(A&sh&~U); U|=sh;}
          // gap>=8 starts in final word with s<=hi-7: next set bit within word
          u64 M=A&~U;
          while(M){int bit=__builtin_ctzll(M);M&=M-1;u64 s=pos+bit; if(s>hi-7)continue;
            u64 word=A; int sb=bit+8; u64 found=0;
            if(sb<64){word&=~((1ULL<<sb)-1); if(word)found=pos+__builtin_ctzll(word);}
            if(found){u64 g=found-s;hist[g]++;
              if(g>=12){if(nbig==cap){cap*=2;big=realloc(big,cap*2*sizeof(u64));}big[2*nbig]=s;big[2*nbig+1]=g;nbig++;}
              if(s>16&&g*log(log((double)s))/log((double)s)>C){if(nexc==ecap){ecap*=2;exc=realloc(exc,ecap*2*sizeof(u64));}exc[2*nexc]=s;exc[2*nexc+1]=g;nexc++;}
            } // else s is last squarefree; boundary gap handled by aggregate
          }
        }
      }
      u64 maxgap=0,maxstart=0; for(int g=63;g>=1;g--) if(hist[g]){maxgap=g;break;}
      // maxstart from big list if maxgap>=12 else 0 (aggregate recomputes from big/boundary)
      for(size_t i=0;i<nbig;i++) if(big[2*i+1]==maxgap){maxstart=big[2*i];break;}
      snprintf(tmp,sizeof tmp,"%s.tmp%d",path,omp_get_thread_num());
      f=fopen(tmp,"w");
      fprintf(f,"block %llu lo %llu hi %llu count %llu first %llu last %llu maxgap %llu maxstart %llu\n",
        (unsigned long long)b,(unsigned long long)lo,(unsigned long long)hi,(unsigned long long)count,
        (unsigned long long)first,(unsigned long long)last,(unsigned long long)maxgap,(unsigned long long)maxstart);
      fprintf(f,"hist"); for(int g=1;g<64;g++) if(hist[g])fprintf(f," %d:%llu",g,(unsigned long long)hist[g]); fprintf(f,"\n");
      fprintf(f,"big %zu\n",nbig); for(size_t i=0;i<nbig;i++)fprintf(f,"%llu %llu\n",(unsigned long long)big[2*i],(unsigned long long)big[2*i+1]);
      fprintf(f,"exc %zu\n",nexc); for(size_t i=0;i<nexc;i++)fprintf(f,"%llu %llu\n",(unsigned long long)exc[2*i],(unsigned long long)exc[2*i+1]);
      fclose(f); rename(tmp,path); free(hits);free(big);free(exc);
      fprintf(stderr,"block %llu done count %llu\n",(unsigned long long)b,(unsigned long long)count);fflush(stderr);
    }
    free(seg);free(tmpl);
  }
  return 0;
}
