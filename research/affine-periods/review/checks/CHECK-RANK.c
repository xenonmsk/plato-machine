/* Independent literal prefix replay using binary gcd. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <inttypes.h>
#include <assert.h>
#include <string.h>
#define LAST 36223
#define SMALL_LAST 22323
#define CAP 1000000
typedef struct {uint32_t p,t;uint64_t cash;uint32_t raw;} Hit;
typedef struct {unsigned k,last,cap,maxR,maxT,maxCount,fail,rows;
                uint64_t total,hash; Hit witness[128];} Report;
static uint32_t first[CAP+1], mark[CAP+1];
static unsigned gcd_binary(uint64_t a,unsigned b) {
    if (!a) return b;
    if (!b) return a;
    unsigned s=__builtin_ctzll(a|b);
    a>>=__builtin_ctzll(a);
    do {
       b>>=__builtin_ctz(b);
       if (a>b) {uint64_t t=a;a=b;b=t;}
       b-=a;
    } while (b);
    uint64_t g=a<<s; assert(g<=CAP); return (unsigned)g;
}
static void add(Report *r,unsigned R,unsigned t,unsigned n,Hit *h) {
    r->rows++;r->total+=t;
    unsigned x[3]={R,t,n};
    for(unsigned i=0;i<3;i++)for(unsigned j=0;j<4;j++){
      r->hash^=(x[i]>>(j*8))&255U;r->hash*=UINT64_C(1099511628211);
    }
    if(t>r->cap||n<=r->k){r->fail++;return;}
    if(t>r->maxT){r->maxT=t;r->maxR=R;r->maxCount=n;memcpy(r->witness,h,n*sizeof *h);}
}
static void print_report(Report *r){
  printf("{\"K\":%u,\"Rmax\":%u,\"limit\":%u,\"max\":%u,\"maxR\":%u,\"sum_steps\":%"PRIu64",\"failure_count\":%u,\"row_count\":%u,\"row_FNV1a64\":\"%016"PRIx64"\",\"worst_hits\":[",
      r->k,r->last,r->cap,r->maxT,r->maxR,r->total,r->fail,r->rows,r->hash);
  for(unsigned j=0;j<r->maxCount;j++){
     Hit h=r->witness[j];
     printf("%s[%u,%u,%"PRIu64",%u]",j?",":"",h.p,h.t,h.cash,h.raw);
  }
  printf("]}\n");
}
int main(void){
   /* Assign least factor by increasing prime; every remaining entry is prime. */
   for(unsigned p=2;p<=CAP;p++)if(!first[p]){
      first[p]=p;for(uint64_t t=(uint64_t)p*p;t<=CAP;t+=p)if(!first[t])first[t]=p;
   }
   Report a={.k=80,.last=SMALL_LAST,.cap=500000,.hash=UINT64_C(14695981039346656037)};
   Report b={.k=100,.last=LAST,.cap=CAP,.hash=UINT64_C(14695981039346656037)};
   uint64_t largest_cash=0;
   for(unsigned R=4;R<=LAST;R++){
      unsigned n=0,t;uint64_t x=1;Hit hits[128];int paid80=0;
      for(t=1;t<=CAP;t++){
         if(x>largest_cash)largest_cash=x;
         unsigned g=gcd_binary(x,t);
         assert(g>=1 && t%g==0 && x%g==0);
         if(g==1){x+=(uint64_t)t+R;}
         else {
           unsigned rem=g;
           for(;rem>1;){
              unsigned p=first[rem]; assert(p>=2 && rem%p==0);
              if(mark[p]!=R){ mark[p]=R; assert(n<128);hits[n++]=(Hit){p,t,x,g}; }
              do{rem/=p;}while(rem%p==0);
           }
           x/=g;
         }
         if(R<=SMALL_LAST&&!paid80&&n>80){add(&a,R,t,n,hits);paid80=1;}
         if(n>100){add(&b,R,t,n,hits);break;}
      }
      if(t>CAP||n<=100){fprintf(stderr,"unpaid R=%u n=%u t=%u\n",R,n,t);return 1;}
      if(R<=SMALL_LAST&&!paid80){fprintf(stderr,"unpaid K80 R=%u\n",R);return 2;}
      if(R%5000==0)fprintf(stderr,"completed R=%u total=%"PRIu64"\n",R,b.total);
   }
   assert(a.rows==(SMALL_LAST-3)&&b.rows==(LAST-3)); assert(!a.fail&&!b.fail);
   print_report(&a);print_report(&b);
   fprintf(stderr,"largest actual input cash=%"PRIu64"\n",largest_cash);
   return 0;
}
