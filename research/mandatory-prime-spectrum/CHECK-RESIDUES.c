/* Independent fixed spectrum scan.
   Cash: binary gcd, not author Euclid/factor-clock.  For each prime
   maintain A_m=G_m X_m - m V_m mod p, with update
   grant A' = A + G*(R-1)-V ; division A' = A-V .
   Then forbidden sigma=A/m. No slope beta calculation, no Barrett. */
#include <stdio.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#define MAXP 2213u
#define CAP 100000u
#define LAST 2218u
#define NP 330u
static uint32_t raw[CAP+1],cash[CAP+1],ps[NP];
static uint16_t inv[NP][MAXP+1];
static uint32_t recorded[MAXP+1];
typedef struct {uint32_t lo,hi,rows,wR,wp,wclock,wkind;
                uint64_t raw,cover,fail,steps,hash;
                uint32_t whits[MAXP+1];} Report;
static unsigned bgcd(unsigned a,unsigned b){
    if (!a)return b;
    if (!b)return a;
    unsigned s=__builtin_ctz(a|b);
    a>>=__builtin_ctz(a);
    do{
       b>>=__builtin_ctz(b);
       if(a>b){unsigned t=a;a=b;b=t;}
       b-=a;
    }while(b);
    return a<<s;
}
static uint32_t power(uint32_t a,uint32_t k,uint32_t p){
    uint32_t w=1;
    while(k){if(k&1)w=w*a%p;a=a*a%p;k>>=1;}return w;
}
static void init(void){
    unsigned n=0;
    for(unsigned p=2;p<=MAXP;p++){
        int prime=1;
        for(unsigned j=2;j*j<=p;j++)if(p%j==0){prime=0;break;}
        if(!prime)continue;
        assert(n<NP);ps[n]=p;
        for(unsigned j=1;j<p;j++){
            inv[n][j]=power(j,p-2,p);
            assert((uint32_t)inv[n][j]*j%p==1);
        }
        n++;
    }assert(n==NP);
}
static uint64_t hashword(uint64_t h,uint32_t x){
    for(unsigned j=0;j<4;j++){h^=(x>>(8*j))&255U;h*=UINT64_C(1099511628211);}
    return h;
}
static void save(Report *o,unsigned R,unsigned p,unsigned kind,unsigned m,unsigned n){
    o->rows++;
    if(kind==1)o->raw++;
    else if(kind==2)o->cover++;
    else o->fail++;
    o->steps+=m;
    unsigned a[5]={R,p,kind,m,n};
    for(unsigned i=0;i<5;i++)o->hash=hashword(o->hash,a[i]);
    if(m>o->wclock){o->wclock=m;o->wR=R;o->wp=p;o->wkind=kind;
                    memcpy(o->whits,recorded,p*sizeof *recorded);}
}
static void report(Report *o){
    printf("{\"rmin\":%u,\"rmax\":%u,\"pmax\":%u,\"primes\":%u,\"cap\":%u,\"pairs\":%u,\"raw\":%"PRIu64",\"cover\":%"PRIu64",\"fail\":%"PRIu64",\"steps\":%"PRIu64",\"digest\":\"%016"PRIx64"\",\"worst\":{\"R\":%u,\"p\":%u,\"clock\":%u,\"kind\":%u,\"hits\":[",
            o->lo,o->hi,MAXP,NP,CAP,o->rows,o->raw,o->cover,o->fail,o->steps,o->hash,o->wR,o->wp,o->wclock,o->wkind);
    for(unsigned f=0;f<o->wp;f++)printf("%s%u",f?",":"",o->whits[f]);
    printf("]}}\n");
}
int main(void){
    init(); Report a={.lo=4,.hi=2034,.hash=UINT64_C(14695981039346656037)};
    Report b={.lo=2035,.hi=2218,.hash=UINT64_C(14695981039346656037)};
    unsigned maxcash=0;
    for(unsigned R=4;R<=LAST;R++){
        unsigned X=1;
        for(unsigned m=1;m<=CAP;m++){
            if(X>maxcash)maxcash=X;
            const unsigned g=bgcd(X,m);
            assert(g>0&&m%g==0&&X%g==0);
            raw[m]=g;cash[m]=X;
            if(g==1)X+=m+R;else X/=g;
            assert(X>0&&X<1u+9u*(CAP+LAST));
        }
        Report *o=R<=2034?&a:&b;
        for(unsigned ip=0;ip<NP;ip++){
            unsigned p=ps[ip],G=1,V=0,A=1,GR=(R-1)%p,n=0,kind=0,m=1,t=1;
            memset(recorded,0,p*sizeof *recorded);
            for(;m<=CAP;m++){
                const unsigned g=raw[m],gp=g%p;
                if(gp==0){kind=1;break;}
                if(t){
                    unsigned sigma=A*(unsigned)inv[ip][t]%p;
                    if(!recorded[sigma]){
                        recorded[sigma]=m;n++;
                        if(n==p){kind=2;break;}
                    }
                } else{assert(cash[m]%p!=0);}
                /* Independently check invariant sparsely against exact stored cash. */
                if((m&4095)==1){unsigned lhs=(G*(cash[m]%p)+p-V*t%p)%p;assert(lhs==A);}
                if(g==1){
                    A+=GR;if(A>=p)A-=p;
                    A+=p-V;if(A>=p)A-=p;
                    V+=G;if(V>=p)V-=p;
                }else{
                    A+=p-V;if(A>=p)A-=p;
                    G=G*gp%p;GR=GR*gp%p;
                }
                assert(A<p&&V<p&&G>0&&G<p&&GR<p);
                if(++t==p)t=0;
            }
            if(!kind){fprintf(stderr,"unpaid R=%u p=%u n=%u\n",R,p,n);return 1;}
            save(o,R,p,kind,m,n);
        }
        if(R%200==0)fprintf(stderr,"R=%u steps=%"PRIu64"\n",R,a.steps+b.steps);
    }
    assert(a.rows==(2034-4+1)*NP&&b.rows==(2218-2035+1)*NP);
    report(&a);report(&b);fprintf(stderr,"max actual input cash=%u\n",maxcash);
    return 0;
}
