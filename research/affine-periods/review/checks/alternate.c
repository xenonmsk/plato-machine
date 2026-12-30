/* Reimplementation for the combined article. Euclidean gcd, direct residues,
   and a separate sieve for prime divisors. No external input or dependencies. */
#include <assert.h>
#include <stdint.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <inttypes.h>
#ifdef NDEBUG
#error "Run with assertions enabled"
#endif
_Static_assert(UINT_MAX == 4294967295U, "Requires 32-bit unsigned");
enum { S = 45378, P = 2213, H = 174980 };
static unsigned first[H+1], latest[H+1], xs[S+1], gs[S+1];
static unsigned inv[P+1][P+1], seen[P+1], best[P+1];
static unsigned gcd(unsigned n, unsigned m) {
    while (m) { unsigned a=n%m; n=m; m=a; }
    return n;
}
static void word(uint64_t *h, unsigned value) {
    for (int j=0;j<4;j++) {
        *h ^= value % 256U;
        *h *= UINT64_C(1099511628211);
        value /= 256U;
    }
}
static void sieve(void) {
    /* Store the largest prime divisor, including the prime itself. */
    for (unsigned p=2;p<=H;p++) if (!first[p]) {
        for (unsigned j=p;j<=H;j+=p) first[j]=p;
        if (p>P) continue;
        inv[p][1]=1;
        for (unsigned i=2;i<p;i++) {
            inv[p][i]=p-(p/i)*inv[p][p%i]%p;
            assert(inv[p][i]*i%p==1);
        }
    }
}
static void spectrum(unsigned low, unsigned high) {
    uint64_t h=UINT64_C(14695981039346656037), steps=0;
    unsigned raw=0,cover=0,br=0,bp=0,bm=0;
    for (unsigned r=low;r<=high;r++) {
        unsigned y=1;
        for (unsigned m=1;m<=S;m++) {
            assert(y>0 && y<=1+9*(S+2218));
            xs[m]=y;
            gs[m]=gcd(m,y);
            y=gs[m]==1 ? y+m+r : y/gs[m];
        }
        for (unsigned p=2;p<=P;p++) if (first[p]==p) {
            unsigned G=1,V=0,u=0,kind=0,m=1;
            memset(seen,0,p*sizeof(*seen));
            for (;m<=S;m++) {
                if (m%p==0) {
                    if (xs[m]%p==0) { raw++;kind=1;break; }
                } else {
                    unsigned a=(((xs[m]%p)*G%p)*inv[p][m%p]+p-V)%p;
                    if (!seen[a]) {
                        seen[a]=m;
                        if (++u==p) { cover++;kind=2;break; }
                    }
                }
                if (gs[m]==1) V=(V+G)%p;
                else G=G*gs[m]%p;
            }
            assert(kind);
            word(&h,r); word(&h,p); word(&h,kind); word(&h,m); word(&h,u);
            steps+=m;
            if (m>bm) { bm=m;br=r;bp=p;memcpy(best,seen,p*sizeof(*best)); }
        }
    }
    assert(raw+cover==(high-low+1)*330);
    printf("%u %u %" PRIu64 " %016" PRIx64 " %u %u %u\n",raw,cover,steps,h,br,bp,bm);
    for (unsigned i=0;i<bp;i++) printf("%s%u",i?" ":"",best[i]);
    puts("");
}
static void rank_scan(void) {
    uint64_t h=UINT64_C(14695981039346656037), steps=0;
    unsigned slowest=0,parameter=0;
    for (unsigned r=4;r<=36223;r++) {
        unsigned y=1, n=0, m=1;
        for (;m<=H;m++) {
            assert(y>0 && y<=1+9*(H+36223));
            unsigned g=gcd(m,y);
            if (g==1) { y+=m+r; continue; }
            y/=g;
            while (g>1) {
                unsigned p=first[g];
                assert(p>=2 && g%p==0);
                if (latest[p]!=r) { latest[p]=r; n++; }
                g/=p;
            }
            if (n>=101) break;
        }
        assert(m<=H && n>=101);
        word(&h,r);word(&h,m);word(&h,n);
        steps+=m;
        if (m>slowest) { slowest=m;parameter=r; }
    }
    printf("%" PRIu64 " %016" PRIx64 " %u %u\n",steps,h,parameter,slowest);
}
int main(void) {
    sieve();
    spectrum(4,2034);
    spectrum(2035,2218);
    rank_scan();
    return 0;
}
