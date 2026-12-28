#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include "ex4.h"
static uint64_t st_;
static inline uint64_t rnd(){ st_^=st_<<13; st_^=st_>>7; st_^=st_<<17; return st_; }
static inline double u01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static double mvu(double x,long long k){ union{double d;long long l;}u; u.d=x; u.l+=k; return u.d; }
static double best=1; static double CAND=0.17670281118593066;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static double c0[3]={6.6041415527,2.0578699416,1.2874383902}, hw[3]={2e-7,2e-7,4e-8};
typedef struct{double b[3]; double m;} Cell;
static double sample(double*base,int W,int n){ /* returns mean in steps, tracks min */
  double s=0; int cnt=0;
  for(int i=0;i<n;i+=L){ double A[L],B[L],D[L],O[L];
    for(int l=0;l<L;l++){ long long w=2*W+1; A[l]=mvu(base[0],(long long)(rnd()%w)-W);B[l]=mvu(base[1],(long long)(rnd()%w)-W);D[l]=mvu(base[2],(long long)(rnd()%w)-W);}
    ex_rms4(A,B,D,O);
    for(int l=0;l<L;l++){ s+=(O[l]-0.1767028111859)*1e13; cnt++;
      if(O[l]<best){best=O[l]; printf("BEST %.18f  %.17g %.17g %.17g\n",O[l],A[l],B[l],D[l]); fflush(stdout);}
      if(O[l]<=CAND){ printf("CAND %.18f  %.17g %.17g %.17g\n",O[l],A[l],B[l],D[l]); fflush(stdout);} } }
  return s/cnt; }
static int cmp(const void*a,const void*b){ double x=((Cell*)a)->m,y=((Cell*)b)->m; return x<y?-1:x>y; }
int main(int argc,char**argv){
  st_=atoll(argv[1])*2654435761ULL+88172645463325252ULL; double T=atof(argv[2]); int W=atoi(argv[3]);
  double t0=now(); int N=4096;
  Cell*c=malloc(N*sizeof(Cell)); long rounds=0;
  while(now()-t0<T){
    for(int i=0;i<N;i++){ for(int j=0;j<3;j++) c[i].b[j]=c0[j]+(2*u01()-1)*hw[j]; c[i].m=sample(c[i].b,W,16); }
    int n=N;
    int ns[3]={128,512,4096};
    for(int r=0;r<3;r++){ qsort(c,n,sizeof(Cell),cmp); n=n/8; for(int i=0;i<n;i++){ double m=sample(c[i].b,W,ns[r]); c[i].m=m; } }
    qsort(c,n,sizeof(Cell),cmp);
    rounds++; printf("round %ld topcell mean %.4f best %.18f\n",rounds,c[0].m,best); fflush(stdout);
  }
}
