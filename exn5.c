/* ellipsoid lottery -> coordinate/eigen climb on good starts. args: SEED SECONDS THR [P0] [CYC] [B] [R] */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include "ex4.h"
static uint64_t st_;
static inline uint64_t rnd(){ st_^=st_<<13; st_^=st_>>7; st_^=st_<<17; return st_; }
static inline double u01(){ return ((rnd()>>11)+0.5)*(1.0/9007199254740992.0); }
static inline double gauss(){ return sqrt(-2*log(u01()))*cos(6.283185307179586*u01()); }
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static double ulp(double x){ return nextafter(fabs(x),1e300)-fabs(x); }
static const double E[6][3]={{1,0,0},{0,1,0},{0,0,1},
 {-0.1166661,-0.99305116,-0.01544086},{0.99046839,-0.11748075,0.07190713},{-0.07322146,-0.00690456,0.99729181}};
static const double V[3][3]={{-0.1166661,0.99046839,-0.07322146},{-0.99305116,-0.11748075,-0.00690456},{-0.01544086,0.07190713,0.99729181}};
static const double lam[3]={0.00336445,0.00511039,0.12229138};
static double gbest=1;
static void report(double v,double*p,const char*tag){ if(v<gbest){gbest=v; printf("%s %.18f  %.17g %.17g %.17g\n",tag,v,p[0],p[1],p[2]); fflush(stdout);} if(v<=0.17670281118593066){ printf("CAND %.18f  %.17g %.17g %.17g\n",v,p[0],p[1],p[2]); fflush(stdout);} }
static double climb(double*p,double cur,int cycles,int B,long R){
  double un[6]; for(int d=0;d<3;d++) un[d]=ulp(p[d]); for(int d=3;d<6;d++) un[d]=ulp(p[2]);
  for(int c=0;c<cycles;c++) for(int d=0;d<6;d++){
    double bv=cur,bp[3]={p[0],p[1],p[2]}; int moved=0;
    for(int i=0;i<B;i+=L){ double A[L],Bq[L],D[L],O[L];
      for(int l=0;l<L;l++){ long k=(long)(rnd()%(2*R+1))-R; double s=k*un[d]; A[l]=p[0]+s*E[d][0];Bq[l]=p[1]+s*E[d][1];D[l]=p[2]+s*E[d][2]; }
      ex_rms4(A,Bq,D,O);
      for(int l=0;l<L;l++) if(O[l]<=bv && !(A[l]==p[0]&&Bq[l]==p[1]&&D[l]==p[2]) && (O[l]<bv||(rnd()&1))){ bv=O[l];bp[0]=A[l];bp[1]=Bq[l];bp[2]=D[l];moved=1; } }
    if(moved){ cur=bv; p[0]=bp[0];p[1]=bp[1];p[2]=bp[2]; report(cur,p,"CLIMB"); } }
  return cur; }

static double mvu(double x,long long k){ union{double d;long long l;}u; u.d=x; u.l+=k; return u.d; }
/* dense mining around p; re-centres on every strict improvement, then repeats */
static double mine(double*p,double v){ int W[3]={6,24,96};
  for(int w=0;w<3;w++){ for(long n=0;n<600000;n+=L){ double A[L],B[L],D[L],O[L];
      for(int l=0;l<L;l++){ long long m=2*W[w]+1; A[l]=mvu(p[0],(long long)(rnd()%m)-W[w]); B[l]=mvu(p[1],(long long)(rnd()%m)-W[w]); D[l]=mvu(p[2],(long long)(rnd()%m)-W[w]); }
      ex_rms4(A,B,D,O);
      for(int l=0;l<L;l++) if(O[l]<v){ v=O[l]; p[0]=A[l];p[1]=B[l];p[2]=D[l]; printf("MINE %.18f  %.17g %.17g %.17g\n",v,p[0],p[1],p[2]); fflush(stdout); report(v,p,"LOT"); w=-1; n=600000; break; }
      if(w<0) break; } }
  return v; }
int main(int argc,char**argv){
  st_=atoll(argv[1])*2654435761ULL+88172645463325252ULL; double T=atof(argv[2]);
  double c0[3]={6.6041415527,2.0578699416,1.2874383902}, sg[3]; for(int i=0;i<3;i++) sg[i]=sqrt(2*3e-18/3/lam[i]);
  double t0=now(); long starts=0,mined=0;
  while(now()-t0<T){ double A[L],B[L],D[L],O[L];
    for(int l=0;l<L;l++){ double z[3]; for(int k=0;k<3;k++) z[k]=gauss()*sg[k]; double d[3]; for(int r=0;r<3;r++){d[r]=0;for(int k=0;k<3;k++) d[r]+=V[r][k]*z[k];} A[l]=c0[0]+d[0];B[l]=c0[1]+d[1];D[l]=c0[2]+d[2]; }
    ex_rms4(A,B,D,O);
    for(int l=0;l<L;l++){ double p[3]={A[l],B[l],D[l]}; report(O[l],p,"LOT");
      if(O[l]<=0.17670281118593080){ starts++; double r=climb(p,O[l],10,300,3000);
        if(r<=0.17670281118593070){ mined++; r=mine(p,r); report(r,p,"LOT"); printf("PIT %.18f  %.17g %.17g %.17g\n",r,p[0],p[1],p[2]); fflush(stdout); } } } }
  printf("END starts %ld mined %ld best %.18f\n",starts,mined,gbest);
}
