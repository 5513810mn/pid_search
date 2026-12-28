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
int main(int argc,char**argv){
  st_=atoll(argv[1])*2654435761ULL+88172645463325252ULL; double T=atof(argv[2]), THR=atof(argv[3]);
  double P0=argc>4?atof(argv[4]):3e-18; int CYC=argc>5?atoi(argv[5]):10; int B=argc>6?atoi(argv[6]):300; long R=argc>7?atol(argv[7]):3000;
  double c0[3]={6.6041415527,2.0578699416,1.2874383902}, sg[3]; for(int i=0;i<3;i++) sg[i]=sqrt(2*P0/3/lam[i]);
  double t0=now(); long n=0,starts=0,deep=0;
  while(now()-t0<T){ double A[L],Bq[L],D[L],O[L];
    for(int l=0;l<L;l++){ double z[3]; for(int k=0;k<3;k++) z[k]=gauss()*sg[k]; double d[3]; for(int r=0;r<3;r++){d[r]=0;for(int k=0;k<3;k++) d[r]+=V[r][k]*z[k];} A[l]=c0[0]+d[0];Bq[l]=c0[1]+d[1];D[l]=c0[2]+d[2]; }
    ex_rms4(A,Bq,D,O); n+=L;
    for(int l=0;l<L;l++){ double p[3]={A[l],Bq[l],D[l]}; report(O[l],p,"LOT");
      if(O[l]<=THR){ starts++; double r=climb(p,O[l],CYC,B,R);
        if(r<=0.17670281118593070){ deep++; double lastbest=r; int stale=0;
          while(stale<15 && now()-t0<T){ double r2=climb(p,r,1,4000,20000); if(r2<r){ r=r2; stale=0; printf("DEEP %.18f  %.17g %.17g %.17g\n",r,p[0],p[1],p[2]); fflush(stdout);} else stale++; }
          (void)lastbest; } } }
    if((n/L)%2000000==0) { printf("n %ld starts %ld deep %ld best %.18f\n",n,starts,deep,gbest); fflush(stdout);} }
  printf("END deep %ld n %ld starts %ld best %.18f\n",deep,n,starts,gbest);
}
