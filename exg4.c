/* progressive search from a start point: local lottery around the current best + climb; never loops on one spot.
   args: SEED SECONDS Kp Ki Kd [P0 kick-scale, default 3e-18] [margin in lattice steps, default 3] */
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
static double gv=1, gp[3];
static void note(double v,double*p){ if(v<gv){ gv=v; gp[0]=p[0];gp[1]=p[1];gp[2]=p[2]; printf("BEST %.18f  %.17g %.17g %.17g\n",v,p[0],p[1],p[2]); fflush(stdout);} }
static double climb(double*p,double cur,int cycles,int B,long R){
  double un[6]; for(int d=0;d<3;d++) un[d]=ulp(p[d]); for(int d=3;d<6;d++) un[d]=ulp(p[2]);
  for(int c=0;c<cycles;c++) for(int d=0;d<6;d++){
    double bv=cur,bp[3]={p[0],p[1],p[2]}; int moved=0;
    for(int i=0;i<B;i+=L){ double A[L],Bq[L],D[L],O[L];
      for(int l=0;l<L;l++){ long k=(long)(rnd()%(2*R+1))-R; double s=k*un[d]; A[l]=p[0]+s*E[d][0];Bq[l]=p[1]+s*E[d][1];D[l]=p[2]+s*E[d][2]; }
      ex_rms4(A,Bq,D,O);
      for(int l=0;l<L;l++) if(O[l]<=bv && !(A[l]==p[0]&&Bq[l]==p[1]&&D[l]==p[2]) && (O[l]<bv||(rnd()&1))){ bv=O[l];bp[0]=A[l];bp[1]=Bq[l];bp[2]=D[l];moved=1; } }
    if(moved){ cur=bv; p[0]=bp[0];p[1]=bp[1];p[2]=bp[2]; note(cur,p); } }
  return cur; }
int main(int argc,char**argv){
  st_=atoll(argv[1])*2654435761ULL+88172645463325252ULL; double T=atof(argv[2]);
  double base[3]={atof(argv[3]),atof(argv[4]),atof(argv[5])};
  double P0=argc>6?atof(argv[6]):3e-18; double marg=(argc>7?atof(argv[7]):3)*2.7755575615628914e-17;
  double bv; { double A[L],B[L],D[L],O[L]; for(int l=0;l<L;l++){A[l]=base[0];B[l]=base[1];D[l]=base[2];} ex_rms4(A,B,D,O); bv=O[0]; }
  note(bv,base); double t0=now(); long kicks=0,climbs=0,adv=0;
  while(now()-t0<T){
    /* local lottery around the current best base, scale varies per round */
    double sc=P0*pow(10,(u01()*2-1)); double sg[3]; for(int i=0;i<3;i++) sg[i]=sqrt(2*sc/3/lam[i]);
    for(int rep=0;rep<250;rep++){ double A[L],Bq[L],D[L],O[L];
      for(int l=0;l<L;l++){ double z[3],d[3]; for(int k=0;k<3;k++) z[k]=gauss()*sg[k]; for(int r=0;r<3;r++){d[r]=0;for(int k=0;k<3;k++) d[r]+=V[r][k]*z[k];} A[l]=base[0]+d[0];Bq[l]=base[1]+d[1];D[l]=base[2]+d[2]; }
      ex_rms4(A,Bq,D,O); kicks+=L;
      for(int l=0;l<L;l++){ note(O[l],(double[]){A[l],Bq[l],D[l]});
        if(O[l]<=bv+marg){ double p[3]={A[l],Bq[l],D[l]}; double r=climb(p,O[l],8,1500,4000); climbs++;
          if(r<bv){ bv=r; base[0]=p[0];base[1]=p[1];base[2]=p[2]; adv++; printf("ADVANCE %.18f (%ld)\n",bv,adv); fflush(stdout); }
          else if(r==bv && (rnd()%4==0)){ base[0]=p[0];base[1]=p[1];base[2]=p[2]; } } } } }
  printf("END kicks %ld climbs %ld advances %ld best %.18f  %.17g %.17g %.17g\n",kicks,climbs,adv,gv,gp[0],gp[1],gp[2]);
}
