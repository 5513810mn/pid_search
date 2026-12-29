/* relay search: produce 619 pits, mine them to 592, mine those to 564, and so on. args: SEED SECONDS */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <unistd.h>
#include <pthread.h>
#include "ex4.h"
static __thread uint64_t st_;
static inline uint64_t rnd(){ st_^=st_<<13; st_^=st_>>7; st_^=st_<<17; return st_; }
static inline double u01(){ return ((rnd()>>11)+0.5)*(1.0/9007199254740992.0); }
static inline double gauss(){ return sqrt(-2*log(u01()))*cos(6.283185307179586*u01()); }
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static double mvu(double x,long long k){ union{double d;long long l;}u; u.d=x; u.l+=k; return u.d; }
static double ulp(double x){ return nextafter(fabs(x),1e300)-fabs(x); }
static const double E[6][3]={{1,0,0},{0,1,0},{0,0,1},{-0.1166661,-0.99305116,-0.01544086},{0.99046839,-0.11748075,0.07190713},{-0.07322146,-0.00690456,0.99729181}};
static const double V[3][3]={{-0.1166661,0.99046839,-0.07322146},{-0.99305116,-0.11748075,-0.00690456},{-0.01544086,0.07190713,0.99729181}};
static const double lam[3]={0.00336445,0.00511039,0.12229138};
/* levels: 0=<=619, 1=<=592, 2=<=564, 3=<=536, 4=<=508 */
static const double TH[5]={0.17670281118593063,0.17670281118593060,0.17670281118593057,0.17670281118593055,0.17670281118593052};
static const char*NAME[5]={"619","592","564","536","508"};
static const int TIMES[5]={2,6,16,60,60};
#define CAP 20000
typedef struct{ double p[3]; int used; } Pt3;
static Pt3 Q[5][CAP]; static int nQ[5]; static double best=1, TEND;
static pthread_mutex_t mx=PTHREAD_MUTEX_INITIALIZER;
static int level(double v){ int l=-1; for(int i=0;i<5;i++) if(v<TH[i]) l=i; return l; }
static void push(double v,const double*p){ int l=level(v); if(l<0) return;
  pthread_mutex_lock(&mx);
  int near=0; for(int i=0;i<nQ[l];i++) if(fabs(Q[l][i].p[0]-p[0])<2e-13&&fabs(Q[l][i].p[1]-p[1])<2e-13&&fabs(Q[l][i].p[2]-p[2])<5e-14) near++;
  if(near<2 && nQ[l]<CAP){ Pt3*q=&Q[l][nQ[l]++]; q->p[0]=p[0];q->p[1]=p[1];q->p[2]=p[2];q->used=0;
    printf("FOUND%s %.18f  %.17g %.17g %.17g\n",NAME[l],v,p[0],p[1],p[2]); }
  if(v<best){ best=v; printf("BEST %.18f  %.17g %.17g %.17g\n",v,p[0],p[1],p[2]); }
  fflush(stdout); pthread_mutex_unlock(&mx); }
static int take(double*p){ int ok=-1; pthread_mutex_lock(&mx);
  for(int l=4;l>=0&&ok<0;l--){ int pick=-1; for(int i=0;i<nQ[l];i++) if(Q[l][i].used<TIMES[l] && (pick<0||Q[l][i].used<Q[l][pick].used)) pick=i;
    if(pick>=0){ Q[l][pick].used++; p[0]=Q[l][pick].p[0];p[1]=Q[l][pick].p[1];p[2]=Q[l][pick].p[2]; ok=l; } }
  pthread_mutex_unlock(&mx); return ok; }
static void mine(const double*c){ static const int W[4]={3,8,32,128};
  int w=rnd()%4; for(long n=0;n<1000000;n+=L){ double A[L],B[L],D[L],O[L]; long long m=2*W[w]+1;
    for(int l=0;l<L;l++){ A[l]=mvu(c[0],(long long)(rnd()%m)-W[w]); B[l]=mvu(c[1],(long long)(rnd()%m)-W[w]); D[l]=mvu(c[2],(long long)(rnd()%m)-W[w]); }
    ex_rms4(A,B,D,O);
    for(int l=0;l<L;l++) if(O[l]<TH[0]){ double p[3]={A[l],B[l],D[l]}; if(O[l]<TH[1]||level(O[l])>=0) push(O[l],p); } } }
static double climb(double*p,double cur,int cycles,int B,long R){
  double un[6]; for(int d=0;d<3;d++) un[d]=ulp(p[d]); for(int d=3;d<6;d++) un[d]=ulp(p[2]);
  for(int c=0;c<cycles;c++) for(int d=0;d<6;d++){ double bv=cur,bp[3]={p[0],p[1],p[2]}; int moved=0;
    for(int i=0;i<B;i+=L){ double A[L],Bq[L],D[L],O[L];
      for(int l=0;l<L;l++){ long k=(long)(rnd()%(2*R+1))-R; double s=k*un[d]; A[l]=p[0]+s*E[d][0];Bq[l]=p[1]+s*E[d][1];D[l]=p[2]+s*E[d][2]; }
      ex_rms4(A,Bq,D,O);
      for(int l=0;l<L;l++) if(O[l]<=bv && (O[l]<bv||(rnd()&1))){ bv=O[l];bp[0]=A[l];bp[1]=Bq[l];bp[2]=D[l];moved=1; } }
    if(moved){ cur=bv; p[0]=bp[0];p[1]=bp[1];p[2]=bp[2]; } }
  return cur; }
static void produce(){ double c0[3]={6.6041415527,2.0578699416,1.2874383902}, A[L],B[L],D[L],O[L];
  for(int rep=0;rep<40;rep++){
    for(int l=0;l<L;l++){ double z[3],d[3]; for(int k=0;k<3;k++) z[k]=gauss()*sqrt(2*3e-18/3/lam[k]); for(int r=0;r<3;r++){d[r]=0;for(int k=0;k<3;k++) d[r]+=V[r][k]*z[k];} A[l]=c0[0]+d[0];B[l]=c0[1]+d[1];D[l]=c0[2]+d[2]; }
    ex_rms4(A,B,D,O);
    for(int l=0;l<L;l++){ double p[3]={A[l],B[l],D[l]}; push(O[l],p);
      if(O[l]<=0.17670281118593080){ double r=climb(p,O[l],10,320,3000); push(r,p); if(r<0.17670281118593066) mine(p); } } } }
static void*worker(void*arg){ st_=(uint64_t)(intptr_t)arg*2654435761ULL+88172645463325252ULL; double p[3];
  while(now()<TEND){ if(take(p)>=0) mine(p); else produce(); } return 0; }
int main(int argc,char**argv){
  long seed=atol(argv[1]); TEND=now()+atof(argv[2]);
  { double A[L],B[L],D[L],O[L]; for(int l=0;l<L;l++){A[l]=6.6;B[l]=2.05;D[l]=1.28;} ex_rms4(A,B,D,O); }
  double k[][3]={{6.6041415339281144,2.0578699394099536,1.2874383853729821},{6.6041415309734726,2.0578699733222239,1.2874383893816637},
    {6.6041415662569145,2.0578699199668988,1.2874383895812569},{6.6041415349214212,2.0578699420395044,1.2874383884369713},{6.6041415512907315,2.0578699584574807,1.2874383904664817}};
  for(int i=0;i<5;i++){ int l=i?1:2; Pt3*q=&Q[l][nQ[l]++]; q->p[0]=k[i][0];q->p[1]=k[i][1];q->p[2]=k[i][2]; }
  best=0.17670281118593058;
  int nt=argc>3?atoi(argv[3]):(int)sysconf(_SC_NPROCESSORS_ONLN); pthread_t th[64];
  for(int i=0;i<nt;i++) pthread_create(&th[i],0,worker,(void*)(intptr_t)(seed*100+i+1));
  for(int i=0;i<nt;i++) pthread_join(th[i],0);
  printf("END found619 %d found592 %d found564 %d found536 %d found508 %d best %.18f\n",nQ[0],nQ[1],nQ[2],nQ[3],nQ[4],best);
}
