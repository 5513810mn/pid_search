#include <math.h>
/* gain-independent delay lookup tables, then 4 lanes in lockstep (bit-identical to ex.h) */
#define L 32
static int q_type[500][4], q_k[500][4]; static double q_w[500][4], q_T[500][4];
static int q_ready=0;
static void q_init(void){
  if(q_ready) return; q_ready=1;
  const double dt=0.01, delay=0.1;
  double ht[512]; int st=0,n=1; ht[0]=0.0;
  for(int e=0;e<500;e++){
    double Tn=(double)e*dt;
    for(int stg=0;stg<4;stg++){
      double T = stg==0?Tn : (stg==3? Tn+dt : Tn+dt/2);
      q_T[e][stg]=T; double t=T-delay;
      int ty,k=0; double w=0;
      double m=fabs(t); if(m<1) m=1;
      double r0=ht[st];
      if(t < r0-1e-9*m){ ty=0; }
      else if(t<=r0){ ty=1; k=st; }
      else if(t>=ht[n-1]){ ty=2; k=n-1; }
      else { ty=2; k=n-1; for(int j=st+1;j<n;j++){ double r=ht[j]; if(r>=t){ double a=ht[j-1]; w=(r==a)?0.0:(t-a)/(r-a); ty=3; k=j; break; } } }
      q_type[e][stg]=ty; q_k[e][stg]=k; q_w[e][stg]=w;
    }
    double a=(double)(e+1)*dt; ht[n]=a; n++;
    while(n-st>2 && ht[st+1] <= a-delay) st++;
  }
}
static void ex_rms4(const double*Kp,const double*Ki,const double*Kd,double*out){
  q_init();
  const double dt=0.01, N=100.0;
  double s[4][L]; double hv[512][L]; double acc[L], KdN[L];
  for(int j=0;j<4;j++)for(int l=0;l<L;l++) s[j][l]=0.0;
  for(int l=0;l<L;l++){ hv[0][l]=0.0; acc[l]=1.0; KdN[l]=Kd[l]*N; }
  int n=1;
  for(int e=0;e<500;e++){
    double k[4][4][L]; double w[4][L];
    for(int stg=0;stg<4;stg++){
      double T=q_T[e][stg]; int ty=q_type[e][stg], kk=q_k[e][stg]; double ww=q_w[e][stg];
      double x[4][L];
      if(stg==0){ for(int j=0;j<4;j++)for(int l=0;l<L;l++) x[j][l]=s[j][l]; }
      else { double c=(stg==3)?dt:dt/2; for(int j=0;j<4;j++)for(int l=0;l<L;l++){ w[j][l]=s[j][l]+c*k[stg-1][j][l]; x[j][l]=w[j][l]; } }
      double dist=(T<2.5)?0.0:-1.0;
      for(int l=0;l<L;l++){
        double dl;
        if(ty==0) dl=0.0; else if(ty==3){ double o=hv[kk-1][l], i=hv[kk][l]; dl=o+ww*(i-o); } else dl=hv[kk][l];
        double err=(0.0+1.0*1.0)+(-1.0*dl);
        double u=(Kp[l]*err+Ki[l]*x[0][l])+KdN[l]*(err-x[1][l]);
        double sat=u; if(sat<-6.0) sat=-6.0; if(sat>6.0) sat=6.0;
        double plus=(0.0+1.0*sat)+1.0*dist;
        k[stg][0][l]=err; k[stg][1][l]=N*(err-x[1][l]); k[stg][2][l]=x[3][l];
        double o2=plus; o2-=0.0*x[2][l]; o2-=4.0*x[3][l]; k[stg][3][l]=o2;
      }
    }
    for(int j=0;j<4;j++)for(int l=0;l<L;l++) s[j][l]=s[j][l]+dt/6*(k[0][j][l]+2*k[1][j][l]+2*k[2][j][l]+k[3][j][l]);
    for(int l=0;l<L;l++){ double y=(0.0*0.0+8.0*s[2][l])+0.0*s[3][l]; double ee=y-1.0; acc[l]+=ee*ee; hv[n][l]=y; }
    n++;
  }
  for(int l=0;l<L;l++) out[l]=sqrt(acc[l]/501.0);
}
