#define REPS 256
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int pc,sh; bool small;
thread_local mt19937_64 rng;
inline double un(){return generate_canonical<double,53>(rng);}
inline double gauss(){return normal_distribution<double>()(rng);}
inline double sq(double x){return x*x;}
template<typename V> string arr(const V& a) {
 ostringstream o;o<<setprecision(10)<<"[";int k=0;for(auto x:a)o<<(k++?",":"")<<x;o<<"]";return o.str();
}
string run(int);
#ifndef REPS
#define REPS 128
#endif
int main(int argc,char**argv){
 if(argc<4)return 1;
 pc=atoi(argv[1]);sh=atoi(argv[2]);small=argc>4;
 int nr=small?2:REPS;
 vector<string> rows(nr);
 string out=argv[3];int finished=0;
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<nr;i++){
  long long seed=pc*1000000000LL+sh*1000000+i;
  rng.seed(seed);
  string s=run(i);
  if(s.find(":nan")!=string::npos||s.find(":inf")!=string::npos) abort();
  #pragma omp critical
  {
   rows[i]="{\"seed\":"+to_string(seed)+","+s+"}";
   if(++finished==nr||finished%16==0){
    ofstream f(out+".tmp");f<<"{\"pc\":"<<pc<<",\"shard\":"<<sh<<",\"target\":"<<nr<<",\"replicas\":[";
    int k=0;for(auto& v:rows)if(v.size())f<<(k++?",":"")<<v;
    f<<"]}\n";f.close();if(!f||rename((out+".tmp").c_str(),out.c_str()))abort();
   }
  }
 }
}

string fatigue(int idx){
 int mat=idx%3;double W=mat?2:3,R=mat?.10:.02,S=mat?20:10,Y=mat==0?52:mat==1?172:141,Kc=mat?90.85:56.6,th=mat==0?2.73:mat==1?2.54:2.83;
 double m=mat==0?3.38:mat==1?2.6:2.2,n0=mat==0?30719:mat==1?52606:70143;
 double a0=mat?.145+.026*((idx/3)%8)/7:.5,OL=1.125+.125*((idx/24)+sh*2),UL=sh? -double(sh):R;
 if(mat)OL=1.5+.2*(idx/24);
 if(!mat&&sh)OL=vector<double>{1.125,1.5,2.,3.}[(idx/3)%4];
 if(mat&&sh)OL=2.5;
 double exponent=.5+1.75*((idx*73)%257)/256.;
 auto factor=[&](double a){return sqrt(M_PI*a/cos(M_PI*a/W));};
 auto stop=[&](double a,double s){return 2*a>=W||s/(1-2*a/W)>=Y||s*factor(a)>=Kc;};
 double crit=a0,h=.5*W;
 for(int i=0;i<50;i++){double a=.5*(crit+h);if(stop(a,S))h=a;else crit=a;}
 double C=0;int nn=10000;
 for(int j=0;j<nn;j++)C+=(crit-a0)/nn/pow(S*(1-R)*factor(a0+(crit-a0)*(j+.5)/nn)-th,m);C/=n0;
 auto life=[&](bool va){
  double a=a0,edge=0;int N=0;
  for(int it=1;it<=(small?150000:10000000);it++){
   bool spike=va&&it%2501==0;double hi=spike?OL*S:S,lo=spike?UL*S:R*S;
   if(stop(a,hi))return it;
   double k=factor(a)*hi,rp=sq(k/Y)/(2*M_PI),weight=edge>a+rp?pow(rp/(edge-a),exponent):1;
   if(spike)edge=max(edge,a+rp*exp(-max(0.,-lo)/(Y*(1-2*a/W))));
   a+=C*weight*pow(max(0.,(hi-max(0.,lo))*factor(a)-th),m);
  }return -1;
 };
 int ca=life(false);if(abs(ca-n0)>100)abort();
 ostringstream o;o<<"\"series\":"<<mat<<",\"a0\":"<<a0<<",\"OL\":"<<OL<<",\"UL\":"<<UL<<",\"wheeler\":"<<exponent<<",\"C\":"<<C<<",\"CA\":"<<ca<<",\"VA\":"<<life(true);return o.str();
}
string tube(int idx){
 double dil=sh%2?4./3.:1.,hop=sh>=2?1.:.025;
 int arms=2+idx%5;double rate=pow(10.,-3+.25*((idx/5)%20)),z=.5+3*un();
 double arm=exp(.75*z),back=arm*pow(1.+arms*z,dil)/hop;
 ostringstream o;o<<"\"arms\":"<<arms<<",\"rate\":"<<rate<<",\"arm_Z\":"<<z<<",\"dilution\":"<<dil<<",\"hop\":"<<hop<<",\"branches\":[";
 for(int ext=0;ext<2;ext++){
  // Normalized upper-convected orientation closure and a finite stretch cap.
  double xx=1./3,yy=xx,xy=0,stretch=1;
  o<<(ext?",":"")<<"[";double t=0,stop=small?.1:12/rate;int last=-1;
  while(t<stop){
   double dt=min(.01/rate,.015*arm);
   double c=ext?rate*(1.5*xx-.5):rate*xy;
   double dx=2*rate*(ext?xx:xy)-2*c*xx+(1./3-xx)/back;
   double dy=-rate*ext*yy-2*c*yy+(1./3-yy)/back;
   double dxy=rate*(ext?.5*xy:yy)-2*c*xy-xy/back;
   xx+=dt*dx;yy+=dt*dy;xy+=dt*dxy;
   stretch=clamp(stretch+dt*(stretch*c-(stretch-1)/arm),1.,double(arms));t+=dt;
   if(int(t*rate*10)>last){
    double stress=3*sq(stretch)*(ext?xx-yy:xy);
    o<<(last>=0?",":"")<<"["<<t<<","<<stress<<","<<stretch<<","<<xx<<","<<yy<<"]";last=int(t*rate*10);
   }
  }o<<"]";
 }o<<"]";return o.str();
}
string cluster(int idx){
 // One-dimensional detailed-balance chain for embryo size with reflecting origin.
 int n=small?100:800;double g=.7+.25*sh,delta=.15+un()*.3,bend=-.3+.6*un();
 auto logmfpt=[&](double surf,double drive,double curvature,double diffusion){
  double sum=0,tau=0;
  for(int i=0;i<n;i++){
   double v=surf*pow(i,2./3)+curvature*cbrt(i)-drive*i;
   sum+=exp(-v);tau+=sum*exp(v)/(diffusion*pow(i+1,2./3));
  }
  return log(tau);
 };
 ostringstream o;o<<setprecision(9)<<"\"surface\":"<<g<<",\"driving\":"<<delta<<",\"curvature\":"<<bend;
 if(pc==915){
  o<<",\"log_time\":[";
  for(int j=0;j<16;j++){double u=.1+.025*j;
   o<<(j?",":"")<<"["<<u<<","<<logmfpt(g,u,0,1)<<","<<logmfpt(g,u,bend,1)<<"]";
  }o<<"]";
 }else if(pc==1438){
  double V=pow(10.,3+idx%6),rate=0;
  o<<",\"volume\":"<<V<<",\"critical\":[";
  for(int m=0;m<3;m++){
   double hazard=0;
   for(int i=0;i<200;i++){
    double T=.4+.003*i;
    double sig=g*(1.+(m==1?.07:m==2?-.07:0));
    double lt=logmfpt(sig/T,(1-T)*delta/T,bend/T,exp(-1./(T-.3)));
    hazard+=V*.003*exp(-lt);
   }
   o<<(m?",":"")<<hazard/log(2.);
  }o<<"]";
 }else{
  double total=0;vector<double>rate;int rank=-1,fast=-1;double emin=0,peak=0;
  o<<",\"candidates\":[";
  for(int j=0;j<40;j++){
   double dg=delta*(.5+un()),dist=un(),cost=g*(.5+dist),J=exp(-logmfpt(cost,dg,bend,exp(-3*dist)));
   if(dg>emin){emin=dg;rank=j;}if(J>peak){peak=J;fast=j;}
   o<<(j?",":"")<<"["<<dg<<","<<dist<<","<<J<<"]";total+=J;
  }
  o<<"],\"lowest\":"<<rank<<",\"fastest\":"<<fast<<",\"dominant_fraction\":"<<peak/total;
 }
 return o.str();
}
string packing(int idx){
 int z=1+sh;vector<double>theta(z),hinge(z),x(z),y(z);double side=sqrt(z*1.35);
 auto init=[&](auto&v,double L){for(auto&u:v)u=L*un();};
 init(x,side);init(y,side);init(theta,2*M_PI);init(hinge,2*M_PI);
 auto energy=[&](){
  double E=0;
  for(int i=0;i<z;i++){
   E+=.2*(1-cos(3*hinge[i]));
   for(int j=0;j<z;j++)for(int k=-2;k<=2;k++)for(int l=-2;l<=2;l++){
    if(i==j&&!k&&!l)continue;
    double a=x[i]-x[j]+side*k,b=y[i]-y[j]+side*l;
    double ang=atan2(b,a),r2=a*a+b*b;
    if(r2>sq(2.*side))continue;
    double u=cos(2*(theta[i]-ang))+cos(2*(theta[j]-ang));
    double r0=.85+.055*u+.03*(cos(hinge[i])+cos(hinge[j]));
    double q=pow(r0*r0/max(1e-6,r2),3);
    E+=2*(q*q-q)*(1+.1*cos(theta[i]-theta[j]));
   }
  }return E/z;
 };
 double e=energy(),best=e;vector<double>output;
 for(int t=0;t<(small?200:25000);t++){
  int i=rng()%z;auto& v=*(array<vector<double>*,4>{&theta,&hinge,&x,&y})[rng()%4];
  double old=v[i],scale=exp(-.0003*t);
  v[i]+=scale*gauss();if(&v==&x||&v==&y)v[i]-=side*floor(v[i]/side);
  double next=energy();
  if(next-e< -scale*log(1-un()))e=next;else v[i]=old;
  if(e<best){best=e;output={};for(auto w:{theta,hinge,x,y})output.insert(output.end(),w.begin(),w.end());}
 }
 ostringstream o;o<<"\"Z\":"<<z<<",\"best\":"<<best<<",\"coordinates\":"<<arr(output);return o.str();
}
string run(int idx){
 if(pc==1116)return tube(idx);if(pc==90017)return fatigue(idx);if(pc==2637)return packing(idx);return cluster(idx);
}
