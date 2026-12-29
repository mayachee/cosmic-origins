#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <cstdio>
#include <cstdlib>
#include <cassert>
using namespace std;
using A=array<double,9>;
struct State{A x{},h{}; double hazard=0;};
struct Eval{State d; A rate{},cost{}; double err;};
struct Gas{
 double k,g,T,q=0; unsigned bits=0;
 double h0;
 Eval operator()(const State& y,double s) const{
  Eval f{};
  A m{},u{},r{};
  double v=0,p2=0,theta=0,hh=0;
  for(int i=0;i<9;i++){
   double R=exp(y.x[i]),b=1/R;
   v+=y.x[i];theta+=y.h[i];hh+=y.h[i]*y.h[i];
   u[i]=k*k/9*b*b;p2+=u[i];
   m[i]=(R-b)*(R-b);r[i]=R*R-b*b;
  }
  double inv=0,p=sqrt(p2),E=q,P=0;
  for(int i=0;i<9;i++){
   bool free=bits>>i&1;
   double gap=sqrt(p2+m[i]),e=free?p:gap;
   f.cost[i]=(free?1:-1)*(gap-p);
   inv+=1/e;E+=e;r[i]=free?0:r[i]/e;P+=p2/e-r[i];
  }
  double z=exp(s)/h0,l=z*exp(-v),b=z*l;
  f.err=abs((theta*theta-hh)/(2*b*E)-1);
  for(int i=0;i<9;i++){
   double cost=f.cost[i];
   f.d.x[i]=y.h[i]; f.d.h[i]=(1-theta)*y.h[i]+b*(u[i]*inv-r[i]+(E-P)/8);
   f.rate[i]=cost<=0?g*l:(cost<=q&&T>0?g*l*exp(-cost/T):0);
   f.d.hazard+=g*l;
  }
  return f;
 }
};
State step(State y,const State& d,double a){
 for(int i=0;i<9;i++){y.x[i]+=a*d.x[i];y.h[i]+=a*d.h[i];}
 y.hazard+=a*d.hazard;
 return y;
}
State rk(const Gas& G,const State& y,double s,double a){
 auto k1=G(y,s).d;
 auto k2=G(step(y,k1,a/2),s+a/2).d;
 auto k3=G(step(y,k2,a/2),s+a/2).d;
 auto k4=G(step(y,k3,a),s+a).d;
 return step(step(step(step(y,k1,a/6),k2,a/3),k3,a/3),k4,a/6);
}
int count(A a,double threshold){return count_if(a.begin(),a.end(),[&](double x){return x>=log(threshold);});}
// Evaluate collision geometry only at a proposal. Average over a fresh
// uniform impact parameter per transverse axis. The incoming rate already
// includes volume dilution, so these are additional suppression tests.
double collision(const State& y,int i,int law,double width,mt19937_64& geo){
 if(!law)return 1;
 array<double,8> trans{};
 int n=0;
 for(int j=0;j<9;j++)if(i!=j)trans[n++]=exp(y.x[j]);
 if(law==1)shuffle(trans.begin(),trans.end(),geo);
 else sort(trans.begin(),trans.end());
 if(law==3)return trans[5]>=2?0:1;
 double v=1;
 for(int a=0;a<6;a++){
  double u=(trans[a]-1)/width;
  if(u>1.e-7)v*=sqrt(acos(-1.0))*erf(u)/(2*u);
 }
 return v;
}
int main(int argc,char**argv){
 // runs, momentum, strength, steps per log unit, T, seed offset, trace
 int last=atoi(argv[8]),law=atoi(argv[9]); double width=atof(argv[10]);
 int n=atoi(argv[1]),res=atoi(argv[4]),base=atoi(argv[6]),trace=atoi(argv[7]);
 double k=atof(argv[2]),g=atof(argv[3]),T=atof(argv[5]);
 if(trace)puts("s,winding_mask,Q,hazard,err,R1,R2,R3,R4,R5,R6,R7,R8,R9");
 else puts("id,free,reforms,events,err,above3,above5,above10,early,large,small,loose,strict,identity,largest,smallest,mid3,mid4,proposals,Q,free_mask,four_time,four_Rmax,four_Rthird");
 #pragma omp parallel for schedule(dynamic,16)
 for(int j=0;j<n;j++){
  mt19937_64 geo(2590321+base+j),rng(base+j);exponential_distribution<double> expRV(1);
  uniform_real_distribution<double> uni(0,1);
  double target=expRV(rng),s=0,err=0;
  Gas G{k,g,T,0,0,sqrt(k)/2};
  State y; y.h.fill(1);
  int events=0,reforms=0,proposals=0;double four=-1,rmax=0,rthird=0;
  A low,high,early,tmp;
  low.fill(1e20);high.fill(-1e20);early=low;
  for(int t=0;t<=last*res;t++){
   double goal=double(t)/res;
   while(s<goal-1.e-12){
    State z=rk(G,y,s,goal-s);
    if(z.hazard<target){s=goal;y=z;break;}
    double a=0,b=goal-s;
    for(int rep=0;rep<23;rep++){
     double mid=(a+b)/2;
     if(rk(G,y,s,mid).hazard>=target)b=mid;else a=mid;
    }
    y=rk(G,y,s,b);s+=b;
    auto F=G(y,s);double mark=uni(rng)*F.d.hazard;
    assert(F.d.hazard>0);
    int i=min(8,int(mark/F.d.hazard*9));
    proposals++; double keep=collision(y,i,law,width,geo);
    if(uni(rng)*F.d.hazard/9<F.rate[i]*keep){
    G.q-=F.cost[i];assert(G.q>=-1e-12);
    reforms+=G.bits>>i&1; G.bits^=1<<i;events++;
    if(four<0 && __builtin_popcount(G.bits)==4){
     four=s; tmp=y.x;sort(tmp.begin(),tmp.end());
     rmax=exp(tmp[8]);rthird=exp(tmp[6]);
    }
    }
    y.hazard=0;target=expRV(rng);
   }
   auto F=G(y,s);
   err=max(err,F.err);
   assert(isfinite(F.err));
   if(t>=(last-4)*res)for(int i=0;i<9;i++){
    if(t<=(last-2)*res)early[i]=min(early[i],y.x[i]);
    if(t>=(last-2)*res){low[i]=min(low[i],y.x[i]);high[i]=max(high[i],y.x[i]);}
   }
   if(trace){
    printf("%.12g,%u,%.12g,%.12g,%.12g",s,511-G.bits,G.q,y.hazard,F.err);
    for(double x:y.x)printf(",%.12g",exp(x));
    puts("");
   }
  }
  auto compact=[&](double lim){int m=0;for(int i=0;i<9;i++)m+=high[i]<=log(lim)&&low[i]>=-log(lim);return m;};
  int mask=0;for(int i=0;i<9;i++)if(low[i]>=log(5.))mask|=1<<i;
  tmp=y.x;sort(tmp.begin(),tmp.end());
  if(!trace)printf("%d,%d,%d,%d,%.9g,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.8g,%.8g,%.8g,%.8g,%d,%.12g,%u,%.10g,%.10g,%.10g\n",base+j,__builtin_popcount(G.bits),reforms,events,err,count(y.x,3),count(y.x,5),count(y.x,10),count(early,5),count(low,5),compact(2),compact(2.5),compact(1.5),mask,exp(tmp[8]),exp(tmp[0]),exp(tmp[6]),exp(tmp[5]),proposals,G.q,G.bits,four,rmax,rthird);
 }
}
