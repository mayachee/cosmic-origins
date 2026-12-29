// Integrate four inverse squared radii, four sphere rates, and a circle rate.
// Separate formulation from the adaptive log-radius solver in cap.py.
#include <array>
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <vector>
using namespace std;
using State=array<double,9>;
constexpr double lam=.775;
constexpr double a[4]={4./9,16./9,4.,64./9};
State rhs(const State& y){
 double L=lam, theta=y[8];
 for(int i=0;i<4;i++){theta+=2*y[i+4]; L-=a[i]*y[i]*y[i];}
 L/=4; State d;
 for(int i=0;i<4;i++){d[i]=-2*y[i]*y[i+4]; d[i+4]=L+2*a[i]*y[i]*y[i]-y[i]-theta*y[i+4];}
 d[8]=L-theta*y[8]; return d;
}
State add(State y,const State& d,double s){
 for(int i=0;i<9;i++) y[i]+=d[i]*s;
 return y;
}
State step(State y,double dt){
 auto r=rhs(y),s=rhs(add(y,r,dt*.5)),t=rhs(add(y,s,dt*.5)),u=rhs(add(y,t,dt));
 for(int i=0;i<9;i++)y[i]+=dt*(r[i]+2*s[i]+2*t[i]+u[i])/6;
 return y;
}
int main(int argc,char**argv){
 assert(argc==2);
 int res=atoi(argv[1]);
 int n;
 assert(scanf("%d",&n)==1);
 vector<State> all(n);
 for(auto& y:all)for(auto& v:y)assert(scanf("%lf",&v)==1);
 State goal;
 for(auto& v:goal)assert(scanf("%lf",&v)==1);
 puts("id,class,time,peak_error,fixed_point_error");
 #pragma omp parallel for schedule(dynamic,16)
 for(int j=0;j<n;j++){
  State y=all[j];double err=0,diff=0;
  int tick;
  for(tick=0;tick<=420*res;tick++){
   double theta=y[8],c=-lam-y[8]*y[8]/2;
   for(int i=0;i<4;i++){
    theta+=2*y[4+i];c+=y[i]-a[i]*y[i]*y[i]-y[4+i]*y[4+i];
   }
   assert(isfinite(c));
   err=max(err,abs(c+theta*theta/2));
   if(theta<=-2 || tick==420*res)break;
   y=step(y,1./res);
  }
  for(int i=0;i<9;i++)diff=max(diff,abs(y[i]-goal[i]));
  int outcome=tick<420*res?-1:(diff<1e-6?3:0);
  printf("%d,%d,%.12g,%.12g,%.12g\n",j,outcome,double(tick)/res,err,diff);
 }
}
