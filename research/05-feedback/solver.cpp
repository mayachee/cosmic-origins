// Numerical kernel. Each row is a nine-axis history. See README.md for definitions.
#include <algorithm>
#include <cmath>
#include <cassert>
using namespace std;
constexpr int N=9;
struct Step { double f[N],r[N],xmax; };
static inline void fields(const double* x,const double* p,const bool* open,const double* b,
                          double a,double sigma,int mode,double u,Step& out){
    double E=0,D=1,P[N],beta[N],normal=1.;
    out.xmax=0;
    for(int j=0;j<N;j++){
        D-=p[j]*p[j];
        P[j]=open[j]?4.*exp(-x[j]):0;
        E+=open[j]?P[j]:4.;
        out.xmax=max(out.xmax,x[j]);
        beta[j]=0;
        if(mode && x[j]>0.){
            double v=expm1(2*x[j])/(sigma*sigma);
            beta[j]=v;
            if(mode==1){
                double s=sqrt(v);
                normal*=s/(.88622692545275801365*erf(s));
            }
        }
    }
    assert(D>0 && E>0);
    double base=2*a*exp(-u*.5)*sqrt(D/E);
    for(int i=0;i<N;i++){
        out.f[i]=.5*D*(P[i]/E-p[i]);
        out.r[i]=0.;
        if(!open[i]){
            double e=0;
            if(mode)for(int j=0;j<N;j++)e+=beta[j]*b[N*i+j];
            out.r[i]=base*normal*exp(-e);
        }
    }
}
extern "C" void solve(int n,const double* threshold,const double* offset,int blocks,double refresh,
                      double a,double sigma,int mode,double step,double end,double* result){
    const int steps=lround(end/step);
    const int epoch=max(1,(int)lround(refresh/step));
    #pragma omp parallel for schedule(static)
    for(int h=0;h<n;h++){
        double x[N]={},p[N]={},z[N]={},midx[N],midp[N];
        bool open[N]={},midopen[N];
        const double* target=threshold+h*N;
        double* out=result+h*10;
        int count=0;
        for(int t=0;t<steps;t++){
            const double* b=offset+((long)h*blocks+min(blocks-1,t/epoch))*N*N;
            Step s,m;
            fields(x,p,open,b,a,sigma,mode,t*step,s);
            for(int j=0;j<N;j++){
                midopen[j]=open[j]||z[j]+.5*step*s.r[j]>=target[j];
                midx[j]=x[j]+.5*step*p[j];
            }
            Step first=s;
            if(!equal(open,open+N,midopen))fields(x,p,midopen,b,a,sigma,mode,t*step,first);
            for(int j=0;j<N;j++)midp[j]=p[j]+.5*step*first.f[j];
            fields(midx,midp,midopen,b,a,sigma,mode,(t+.5)*step,m);
            // Pending radii stay at unit size. Midstep activation changes pressure,
            // but neither energy nor the current volume at the instant of a jump.
            for(int j=0;j<N;j++){
                x[j]+=step*midp[j]; p[j]+=step*m.f[j];
                if(!open[j]){
                    double inc=step*m.r[j];
                    bool go=midopen[j]||z[j]+inc>=target[j];
                    if(go){
                        open[j]=true;
                        count++;
                        if(count==4){
                            out[2]=exp(m.xmax);
                            out[3]=(t+.5)*step;
                            int n2=0,n1=0;double third[9];
                            for(int k=0;k<N;k++){
                                third[k]=midx[k];
                                n2+=midx[k]>=log(2.);
                                n1+=midx[k]>=log(1.1);
                            }
                            sort(third,third+9);
                            out[4]=exp(third[6]);out[5]=n2;out[6]=n1;
                        }
                    }
                    z[j]+=inc;
                }
            }
        }
        out[0]=count;
        for(int j=0;j<N;j++){out[1]+=x[j]>log(2.);out[7]=max(out[7],exp(x[j]));}
    }
}
