// Toy reversible gas. Units and parameters are documented in README.md.
#include <array>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <random>
using namespace std;
using V=array<double,9>;
struct State{V x{},p{};};
struct Fields{V dp{},h{};double sum=0,B=0;};
struct Gas {
    double a,T; int law;
    unsigned clear=0;
    double bath;
    Fields fields(const State& y,double u)const{
        Fields F;
        double E=bath,D=1;
        V P{};
        for(int i=0;i<9;i++){
            const double r=exp(y.x[i]);
            const bool open=clear&(1u<<i);
            E+=open?4/r:2*(r+1/r);
            P[i]=open?4/r:2*(1/r-r);
            D-=y.p[i]*y.p[i];
            // d is the energy needed to change this direction's state.
            const double d=(open?2.:-2.)*(r-1/r);
            if((!open || law!=0) && d<=bath){
                double accept=1.;
                if(d>0){
                    if(law==2)accept=pow(max(0.,1-d/bath),4./T);
                    else accept=exp(-d/T);
                }
                F.h[i]=(law==3?1:r*r)*accept;
            }
        }
        assert(D>0 && E>0);
        F.B=E/D;
        const double common=2*a*exp(-u/2)/sqrt(F.B);
        for(int i=0;i<9;i++){
            F.dp[i]=.5*(P[i]/F.B-D*y.p[i]);
            F.h[i]*=common;F.sum+=F.h[i];
        }
        return F;
    }
    void flip(const State& y,int i){
        double r=exp(y.x[i]);
        double d=(clear&(1u<<i)?2.:-2.)*(r-1/r);
        assert(d<=bath+1e-10);
        bath=max(0.,bath-d);clear^=1u<<i;
    }
};
State advance(const State& start,const State& deriv,const Fields& f,double step){
    State out;
    for(int i=0;i<9;i++){
        out.x[i]=start.x[i]+step*deriv.p[i];
        out.p[i]=start.p[i]+step*f.dp[i];
    }
    return out;
}
extern "C" void solve(int n, double a, double T, int law, double perturb, int initial,
                      double du, double end, double budget, double intervention, double *out){
    #pragma omp parallel for schedule(static)
    for(int j=0;j<n;j++){
        mt19937_64 rng(711301+j),noise(123645+j);
        uniform_real_distribution<double> uniform(0.,1.);
        exponential_distribution<double> expRV(1.);
        State y;
        Gas gas{a,T,law,(1u<<initial)-1u,budget};
        for(int i=0;i<9;i++)y.x[i]=perturb*(2*uniform(noise)-1);
        double u=0,residual=expRV(rng),last=0;
        double B0=gas.fields(y,0).B,worst=0;
        bool done=false; int kick=0; int up=0,down=0,at14=-1,doubled=0;
        while(u<end-1e-10){
            double step=min(du,end-u);
            if(u<14-1e-10) step=min(step,14-u);
            if(intervention>0 && !done){
                if(u<intervention-1e-10) step=min(step,intervention-u);
                else{
                    done=true;
                    if(__builtin_popcount(gas.clear)==3){
                        for(int i=0;i<9;i++) if(!(gas.clear&(1u<<i))){
                            double r=exp(y.x[i]);
                            if(2*(1/r-r)<=gas.bath){
                                double before=gas.fields(y,u).B;
                                gas.flip(y,i);
                                assert(abs(gas.fields(y,u).B-before)<1e-9);
                                kick=1;
                                break;
                            }
                        }
                        if(!kick) kick=-1;
                    }

                }
            }
            auto f=gas.fields(y,u);
            worst=max(worst,f.B-B0);
            // Bound the remaining integrated hazard, even on a path with
            // subsequent expansion. Integrate at least to the reporting time.
            if((intervention<=0||done) && u>=14-1e-10 && residual>2*a*(9+0.5*pow(B0,1.5))*exp(-u/2)) break;
            State mid=advance(y,y,f,step/2);
            auto fm=gas.fields(mid,u+step/2);
            if(fm.sum>0 && residual<=fm.sum*step){
                double delta=residual/fm.sum;
                // Resolve each jump inside its time step. Guard the reservoir cutoff.
                State mu=advance(y,y,f,delta/2);
                State yEvent=advance(y,mu,gas.fields(mu,u+delta/2),delta);
                auto fe=gas.fields(yEvent,u+delta);
                if(fe.sum>0){
                    double mark=uniform(rng)*fe.sum;
                    int i=0;while(i<8 && mark>=fe.h[i]){mark-=fe.h[i];i++;}
                    assert(fe.h[i]>0);
                    if(gas.clear&(1u<<i))down++;else up++;
                    gas.flip(yEvent,i);
                    assert(abs(gas.fields(yEvent,u+delta).B-fe.B)<1e-9);
                    last=u+delta;
                    residual=expRV(rng);
                    y=yEvent;u+=delta;
                }else{
                    y=advance(y,mid,fm,step);u+=step;
                    residual=expRV(rng);
                }
            }else{
                residual-=step*fm.sum;
                y=advance(y,mid,fm,step);u+=step;
            }
            if(at14<0 && u>=14-1e-10){
                at14=__builtin_popcount(gas.clear);
                for(double x:y.x)doubled+=x>log(2.);
            }
        }
        assert(at14>=0 && initial+up-down+(kick==1)==__builtin_popcount(gas.clear));
        double* r=out+j*10;
        r[0]=initial+up-down+(kick==1); r[1]=up;r[2]=down;r[3]=last;r[4]=at14;r[5]=doubled;
        r[6]=worst;r[7]=B0;r[8]=residual>2*a*(9+0.5*pow(B0,1.5))*exp(-u/2);r[9]=intervention>0?kick:u;
    }
}
