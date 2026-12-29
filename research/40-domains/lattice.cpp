// Classical cubical nearest-neighbour field. Missing links = free boundaries.
// Strang splitting of damping, force and drift, second order in e-fold time.
#include <vector>
#include <cmath>
#include <algorithm>
extern "C" void evolve(int n,double dx,double start,double end,int steps,double mu,double r,double b,double*y,double*v){
    int size=n*n*n;
    double dt=(end-start)/steps, damp=exp(-1.5*dt);
    std::vector<int> left(size),right(size),bottom(size),top(size),front(size),back(size);
    for(int i=0;i<size;i++){
        int x=i%n,z=i/(n*n),w=(i/n)%n;
        left[i]=i-(x>0);right[i]=i+(x<n-1);
        bottom[i]=i-n*(w>0);top[i]=i+n*(w<n-1);
        front[i]=i-n*n*(z>0);back[i]=i+n*n*(z<n-1);
    }
    // Combine the two adjoining half force kicks with the intervening damping.
    for(int j=0;j<=steps;++j){
        double N=start+dt*j, scale=exp(-2*N)/(dx*dx), d=1-r*r*exp(-2*b*N);
        double decay=(j==0 ? damp : (j==steps?1:damp*damp));
        double kick=(j==0||j==steps ? .5*dt : .5*dt*(1+decay));
        for(int i=0;i<size;i++){
            double u=y[i];
            double lap=y[left[i]]+y[right[i]]+y[top[i]]+y[bottom[i]]+y[front[i]]+y[back[i]]-6*u;
            v[i]=decay*v[i]+kick*(scale*lap+mu*mu*(d-u*u)*u);
        }
        if(j<steps){ for(int i=0;i<size;i++)y[i]+=dt*v[i]; }
        else{for(int i=0;i<size;i++)v[i]*=damp;}
    }
}
