#include <random>
#include <cstdio>
int main(){
 for(int i=0;i<72;i++){
  std::mt19937_64 rng(711301+i);
  std::exponential_distribution<double> expRV(1.);
  std::uniform_real_distribution<double> uniform(0.,1.);
  for(int j=0;j<60;j++){
   double x=expRV(rng),y=uniform(rng);
   printf("%.17g %.17g\n",x,y);
  }
 }
}
