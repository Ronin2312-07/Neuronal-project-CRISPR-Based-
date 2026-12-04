#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
constexpr double dt=.001;
double sig(double x){return 1/(1+exp(-x));}
double ratio(double x){return abs(x)<1e-8?10:x/(-expm1(-x/10));}
// Population Markov transitions, each channel moves at most once per timestep.
template<size_t N> void advance(array<int,N>& pop, int gates, double alpha, double beta, double ah, double bh, mt19937& rng){
 auto old=pop; constexpr bool sodium=N==8; int width=gates+1;
 for(int i=0;i<int(N);++i){
  int k=i%width; int remaining=old[i]; double mass=1;
  auto move=[&](int target,double rate){ if(!remaining||rate<=0)return; double p=rate*dt; int count=binomial_distribution<int>(remaining,p/mass)(rng); remaining-=count; mass-=p; pop[i]-=count; pop[target]+=count;};
  if(k<gates)move(i+1,(gates-k)*alpha);
  if(k>0)move(i-1,k*beta);
  if(sodium){if(i<width)move(i+width,bh);else move(i-width,ah);}
 }
}
int main(int argc,char**argv){
 if(argc<7){cerr<<"Usage: model gCa gSK calcium_gain calcium_decay output.csv seed [duration_ms]\n";return 2;}
 double gca=atof(argv[1]), gsk=atof(argv[2]), gain=atof(argv[3]), decay=atof(argv[4]); string name=argv[5]; int seed=atoi(argv[6]); double duration=argc>7?atof(argv[7]):12000;
 mt19937 rng(seed); array<int,8> na{}; array<int,5> k{}; na[0]=12000;k[0]=6000;
 double v=-60,a=0,b=1,l=0,c=.1; vector<double> spikes; ofstream out(name); out<<"time_ms,voltage_mv,calcium_uM,ca_current,sk_current,sodium_available\n";
 for(int i=0;i<int(duration/dt);++i){
  double t=i*dt, am=.1*ratio(v+29.7),bm=4*exp(-(v+54.7)/18),ah=.07*exp(-(v+48)/20),bh=sig((v+18)/10),an=.01*ratio(v+45.7),bn=.125*exp(-(v+54.7)/80);
  double ca=gca*l*(v-50), sk=gsk*pow(c,4)/(pow(c,4)+pow(.2,4))*(v+75);
  if(i%100==0)out<<t<<','<<v<<','<<c<<','<<ca<<','<<sk<<','<<double(na[0]+na[1]+na[2]+na[3])/12000<<'\n';
  double next=v-dt*(14.4*na[3]/12000*(v-55)+1.2*k[4]/6000*(v+72)+4*pow(a,4)*b*(v+75)+ca+sk+.3*(v+45));
  if(t>=2000&&v<0&&next>=0)spikes.push_back(t);
  a+=dt*(sig((v-18)/15)-a)/10; b+=dt*(sig(-(v+43)/20)-b)/(2*exp(-pow(v+50,2)/50)+1.1); l+=dt*(sig((v+55)/5)-l)/(18*exp(-pow(v+45,2)/625)+1.5); c+=dt*(-gain*ca-decay*c);
  advance(na,3,am,bm,ah,bh,rng); advance(k,4,an,bn,0,0,rng); v=next;
  if(!isfinite(v)||abs(v)>200){cerr<<"unstable\n";return 1;}
 }
 cout<<name<<","<<spikes.size()/((duration-2000)/1000)<<","; double mean=0,ss=0;for(size_t j=1;j<spikes.size();j++)mean+=spikes[j]-spikes[j-1]; if(spikes.size()>2){mean/=spikes.size()-1;for(size_t j=1;j<spikes.size();j++)ss+=pow(spikes[j]-spikes[j-1]-mean,2);cout<<sqrt(ss/(spikes.size()-1))/mean;}else cout<<"nan";cout<<'\n';
 ofstream events(name+".spikes"); for(double t:spikes)events<<t<<'\n';
}
