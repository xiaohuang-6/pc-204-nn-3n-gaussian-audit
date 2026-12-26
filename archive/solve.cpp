#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
constexpr double pi=M_PI;
double sq(double x){return x*x;}

int main(int argc,char**argv){
 int id=atoi(argv[1]),t=atoi(argv[2]);bool test=argc>4;
 int n=test?8:8192;vector<string> rows(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++){
  mt19937_64 gen(((uint64_t)id<<32)+((uint64_t)t<<24)+i);
  uniform_real_distribution<double> uni; normal_distribution<double> norm;
  auto U=[&](){return uni(gen);};auto G=[&](){return norm(gen);};
  ostringstream s;s<<setprecision(11)<<'[';int col=0;
  auto put=[&](double a){if(col++)s<<',';s<<a;};

 int masses[]={48,76,100,130,136};int A=id==14830?masses[i%5]:id==13862?76:id==3730?4:3;
 double b=(1.2+1.1*U())*pow(A/76.,.08),r0=.3+.16*t,c=U(),p=0,q=0,z=0,h=0,d=0,n=0;
 int N=test?512:65536;
 for(int j=0;j<N;j++){double r=12.*(j+.5)/N,w=r*r*exp(-sq(r/b)),f=sq(1-c*exp(-sq(r/.85))*(1-.4*r*r)),k=exp(-sq(r/r0))/(pow(pi,1.5)*pow(r0,3));
 double l=exp(-.06*r)/r;
 if(id==3730){double x=r*(.6+2*c),u=x<1e-3?1-x*x/10:3*(sin(x)-x*cos(x))/(x*x*x);f=1-.25*sq(u);l=k;}
 if(id==204||id==5311){f=exp(sq(r/b)-sq(r/(b*(1+.06*c))));l=k;}
 n+=w;d+=w*f;p+=w*l;q+=w*f*l;z+=w*f*k;h+=w*k;}
 p/=n;q/=d;z/=d;h/=n;double D=z/h;
 if(id==204||id==5311){z=q*q;D=3*(q-p)+z;}
 if(id==3730){double rho=2*pow(.6+2*c,3)/(3*pi*pi);p=rho*q;z=rho*p;D=rho*z;}
 for(double v:{double(A),b,r0,c,p,q,z,D})put(v);
  rows[i]=s.str()+"]";
 }
 ofstream f(argv[3]);f<<R"({"pc":)"<<id<<R"(,"task":)"<<t<<R"(,"columns":["A","width","range","nuisance","pair_value","corrected_value","short_value","diagnostic"],"rows":[)";
 for(int i=0;i<n;i++)f<<(i?",":"")<<rows[i];f<<"]}\n";
}
