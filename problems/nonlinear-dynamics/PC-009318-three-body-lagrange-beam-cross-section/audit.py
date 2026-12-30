import verify_all as v, subprocess, tempfile
from pathlib import Path
s=v.CPP_ENGINE_AND_CHECKS
s=s[:s.index('int main()')]+ "int main(){using namespace tb;\n"+s[s.index('    struct Bench'):s.index('    bool all_bench_ok')]+r"""
auto norm=[](Vec4 z){double d=0;for(double v:z)d+=v*v;return sqrt(d);};
std::mt19937_64 rng(9318);
std::uniform_real_distribution<double> u(0,1);
std::cout<<std::setprecision(10);
benches[2].bs.push_back({0.11614648,-0.10867357,0.09420838});
benches[2].bs.push_back({-0.11614648,0.13592363,-0.04700988});
benches[4].bs.push_back({0.54681938,-0.09122037,0.30557810});
benches[5].bs.push_back({-0.90256009,0.00234284,0.01802995});
benches[6].bs.push_back({-0.22656050,-0.08495292,0.34773631});
int vox[10][12][12]={}, hyp=0;
std::vector<std::pair<Vec3,Vec4>> pool;
for(int i=0;i<9600;++i){
 double r=(i<4800?exp(log(.04)+u(rng)*log(25.)):4.5*cbrt(u(rng)));
 double a=2*PI*u(rng),z=2*u(rng)-1,b=r*sqrt(1-z*z);
 Vec3 x={b*cos(a),b*sin(a),r*z};
 auto g=integrate_orbit(x,80.,1e-10,1e-11,25000,2000.);
 if(g.outcome!=Outcome::HYPERBOLIC)continue;
 auto w=g.omega; ++hyp;pool.push_back({x,w});
 double ar=w[0]+w[3],ai=w[1]-w[2],br=w[0]-w[3],bi=w[1]+w[2];
 int j=int(5*(ar*ar+ai*ai)),k=int(6+6*atan2(ai,ar)/PI),l=int(6+6*atan2(bi,br)/PI);
 if(j>=0 && k>=0 && l>=0)vox[std::min(9,j)][std::min(11,k)][std::min(11,l)]++;
}
int count=0;for(auto &x:vox)for(auto &y:x)for(int n:y)count+=n>0;
std::cout<<"hyperbolic "<<hyp<<" occupied "<<count<<" /1440\n";
for(int id:{2,4,5,6}){
 auto B=benches[id];
 auto residual=[&](Vec4 w){for(int i=0;i<4;i++)w[i]=B.w[i]-w[i];return w;};
 std::sort(pool.begin(),pool.end(),[&](auto x,auto y){return norm(residual(x.second))<norm(residual(y.second));});
 int supplied=B.bs.size();for(int j=0;j<40;j++)B.bs.push_back(pool[j].first);
 std::vector<Vec3> found; double total=0,dev=0;int k=-1;
 for(auto x:B.bs){
  k++;
  for(int step=0;step<12;step++){
   auto j=compute_jacobian(x,1.e-6,200.,1.e-13);
   if(j.outcome!=Outcome::HYPERBOLIC || std::abs(j.detJ)<1e-8)break;
   auto r=residual(j.omega);double err=norm(r);
   if(err<2e-8){
    bool old=false;
    for(auto y:found)if(std::hypot(x[0]-y[0],x[1]-y[1],x[2]-y[2])<1.e-5)old=true;
    if(old)break;
    auto q=compute_jacobian(x,5e-7,1600.,2.e-14);
    if(q.outcome!=Outcome::HYPERBOLIC||!(norm(residual(q.omega))<1.e-5))break;
    total+=j.f_branch;dev+=std::abs(q.f_branch-j.f_branch);found.push_back(x);
    std::cout<<id<<" "<<(k<supplied?"given":"scan")<<" "<<x[0]<<" "<<x[1]<<" "<<x[2]<<" "<<j.f_branch<<" "<<q.f_branch<<" "<<err<<" "<<norm(residual(q.omega))<<"\n";
    break;
   }
   auto D=j.domega;
   Vec3 stepdir;
   for(int i=0;i<3;i++){auto A=D;A[i]=r;stepdir[i]=det4(j.omega,A[0],A[1],A[2])/j.detJ;}
   double f=.25/std::max(.25,std::hypot(stepdir[0],stepdir[1],stepdir[2]));
   for(int i=0;i<3;i++)x[i]+=f*stepdir[i];
  }
 }
 std::cout<<"detected "<<id<<" "<<found.size()<<" "<<total<<" comparison "<<dev<<std::endl;
 if(found.size()<supplied)return 2;
}
}
"""
with tempfile.TemporaryDirectory() as tmp:
 f=Path(tmp)/'beam.cpp'
 f.write_text(s)
 subprocess.run(['g++','-O3','-std=c++17',f,'-o',f.with_suffix('')],check=True)
 subprocess.run([f.with_suffix('')],check=True)
