from verify_all import CPP_SOURCE as s
import subprocess,tempfile
from pathlib import Path
# Compile the patched event writers and the small-system comparison in one TU.
s=s[:s.index('int main(')].replace('6.0 * 0.25)', '6.0 * 0.0008)')
assert '6.0 * 0.0008)' in s
s+=r"""
double grow(HSBox &p,bool swap,bool local,int seed){
 int n=p.N;std::mt19937_64 g(seed);
 std::uniform_real_distribution<double> U(0,1);
 std::uniform_int_distribution<int> id(0,n-1);
 auto dist=[&](int i,int j){
   double x=wdelta(p.x[i]-p.x[j]),y=wdelta(p.y[i]-p.y[j]),z=wdelta(p.z[i]-p.z[j]);return x*x+y*y+z*z;};
 auto ok=[&](int i){for(int j=0;j<n;j++)if(j!=i && dist(i,j)<(p.r[i]+p.r[j])*(p.r[i]+p.r[j]))return false;return true;};
 double f=local?.01:1;int quiet=0;
 for(int it=1;it<2000000;it++){
   double step=.05*f*p.msig();
   for(int i=0;i<n;i++){
     auto x=p.x[i],y=p.y[i],z=p.z[i];
     p.x[i]=wpos(x+step*(2*U(g)-1));p.y[i]=wpos(y+step*(2*U(g)-1));p.z[i]=wpos(z+step*(2*U(g)-1));
     if(!ok(i)){p.x[i]=x;p.y[i]=y;p.z[i]=z;}
   }
   std::vector<double> gaps(n,10.);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
     double d=sqrt(dist(i,j))/(p.r[i]+p.r[j])-1;
     if(d < -1.e-12)throw std::runtime_error("overlap");
     gaps[i]=std::min(gaps[i],d);gaps[j]=std::min(gaps[j],d);
   }
   double lo=*std::min_element(gaps.begin(),gaps.end()),hi=*std::max_element(gaps.begin(),gaps.end());
   for(int i=0;i<n;i++)p.r[i]*=1+std::max(0.,local?gaps[i]/2:std::min(lo/10,1.e-5));
   if(swap)for(int i=0;i<n;i++){
      int a=id(g),b=id(g);std::swap(p.r[a],p.r[b]);
      if(!ok(a)||!ok(b))std::swap(p.r[a],p.r[b]);
   }
   if(lo<1.e-10){if(++quiet>=100){f*=.75;quiet=0;}}else quiet=0;
   if((!local && f<2.e-9)||(local && hi<1.e-13)){
      std::cout<<"cycles "<<it<<" maxgap "<<hi<<" phi "<<p.phi()<<std::endl;return p.phi();
   }
 }
 throw std::runtime_error("step limit");
}
void dump(HSBox &p,const char* name,double D, int seed){
 std::cout<<"sample "<<name<<" "<<D<<" "<<seed<<"\n";
 for(int i=0;i<p.N;i++)std::cout<<std::setprecision(17)<<"particle "<<p.x[i]<<" "<<p.y[i]<<" "<<p.z[i]<<" "<<p.r[i]<<"\n";
}
int main(){
 AQSShearResult s{}; s.gamma_nl10=.03; s.gamma_y=.03;
 write_aqs_sh_json(std::cout,s);std::cout<<"\n";
 s.gamma_y_observed=true;s.gamma_nl10_observed=true;
 write_aqs_sh_json(std::cout,s);std::cout<<"\n";
 for(double d:{.35,.5})for(int seed:{7,41}){
    auto p=init_hs(48,d,seed);auto q=p;
    std::cout<<std::setprecision(10)<<d<<" "<<seed<<" initial "<<p.phi()<<"\n";
    auto b=grow(p,false,false,seed+1);
    auto c=grow(q,true,false,seed+1);
    dump(p,"plain",d,seed);dump(q,"swap",d,seed);
    auto e=grow(q,true,true,seed+2);
    dump(q,"aug",d,seed);
    std::cout<<"D seed plain swap augmented fractional-change "<<d<<" "<<seed<<" "<<b<<" "<<c<<" "<<e<<" "<<e/b-1<<std::endl;
 }
}
"""
with tempfile.TemporaryDirectory() as tmp:
 f=Path(tmp)/"main.cpp"
 f.write_text(s)
 subprocess.run(["g++","-std=c++17","-O3",f,"-o",f.with_suffix("")],check=True)
 import numpy as np
 for line in subprocess.check_output([f.with_suffix("")],text=True).splitlines():
    if line.startswith("sample"):
        print(line);A=[]
    elif line.startswith("particle"):
        A.append(list(map(float,line.split()[1:])))
        if len(A)!=48:continue
        P=np.array(A)
        i,j=np.triu_indices(len(P),1)
        dx=P[i,:3]-P[j,:3];dx-=np.rint(dx)
        d=np.linalg.norm(dx,axis=1)
        gap=d/(P[i,3]+P[j,3])-1
        assert gap.min()>-1.e-11
        for tol in (1.e-8,1.e-6):
            ix=np.where(gap<=tol)[0]
            C=np.zeros((len(ix),len(P),3))
            D=dx[ix]/d[ix,None]
            C[np.arange(len(ix)),i[ix]]=D
            C[np.arange(len(ix)),j[ix]]=-D
            U,z,V=np.linalg.svd(C.reshape(len(ix),-1),full_matrices=True)
            rank=(z>1.e-8).sum()
            L=U[:,rank:]
            affine=np.column_stack([d[ix]/3,d[ix]*D[:,0]*D[:,1]])
            proj=np.sum((L.T@affine)**2,axis=0)/np.sum(affine**2,axis=0)
            print("tol, contacts, self stresses, fraction B xy",tol,len(ix),L.shape[1],proj)
    else:print(line)
