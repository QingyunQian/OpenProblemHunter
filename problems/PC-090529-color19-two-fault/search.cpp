#include<bits/stdc++.h>
using namespace std;
struct G{int x,y;};
G g[100]; int init[2][29],prep[29],wt[2][1024];
int n=72;
int score(int stop=100000){
 int err=0;
 for(int t:{1,0}){
  int ss[29];memcpy(ss,init[t],sizeof ss);
  int old[64][300],tot[64]={};
  for(int i=n-1;i>=0;i--){
   int a=g[i].x,b=g[i].y;if(t)swap(a,b);
   int u=ss[a],v=ss[b];ss[a]^=ss[b];
   for(int z:{u,v,u^v}){
    int y=z>>10,x=z&1023;if(!y){if(wt[t][x]>1)err+=8;continue;}
    for(int j=0;j<tot[y];j++) if(wt[t][x^old[y][j]]>2)err++;
    if(err>=stop)return err;
   }
   for(int z:{u,v,u^v})if(z>>10)old[z>>10][tot[z>>10]++]=z&1023;
  }
  for(int i=0;i<29;i++)if(prep[i]==1-t &&ss[i])return 999999;
 }
 return err;
}
int main(){
 for(int t:{0,1}){
  for(auto &s:init[t])cin>>s;
  fill_n(wt[t],1024,9);
  for(int i=0;i<19;i++)for(int j=0;j<i;j++)wt[t][init[t][i]^init[t][j]]=2;
  for(int i=0;i<19;i++)wt[t][init[t][i]]=1;
  wt[t][0]=0;
 }
 for(int &i:prep)cin>>i;
 for(int i=0;i<n;i++)cin>>g[i].x>>g[i].y;
 cerr<<"base "<<score()<<endl;
 mt19937 rng(251);
 
 vector<G> orig(g,g+n);
 int best=999999;
 for(int k=0;k<1400;k++){
    vector<G> b=orig;
    int j=rng()%3;
    int zz=j==0?21:j==1?25:27;
    int xx=j==0?22:j==1?26:28;
    int cc=rng()%3+19;if(cc==21)cc=23;
    b.erase(remove_if(b.begin(),b.end(),[&](G v){return v.x==xx;}),b.end());
    if(rng()%2){
     int l=0;while(b[l].y!=zz)l++;
     b.insert(b.begin()+l+1,{cc,zz});
    }
    n=b.size();copy(b.begin(),b.end(),g);
    int cur=score();
    for(int rep=0;rep<4500;rep++){
     int i=25+rng()%(n-25),j=25+rng()%(n-25);
     if(rng()%3==0)j=i+1;
     if(i==j||j>=n)continue;
     bool shift=rng()%2;
     if(i>j)swap(i,j);
     if(shift)rotate(g+i,g+i+1,g+j+1);
     else swap(g[i],g[j]);
     int err=score(cur+35);
     double temp=4.0*pow(.02,double(rep)/4500.);
     if(err<=cur||double(rng())/rng.max()<exp((cur-err)/temp)){
        cur=err;
        if(cur<best){best=cur;cerr<<"k="<<k<<" rep="<<rep<<" n="<<n<<" err="<<err<<endl;
          ofstream f("529best");for(int ii=0;ii<n;ii++)f<<g[ii].x<<" "<<g[ii].y<<endl;
          if(!cur)return 0;}
     }else if(shift)rotate(g+i,g+j,g+j+1);
     else swap(g[i],g[j]);
    }
 }
}
