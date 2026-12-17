// Hard squares at -1. Projected commutator in signed-transpose sectors.
// Use the canonical replacement rule from Zhang & Cui, issue #2211.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <string>
#include <vector>
using namespace std;
using V = vector<pair<int,int>>;
const int P=1000003;
int mod(long long a){a%=P;return int(a<0?a+P:a);}
int powm(int a,int b){int t=1;for(;b;b>>=1,a=mod(1LL*a*a))if(b&1)t=mod(1LL*t*a);return t;}
int flip(int a){return ((a&0x55555555)<<1)|((a&0xaaaaaaaa)>>1);}
int signop(int a){return __builtin_popcount((unsigned)a)%2?-1:1;}
string str(int x){string s;for(;x;x>>=2)s+="IUDX"[x&3];return s;}
int N,epsilon_;
vector<int> words;
void gen(int i,int prev,int a){
    if(i&&prev&&a<=flip(a)&&(a!=flip(a)||epsilon_==1))words.push_back(a);
    if(i==N)return;
    for(int d=!i;d<4;d++)if(!(prev&d))gen(i+1,d,a|(d<<(2*i)));
}
map<int,V> rows;
void expand(int left,int w,int prev,int out,int k,int scale,int col){
    if(!left&&!w){
        if(!out)return;
        out>>=(__builtin_ctz(out)&~1);
        int y=flip(out);
        if(y==out&&epsilon_==1)return;
        if(y<out){out=y;scale*=-epsilon_*signop(out);}
        V &v=rows[out];
        if(!v.empty()&&v.back().first==col){v.back().second+=scale;if(!v.back().second)v.pop_back();}
        else v.emplace_back(col,scale);
        return;
    }
    int a=w&3, right=(w>>2)&3;
    auto next=[&](int b,int c){
        if(!(prev&b))expand(a,w>>2,b,out|(b<<(2*k)),k+1,scale*c,col);
    };
    if(a==1) next(1,1);
    if(a==3){next(3,1);next(1,1);}
    if(a==2){next(2,1);next(0,1);next(1,-1);next(3,-2);}
    if(!a){next(0,1);if((left|right)&2){next(1,-1);next(3,-1);}}
}
int main(int argc,char**argv){
    N=atoi(argv[1]);epsilon_=atoi(argv[2]);
    if(N<1||N>13||abs(epsilon_)!=1)return 1;
    gen(0,0,0);sort(words.begin(),words.end());
    int n=(int)words.size();
    for(int i=0;i<n;i++){
        int a=words[i],b=flip(a);
        expand(0,a<<2,0,0,0,1,i);
        if(a!=b)expand(0,b<<2,0,0,0,epsilon_*signop(a),i);
    }
    vector<V> todo,basis(n);long long count=0;int rank=0;
    for(auto &r:rows)if(!r.second.empty()){
        count+=r.second.size();todo.emplace_back(move(r.second));
    }
    rows.clear();
    cerr<<"r="<<N<<" eps="<<epsilon_<<" cols="<<n<<" rows="<<todo.size()<<" terms="<<count<<endl;
    sort(todo.begin(),todo.end(),[](const V&a,const V&b){return a.size()<b.size();});
    V tmp;
    for(auto &a:todo){
        while(!a.empty()){
            auto [u,c]=a.back();
            V &b=basis[u];
            if(b.empty()){
                int d=powm(mod(c),P-2);
                for(auto &v:a)v.second=mod(1LL*d*v.second);
                b=move(a);
                rank++;break;
            }
            tmp.clear();
            size_t i=0,j=0;
            while(i<a.size()||j<b.size()){
                int x=(i==a.size()?n:a[i].first),y=(j==b.size()?n:b[j].first);
                long long t=0;
                if(x<=y)t+=a[i++].second;
                if(y<=x)t-=1LL*c*b[j++].second;
                int f=mod(t);if(f)tmp.emplace_back(min(x,y),f);
            }
            tmp.swap(a);
        }
        V().swap(a);
    }
    cerr<<"rank="<<rank<<" nullity="<<n-rank<<endl;
    for(int j=0;j<n;j++)if(basis[j].empty()){
        vector<int>x(n,0);x[j]=1;
        for(int i=j+1;i<n;i++){
            long long t=0; for(auto [v,c]:basis[i])t-=1LL*c*x[v];x[i]=mod(t);
        }
        ofstream f("sol"+to_string(N)+"_"+to_string(epsilon_)+"_"+to_string(j)+".txt");
        int mx=0,nnz=0,len=0;
        for(int i=0;i<n;i++)if(x[i]){
            int u=words[i],v=flip(u),c=x[i];if(c>P/2)c-=P;
            mx=max(mx,abs(c));len=max(len,(int)str(u).size());nnz++;
            f<<str(u)<<" "<<c<<"\n";if(u!=v)f<<str(v)<<" "<<epsilon_*signop(u)*c<<"\n";
        }
        cerr<<"free="<<str(words[j])<<" max="<<mx<<" length="<<len<<" reps="<<nnz<<endl;
    }
}

