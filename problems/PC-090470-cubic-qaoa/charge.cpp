#define SKIP_TABLE
#include "table.cpp"
#include <map>
#include <string>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <iomanip>
using Row=map<string,int>;
map<Row,pair<double,int>> rows;
map<string,Row> sums;
inline void row(Row r,double b,int lineno){
    for(auto i=r.begin();i!=r.end();)if(!i->second)i=r.erase(i);else i++;
    auto it=rows.find(r);
    if(it==rows.end() || it->second.first<b)rows[move(r)]={b,lineno};
}
struct Charge{
    const Graph &g;
    Row lower,upper;
    int path[8];
    void add(int k,bool on,int a){
        // canonicalize a polygon with third neighbors under dihedral transformations
        int ext[8],loc[30];
        for(int j=0;j<k;j++){
            int x=path[j];assert(__builtin_popcount(g.adj[x])==3);
            ext[j]=__builtin_ctz(g.adj[x]&~(1<<path[(j+1)%k])&~(1<<path[(j+k-1)%k]));
        }
        string best="~";
        int mi[8],me[8];
        for(int rev:{1,-1})for(int start=0;start<k;start++){
            int v[8];fill(loc,loc+30,-1);
            for(int j=0;j<k;j++){v[j]=(start+rev*j+k)%k;loc[path[v[j]]]=j;}
            int cnt=k;string name=to_string(k);
            for(int j=0;j<k;j++){
                int &f=loc[ext[v[j]]];if(f<0)f=cnt++;
                name+=char('a'+f);
            }
            if(name<best){best=name;fill(me,me+k,10);fill(mi,mi+k,10);}
            if(name==best)for(int j=0;j<k;j++){
                int y=v[j],x=v[(j+1)%k];
                mi[y]=min(mi[y],j);
                int d=rev==1?y:x;
                me[d]=min(me[d],j);
            }
        }
        string total="T"+best;
        if(!sums.count(total)){
            Row r;
            for(int i=0;i<k;i++){
                r["A"+best+to_string(me[i])]++;
                if(find(path,path+k,ext[i])==path+k)r["B"+best+to_string(mi[i])]++;
            }
            sums[total]=r;
        }
        if(on){
            lower["A"+best+to_string(me[0])]++;
            upper[total]--;
        }else{
            assert(ext[0]==1-a);lower["B"+best+to_string(mi[0])]++;
        }
    }
    void visit(int k,int seen,bool on){
        int b=path[k-1];
        if((k==3 || k==5) && (g.adj[b]&(1<<path[0])))add(k,on,path[0]);
        if(k>=5)return;
        for(int z=g.adj[b]&~seen;z;z&=z-1){
            path[k]=__builtin_ctz(z);
            visit(k+1,seen|(z&-z),on);
        }
    }
    void go(int *a,int *b,int *h,double cost,int id){
        path[0]=0;path[1]=1;visit(2,3,true);
        for(int i=0;i<2;i++){
            int z=g.adj[i]&~3;path[0]=i;path[1]=__builtin_ctz(z);
            visit(2,3|(z&-z),false);
        }
        lower["D6"]=b[6]-a[6];
        lower["D4"]=b[4]-a[4];
        lower["H4"]=h[4]-2*a[4];
        lower["D7"]=a[7];
        upper["D7"]=-7*a[7];
        if(id!=1)row(lower,cost,id);
        if(a[3]||a[5]||a[7])row(upper,-792,-id);
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    Skel a;ifstream tab("table.txt");
    int l=0;
    while(a.read()){
        auto fun=[&](int k,Enum &e){
            int i;double v;
            int A[8]={},B[8]={},H[8]={};
            tab>>i>>v;assert(i==a.id);
            for(int j=3;j<=7;j++)tab>>A[j];
            for(int j=3;j<=6;j++)tab>>B[j];
            tab>>H[3]>>H[4];
            for(int j=0;j<k;j++){int x;tab>>x;assert(x==e.g[e.s[j]]);}
            Graph g(a,e,k);
            Charge t{g};t.go(A,B,H,(.792398428763514-v)*1000,++l);
        };
        Enum(a).walk(fun);
    }
    for(auto [name,r]:sums){
        for(auto& [k,v]:r)v=-v;
        r[name]=1;row(r,0,0);row({{name,1}},0,0);
    }
    for(string name:{"D6","D4","D7","H4"})row({{name,1}},0,0);
    cerr<<"cones "<<l<<" rows "<<rows.size()<<" types "<<sums.size()<<endl;
    for(auto& [r,t]:rows){
        cout<<setprecision(15)<<t.first<<" "<<t.second;
        for(auto& [k,v]:r)cout<<" "<<k<<" "<<v;
        cout<<"\n";
    }
}
