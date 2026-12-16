// PC-90094. Independent lower proof by projecting on two row groups.
// A hash hit can only block certification. We never assume collision resistance.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint64_t;
void demand(bool ok){if(!ok)throw runtime_error("failed path or cycle check");}
U mix(U x){
    U y=x+0x9e3779b97f4a7c15ULL;
    y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;
    y=(y^(y>>27))*0x94d049bb133111ebULL;
    return y^(y>>31);
}
struct Item{U h, edges;};
struct Arc{int to,e; U h;};
using Quad=array<int,4>;
Quad rows[784];
vector<Arc> adj[98];
Arc endarc[98][98];
vector<U> buckets[1024];
vector<Item> four,roots,five;
vector<U> small;
U countP[8]{}, countC[9]{};
int origin, seq[9];
void init(const char* f){
    ifstream in(f);
    for(int e=0;e<784;e++){
        U h=0;
        for(int k=0;k<4;k++){
            int &r=rows[e][k];
            demand(bool(in>>r) && 49*k<=r && r<49*(k+1));
            h^=mix(r);
        }
        int a=rows[e][0], b=rows[e][1];
        demand(!endarc[a][b].to);
        adj[a].push_back(endarc[a][b]={b,e,h});
        adj[b].push_back(endarc[b][a]={a,e,h});
    }
    for(auto &v:adj)demand(v.size()==16);
    int x;demand(!(in>>x));
    for(auto &b:buckets)b.reserve(180000);
}
U packed(int len){
    U x=0;
    for(int i=0;i<len;i++)x=(x<<10)|seq[i];
    return x;
}
bool disjoint(U a,int n,U b,int m){
    for(int i=0;i<n;i++,a>>=10){
        U y=b;
        for(int j=0;j<m;j++,y>>=10)if((y&1023)==(a&1023))return false;
    }
    return true;
}
void walk(int u,int len,U seen0,U seen1,U h){
    if(len && !origin){
        buckets[h>>54].push_back(h);countP[len]++;
        if(len==5)five.push_back({h,packed(5)});
    }
    if(len==7){
        auto a=endarc[origin][u];
        if(a.to && seq[0]<a.e){
            U z=h^a.h;
            demand(z!=0); countC[8]++;
            demand(!binary_search(small.begin(),small.end(),z));
        }
    }
    if(len==7)return;
    for(auto a:adj[u]){
        U x=seen0,y=seen1;
        if(a.to<49){
            U mask=U(1)<<a.to;
            if(a.to<origin || (x&mask))continue;
            x|=mask;
        }else{
            U mask=U(1)<<(a.to-49);
            if(y&mask)continue;
            y|=mask;
        }
        seq[len]=a.e;
        walk(a.to,len+1,x,y,h^a.h);
    }
}
// Dedicated collector for all 4- and 6-cycles, unique by orientation and minimum left site.
void little(int u,int len,U x,U y,U h){
    if(len==3 || len==5){
        auto a=endarc[origin][u];
        if(a.to && seq[0]<a.e){
            seq[len]=a.e; U z=h^a.h;
            demand(z!=0); countC[len+1]++;
            U e=packed(len+1);
            small.push_back(z);
            if(len==3)four.push_back({z,e});
            if(!origin)roots.push_back({z,(U(len+1)<<60)|e});
        }
    }
    if(len==5)return;
    for(auto a:adj[u]){
        U bit=U(1)<<(a.to%49);
        seq[len]=a.e;
        if(a.to<49){
            if(a.to>origin && !(x&bit))little(a.to,len+1,x|bit,y,h^a.h);
        }else if(!(y&bit))little(a.to,len+1,x,y|bit,h^a.h);
    }
}
struct Index{
    vector<int> head,link;
    const vector<Item>& data;
    Index(const vector<Item>& v):head(bit_ceil(4*v.size()),-1),link(v.size()),data(v){
        for(int i=0;i<(int)v.size();i++){
            int b=v[i].h&(head.size()-1);
            link[i]=head[b];head[b]=i;
        }
    }
    template<typename F> inline void each(U z,F f)const{
        for(int i=head[z&(head.size()-1)];i!=-1;i=link[i])
            if(data[i].h==z)f(data[i].edges);
    }
};
void triple(){
    Index idx(roots); U probes=0, matches=0;
    for(size_t i=0;i<four.size();i++)for(size_t j=0;j<i;j++){
        probes++;
        Item a=four[i],b=four[j];
        idx.each(a.h^b.h,[&](U c){
            ++matches;
            // A rooted cycle has length 4 or 6. Inspect both lengths via packed high bits.
            int len=c>>60;
            if(disjoint(a.edges,4,b.edges,4) && disjoint(a.edges,4,c,len) &&
               disjoint(b.edges,4,c,len))demand(false);
        });
    }
    cout<<"4+4+(4 or 6) "<<probes<<" probes, "<<matches<<" overlapping matches\n";
}
void ten(){
    vector<Item> needed[196];
    for(auto a:four){
        U m[2]={};
        for(U x=a.edges,int_i=0;int_i<4;int_i++,x>>=10){
            int e=x&1023;
            for(int k=2;k<4;k++)m[k-2]^=U(1)<<(rows[e][k]%49);
        }
        demand(m[0] || m[1]);
        int k=m[0]?0:1;
        for(U x=m[k];x;x&=x-1)needed[98+49*k+countr_zero(x)].push_back(a);
    }
    Index idx(five); U probes=0, matches=0;
    for(auto a:five){
        int e=a.edges>>40;
        for(int k=2;k<4;k++)for(auto b:needed[rows[e][k]]){
            probes++;
            idx.each(a.h^b.h,[&](U c){
                ++matches;
                if(disjoint(a.edges,5,b.edges,4) && disjoint(a.edges,5,c,5)
                   && disjoint(b.edges,4,c,5))demand(false);
            });
        }
    }
    cout<<"4+10 "<<probes<<" probes, "<<matches<<" overlapping matches\n";
}
int main(int argc,char**argv){
    demand(argc==2);init(argv[1]);
    for(origin=0;origin<49;origin++)little(origin,0,U(1)<<origin,0,0);
    sort(small.begin(),small.end());
    demand(adjacent_find(small.begin(),small.end())==small.end());
    cout<<"4 and 6 cycles "<<countC[4]<<" "<<countC[6]<<endl;
    origin=0;walk(0,0,1,0,0);
    cout<<"8 cycles at 0 "<<countC[8]<<"\npaths";
    for(int i=1;i<=7;i++)cout<<" "<<countP[i];
    cout<<endl;
    for(auto& v:buckets){
        sort(v.begin(),v.end());
        demand(adjacent_find(v.begin(),v.end())==v.end());
        vector<U>().swap(v);
    }
    cout<<"rooted path hashes unique"<<endl;
    triple();ten();
    cout<<"PASS no nonempty zero-syndrome support through weight 14\n";
}
