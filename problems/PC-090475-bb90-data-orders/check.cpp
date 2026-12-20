#include <iostream>
#include <fstream>
#include <string>
#include <cstdlib>
#include <vector>
#include <stdexcept>
using namespace std;
using Row = vector<int>;
static void need(bool b) { if(!b) throw runtime_error("rejected input or invalid derivation"); }
int main(int argc,char **argv){
 try {
    need(argc==3);
    ifstream a(argv[1]), b(argv[2]);
    string x,y;
    int n,m;
    need(bool(a>>x>>y>>n>>m) && x=="p" && y=="cnf" && 0<n && n<100000 && m>0 && m<2000000);
    vector<Row> db(1);
    auto clause=[&](istream& f){
        Row r;
        int z;
        while(true){
            need(bool(f>>z) && z>=-n && z<=n);
            if(!z)return r;
            r.push_back(z);
        }
    };
    for(int i=1;i<=m;i++)db.push_back(clause(a));
    need(!(a>>x));
    vector<int> val(n+1,0);
    Row used;
    auto assign=[&](int l){
        int k=abs(l);
        if(val[k]==l)return;
        need(val[k]==0);
        val[k]=l;
        used.push_back(k);
    };
    int id=0;
    while(b>>id){
        b>>ws;
        if(b.peek()=='d'){
            getline(b,x);   // Keeping all earlier lemmas is sound.
            continue;
        }
        need(id>0 && size_t(id)==db.size());
        auto lemma=clause(b);
        for(int l:lemma)assign(-l);
        int h=0;
        bool conflict=false;
        for(;;){
            need(bool(b>>h));
            if(!h)break;
            need(h>0 && h<id);
            if(conflict)continue;
            int unit=0;
            bool sat=false,many=false;
            for(int l:db[h]){
                int z=val[abs(l)];
                if(z==l){sat=true;break;}
                if(!z){
                    if(unit && unit!=l)many=true;
                    unit=l;
                }
            }
            if(sat||many)continue;
            if(unit)assign(unit);
            else conflict=true;
        }
        if(!conflict)throw runtime_error("RUP failure at "+to_string(id));
        if(lemma.empty()){
            cout<<"Verified empty clause "<<id<<" from "<<m<<" original clauses, "<<n<<" variables\n";
            return 0;
        }
        db.push_back(move(lemma));
        for(int k:used)val[k]=0;
        used.clear();
    }
    throw runtime_error("no empty clause");
 }catch(const exception& e){
    cerr<<e.what()<<"\n"; return 1;
 }
}
