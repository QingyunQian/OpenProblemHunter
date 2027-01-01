// C++17. All matrices use six or fewer bits per row; the low bit is wire 0.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
using namespace std;
using U=uint64_t;
using Mat=array<int,6>;
void require(bool b){if(!b){fprintf(stderr,"check failed\n");exit(1);}}
int image[65536][64];
vector<Mat> turns;
Mat identity(){return {1,2,4,8,16,32};}
void meshes(int n){
  turns.clear();
  int m=n*(n-1)/2;
  for(int p=0;p<2;p++)for(int code=0;code<(1<<m);code++){
    int mask=code;
    Mat M=identity();
    int piv[15]={},rank=0;
    for(int k=0;k<n;k++)for(int i=(p+k)%2;i<n-1;i+=2){
      int a=M[i],b=M[i+1];
      // The cross terms of (a.x)(b.x) over F2, one bit per distinct pair.
      int row=0;
      for(int j=0;j<n;j++)for(int h=j+1;h<n;h++)
        row=2*row+((((a>>j)&(b>>h))^((a>>h)&(b>>j)))&1);
      for(int j=0;j<m;j++)if((row>>j)&1){
        if(!piv[j]){piv[j]=row;rank++;break;}
        row^=piv[j];
      }
      if(mask&1){M[i]=b;M[i+1]=a^b;}
      else {M[i]=a^b;M[i+1]=a;}
      mask>>=1;
    }
    require(rank==m);
    int *T=image[turns.size()];
    for(int v=1;v<(1<<n);v++)T[v]=T[v&(v-1)]^M[__builtin_ctz(v)];
    turns.push_back(M);
  }
  printf("n=%d meshes=%zu full quadratic rank=%d\n",n,turns.size(),m);fflush(stdout);
}
U order(int n){U g=1;for(int i=0;i<n;i++)g*=(1<<n)-(1<<i);return g;}
// Every single layer acting on row vectors, including an idle layer.
using Map=array<int,64>;
vector<Map> layers;
void build(int n,int i,Map T){
  if(i>=n-1){layers.push_back(T);return;}
  build(n,i+1,T);
  for(int d=0;d<2;d++){
    Map V=T;
    for(int& x:V)x^=((x>>(i+d))&1)<<(i+1-d);
    build(n,i+2,V);
  }
}
Map unit(){Map I;for(int i=0;i<64;i++)I[i]=i;return I;}
vector<U> bits;
bool seen(int id){return (bits[id>>6]>>(id&63))&1;}
void setbit(int id){bits[id>>6]|=U(1)<<(id&63);}
void small(int n){
  meshes(n);layers.clear();build(n,0,unit());
  int size=1<<(n*n);
  bits.assign((size+63)/64,0);
  for(auto M:turns)for(int h=0;h<(int)turns.size();h++){
    int key=0;
    for(int j=0;j<n;j++)key|=image[h][M[j]]<<(n*j);
    setbit(key);
  }
  for(int d=0;d<=n;d++){
    U count=0;for(auto x:bits)count+=__builtin_popcountll(x);
    printf("  right depth <=%d matrices=%llu / %llu\n",d,(unsigned long long)count,(unsigned long long)order(n));
    if(count==order(n)){fflush(stdout);return;}
    auto old=bits;
    for(int id=0;id<size;id++)if((old[id>>6]>>(id&63))&1)
      for(const auto& T:layers){
        int k=0;
        for(int j=0;j<n;j++)k|=T[(id>>(n*j))&((1<<n)-1)]<<(n*j);
        setbit(k);
      }
  }
  require(false);
}
int plane[64][64];
struct Pair{int a,b;U nonzero;};
vector<Pair> reps;
constexpr int H=651;
int key(int a,int b,int c){return (a*H+b)*H+c;}
U join(const Pair& A,const Pair& B){
  U S=A.nonzero|B.nonzero;
  for(int x:{A.a,A.b,A.a^A.b})for(int y:{B.a,B.b,B.a^B.b})S|=U(1)<<(x^y);
  return S;
}
void six(){
  meshes(6);
  for(int x=1;x<64;x++)for(int y=x+1;y<64;y++)if(y<(x^y)){
    int a=x,b=y,c=x^y;
    for(int i:{a,b,c})for(int j:{a,b,c})if(i!=j)plane[i][j]=reps.size();
    reps.push_back({a,b,(U(1)<<a)|(U(1)<<b)|(U(1)<<c)});
  }
  require(reps.size()==H);
  bits.assign((H*H*H+63)/64,0);
  // Selection only. Every candidate is an exact product of two verified meshes.
  mt19937 random(810923);
  for(int i=0;i<24000000;i++){
    const Mat& M=turns[random()&65535];
    int *T=image[random()&65535];
    setbit(key(plane[T[M[0]]][T[M[1]]],plane[T[M[2]]][T[M[3]]],plane[T[M[4]]][T[M[5]]]));
  }
  U direct=0;for(auto x:bits)direct+=__builtin_popcountll(x);
  printf("  direct plane triples=%llu\n",(unsigned long long)direct);fflush(stdout);
  layers.clear();build(6,0,unit());
  int stride=layers.size();
  // A bitset of T_B modulo changes of bases on the three output pairs.
  vector<U> singles(bits.size());
  for(const Mat& M:turns){
    int id=key(plane[M[0]][M[1]],plane[M[2]][M[3]],plane[M[4]][M[5]]);
    singles[id>>6]|=U(1)<<(id&63);
  }
  auto finish=[&](const int* A,const int* B,const int* C){
    // Try another right mesh. The set of meshes is inverse-closed here.
    for(int h=0;h<(int)turns.size();h++){
      const int* T=image[h];
      for(int t=0;t<stride;t++){
        auto p=[&](int a){return plane[T[reps[a].a]][T[reps[a].b]];};
        int id=key(p(A[t]),p(B[t]),p(C[t]));
        if((singles[id>>6]>>(id&63))&1)return true;
      }
    }
    return false;
  };
  vector<int> act(H*stride);
  for(int a=0;a<H;a++)for(int t=0;t<stride;t++){
    const Map& T=layers[t];
    act[a*stride+t]=plane[T[reps[a].a]][T[reps[a].b]];
  }
  U count=0,missing=0,needed[3]={};
  for(int a=0;a<H;a++)for(int b=0;b<H;b++){
    if(reps[a].nonzero&reps[b].nonzero)continue;
    U S=join(reps[a],reps[b]);
    const int *A=&act[a*stride],*B=&act[b*stride];
    for(int c=0;c<H;c++){
      if(S&reps[c].nonzero)continue;
      count++;
      const int *C=&act[c*stride];
      int t=0;
      for(;t<stride;t++)if(seen(key(A[t],B[t],C[t])))break;
      if(t==stride){if(finish(A,B,C))needed[2]++;else missing++;}
      else needed[t==0?0:1]++;
    }
  }
  printf("  input layer maps=%d\n",stride);
  printf("  plane triples=%llu missing=%llu direct/one-layer/fallback=%llu %llu %llu\n",
    (unsigned long long)count,(unsigned long long)missing,(unsigned long long)needed[0],
    (unsigned long long)needed[1],(unsigned long long)needed[2]);
  require(count*216==order(6)&&!missing&&needed[0]==direct);
}
int main(){for(int n=2;n<=5;n++)small(n);six();puts("All checks passed.");}
