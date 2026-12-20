// Included inside Node. Direct local multiplication, no Walsh transform,
// no divisibility test. Reject a syndrome as soon as any Pauli fails.
int localprod[4][4]={{0,0,0,0},{0,0,1,3},{0,3,0,1},{0,1,3,0}};
void alternative(Stats& s) const {
    // base-4 digits I=0 X=1 Y=2 Z=3; products add digits by XOR
    int gen[16]={},label[16]={},phase[16]={};
    for(int i=0;i<n;i++)for(int j=1;j<D;j*=2)
      gen[j]|=((!!(j&lab[e[i]].a))+2*(!!(j&lab[e[i]].b)))<<(2*i);
    auto ph=[&](int v,int w){
       int p=0;while(v&&w){p+=localprod[v&3][w&3];v>>=2;w>>=2;}return p%4;
    };
    for(int j=1;j<D;j++){
       int t=j&-j;
       phase[j]=(phase[j-t]+ph(label[j-t],gen[t]))%4;
       label[j]=label[j-t]^gen[t];
       assert(!(phase[j]&1));
    }
    unsigned alive=(1u<<D)-1;
    int r=1<<(n-k-2);
    int ar[16],br[16];
    auto check=[&](int v){
      for(int j=1;j<D;j*=2)if(ph(v,gen[j])%2)return;
      int a[16]={},b[16]={};
      for(int j=0;j<D;j++){
         int y=v^label[j],w=0;
         while(y && (y&3)!=3){w+=((y&3)!=0);y>>=2;}
         if(y)continue;
         int p=(ph(v,label[j])+phase[j])%4;
         assert(!(p&1));
         int z=(p?-1:1)*(32>>(w+1)/2);
         (w%2?b[j]:a[j])=z;
      }
      for(unsigned l=alive;l;l&=l-1){
         int t=__builtin_ctz(l),u=0,w=0;
         for(int j=0;j<D;j++){
            if(parity(t&j)){u-=a[j];w-=b[j];}else{u+=a[j];w+=b[j];}
         }
         if(!v){
            ar[t]=u;br[t]=w;
            if(!u&&!w)alive^=1u<<t;
         }else if(u||w){
            bool ok=false;
            for(int c:{1,-1,r-1,1-r,r,-r})
               if(u*r==c*ar[t] && w*r==c*br[t])ok=true;
            if(!ok)alive^=1u<<t;
         }
      }
    };
    check(0);
    for(int i=n-1;i>=0&&alive;i--)for(int a:{1,2,3}){
       int u=a<<(2*i);check(u);
       for(int j=i+1;j<n&&alive;j++)for(int b:{1,2,3}){
          int v=u+(b<<(2*j));check(v);
          for(int z=j+1;z<n&&alive;z++)for(int c:{1,2,3})check(v+(c<<(2*z)));
       }
    }
    for(int i=1;i<(1<<(2*n))&&alive;i++)check(i);
    if(alive)s.pass++;
}
