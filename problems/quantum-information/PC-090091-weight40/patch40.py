"""Independent modifications of the #12134 proof consumer."""
def patch(source):
    def replace(a, b):
        nonlocal source
        if source.count(a) != 1:
            raise ValueError("reader anchor " + a)
        source = source.replace(a, b)
    replace("limit>38", "limit>40")
    replace("d==8 && frontier", "d==9 && frontier")
    replace("d<8 && putc_unlocked", "d<9 && putc_unlocked")
    replace("int owner[H], forced[H];", "int owner[H], forced[H], priority[H];")
    replace("forced[r]=low>0;", "forced[r]=low;")
    i = source.index("int charge(")
    j = source.index("void proveLeaf(", i)
    source = source[:i] + r"""
// A private row belongs to exactly one candidate in the entire packing.
// Its priority is 1 only for a double demand with a single-demand alternative.
int charge(int r,int selected) {
    if(!isPrivate(r))return 0;
    int capacity=0;
    for(int bits=freeZ[r];bits;bits&=bits-1) {
        int q=Z[r][__builtin_ctz(bits)];
        if(q==selected)continue;
        int groups[3], price[3], count=0;
        for(auto a:zAt[q]) {
            int x=a.row;
            if(!isPrivate(x) || !forced[owner[x]] || owner[x]==owner[r]) continue;
            int g=owner[x], p=priority[x], i=0;
            for(;i<count;++i)if(groups[i]==g)break;
            if(i<count)price[i]=max(price[i],p);
            else {groups[count]=g;price[count++]=p;}
        }
        // Condition on assigning r here. No further demand with its owner
        // can be assigned to this site, even at a different priority.
        int load=priority[r];
        for(int i=0;i<count;++i)load+=price[i];
        capacity=max(capacity,load);
        if(capacity==6)break;
    }
    if(!capacity)return 60*41;
    return 60*priority[r]/capacity;
}

bool costsTooMuch(const int *groups,int size,int extra) {
    for(int i=0;i<size;++i) {
        int r=groups[i];
        if(!forced[r])continue;
        for(int bits=freeZ[r];bits;bits&=bits-1) {
            auto [x,y]=nbr[r][__builtin_ctz(bits)];
            bool a=isPrivate(x), b=isPrivate(y);
            int value=(a && b && forced[r]==1)?1:2;
            if(a)priority[x]=value;
            if(b)priority[y]=value;
        }
    }
    int budget=60*extra;
    for(int i=0;i<size;++i) {
        int r=groups[i], cheapest=60*41;
        if(!forced[r])continue;
        for(int bits=freeZ[r];bits;bits&=bits-1) {
            int slot=__builtin_ctz(bits);
            int q=Z[r][slot];
            auto [u,v]=nbr[r][slot];
            cheapest=min(cheapest,charge(u,q)+charge(v,q));
        }
        budget-=cheapest;
        if(budget<0)return true;
    }
    return false;
}

""" + source[j:]
    return source
