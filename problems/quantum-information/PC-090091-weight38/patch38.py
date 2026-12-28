"""Delta to the previous proof reader. Regenerate reader.cc with the pinned #11113 source."""
def patch(s):
    def change(a,b):
        nonlocal s
        assert s.count(a)==1,a
        s=s.replace(a,b)
    change("int owner[H];","int owner[H], forced[H];")
    change("int best=-1, size=7;","int best=-1, size=1000;")
    change("        if(k<size){best=r;size=k;}", """        int score=2*k;
        for(int f=freeZ[r];f;f&=f-1) {
            int q=Z[r][__builtin_ctz(f)];
            for(auto a:zAt[q]) {
                if(a.row!=r && ((odd[a.row/64]>>(a.row%64))&1))score-=3;
            }
        }
        if(!k)fail("empty odd row at split");
        if(score<size){best=r;size=score;}""")
    change("if(best<0||!size)", "if(best<0)")
    change("if(!isPrivate(u))continue;", "if(!isPrivate(u) || !forced[owner[u]])continue;")
    change("int r=groups[i], cheapest=6*39;", """int r=groups[i], cheapest=6*39;
        if(!forced[r])continue;""")
    change("        demand+=low;", "        forced[r]=low>0;\n        demand+=low;")
    return s
