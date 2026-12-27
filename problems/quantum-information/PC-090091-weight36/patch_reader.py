#!/usr/bin/env python3
"""Generate a strengthened, shard-aware checker from the prior CHECKER literal.

Usage on a remote CPU
    python3 patch_reader.py verify_all.py > reader.cc
    c++ -O3 -std=c++17 reader.cc -o reader
    ./reader TREE PART NPARTS PREFIX < checker_input

Each TREE encodes this part alone. Compare all PREFIX files byte for byte and
require every part 0..NPARTS-1 to pass for the same audited matrix and cap.
No individual shard by itself certifies the complete search when NPARTS > 1.
"""
import ast
from pathlib import Path
import sys


def extract_checker(path):
    """Read a literal without running the Python verifier or its producer."""
    assignments = [node for node in ast.parse(Path(path).read_text(encoding="utf8")).body
                   if isinstance(node, ast.Assign) and len(node.targets) == 1
                   and isinstance(node.targets[0], ast.Name)
                   and node.targets[0].id == "CHECKER"]
    if len(assignments) != 1:
        raise ValueError("expected one CHECKER assignment")
    text = ast.literal_eval(assignments[0].value)
    if not isinstance(text, str):
        raise ValueError("CHECKER must be a string")
    return text


def patch(source):
    def replace(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError(f"unexpected CHECKER at {old!r}")
        source = source.replace(old, new)

    def before(anchor, addition):
        replace(anchor, addition + anchor)

    before("#include <cstdio>", "#include <charconv>\n#include <cstring>\n#include <sys/stat.h>\n")
    before("int readBit() {", r"""
FILE *prefix;
U part, nparts, frontier, dual, weighted;
int owner[H];

U parseIndex(const char *s) {
    U result;
    auto end=s+strlen(s);
    auto parsed=from_chars(s,end,result);
    if(parsed.ec!=errc() || parsed.ptr!=end)fail("part index");
    return result;
}

""")
    replace('if(argc!=2 || !(fp=fopen(argv[1],"rb")))fail("cannot open tree");', r"""if(argc!=5)fail("usage: reader TREE PART NPARTS PREFIX");
    part=parseIndex(argv[2]);
    nparts=parseIndex(argv[3]);
    if(part>=nparts)fail("part range");
    if(!(fp=fopen(argv[1],"rb")))fail("cannot open tree");
    struct stat a,b;
    if(fstat(fileno(fp),&a))fail("cannot stat tree");
    if(stat(argv[4],&b)==0 && a.st_dev==b.st_dev && a.st_ino==b.st_ino)
        fail("prefix aliases tree");
    if(!(prefix=fopen(argv[4],"wb")))fail("cannot open prefix");""")
    replace("limit>34", "limit>38")
    replace("    int split=readBit(), save=top;", r"""    if(d==8 && frontier++%nparts!=part)return;
    int split=readBit(), save=top;
    if(d<8 && putc_unlocked(split,prefix)==EOF)fail("prefix write");""")
    before("    if(byteValue||getc_unlocked(fp)", '    if(fclose(prefix))fail("prefix close");\n')

    before("void proveLeaf(int depth,int label) {", r"""
// The audited X rows share at most one site. If the latest choice
// changed an improving pair, one row contains it. At an unselected
// intersection the two picked masks count disjoint sets of points.
bool pairImproves(int last) {
    for(auto incidence:xAt[last]) {
        int r=incidence.row, a=picked[r];
        int count=__builtin_popcount(a);
        if(count<2)continue;
        for(int slots=63^a;slots;slots&=slots-1) {
            int shared=X[r][__builtin_ctz(slots)];
            for(auto link:xAt[shared]) {
                if(link.row==r)continue;
                int b=picked[link.row];
                int distance=count+__builtin_popcount(b);
                // X_r + X_link has size 10, with 4 or 6 first-half points.
                if(distance>5)return true;
                if(distance==5 && __builtin_popcount(a&7)+__builtin_popcount(b&7)
                                   > (shared<h ? 2 : 3))return true;
            }
        }
    }
    return false;
}

// A private even row touches just one point in the packed sets.
// Its owner is the packed set that contains that point.
inline bool isPrivate(int r) {
    return seen[r]==tick && !(odd[r/64]>>(r%64)&1);
}

// For a mandatory private row, its selected point cannot be a repair.
// Each other possible point pays for at most one demand per owner,
// since two different Z rows intersect in at most one point.
int charge(int r,int selected) {
    if(!isPrivate(r))return 0;
    int capacity=0;
    for(int bits=freeZ[r];bits;bits&=bits-1) {
        int q=Z[r][__builtin_ctz(bits)];
        if(q==selected)continue;
        int ids[3], size=0;
        for(auto link:zAt[q]) {
            int u=link.row;
            if(!isPrivate(u))continue;
            int id=owner[u];
            if(find(ids,ids+size,id)==ids+size)ids[size++]=id;
        }
        capacity=max(capacity,size);
        if(capacity==3)break;
    }
    // 6 is divisible by 1,2,3. A missing repair exceeds any allowed budget.
    return capacity ? 6/capacity : 6*39;
}

bool costsTooMuch(const int *groups,int size,int extra) {
    int budget=6*extra;
    for(int i=0;i<size;++i) {
        int r=groups[i], cheapest=6*39;
        for(int mask=freeZ[r];mask && cheapest;mask&=mask-1) {
            int slot=__builtin_ctz(mask);
            int q=Z[r][slot];
            auto [u,v]=nbr[r][slot];
            cheapest=min(cheapest,charge(u,q)+charge(v,q));
        }
        budget-=cheapest;
        if(budget<0)return true;
    }
    return false;
}

""")
    before("    tick+=4;", '    if(tick>~U(0)-4)fail("stamp overflow");\n')
    before("            seen[x]=tick+", "            owner[x]=owner[y]=r;\n")
    before('    fail("leaf lacks a proof");', r"""    if(pairImproves(current[depth-1])){++dual;return;}
    if(demand && costsTooMuch(P,p,extra)){++weighted;return;}
""")
    replace('packed+emptyRow+zeros)fail("accounting");',
            'packed+emptyRow+zeros+dual+weighted)fail("accounting");')
    before("    return hits?1:0;", r"""    printf("frontier %llu dual %llu weighted %llu\n",(unsigned long long)frontier,
           (unsigned long long)dual,(unsigned long long)weighted);
""")
    return source


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 patch_reader.py verify_all.py > reader.cc")
    sys.stdout.write(patch(extract_checker(sys.argv[1])))
