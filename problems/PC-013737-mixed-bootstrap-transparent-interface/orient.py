from test import I,eq,sector,dirs
for j in range(6):
    x,a,b,c,d,e=[{dirs[(j+i)%6]} for i in range(6)]
    sector(b,a,x|e)
    sector(d,e,x|a|b)
    eq((1,I(x,b|c|d,a|e)),(-1,I(x,c,a|e|b|d)),(-1,I(x,b,a|e)),(-1,I(x,d,a|e|b)))
print("six opposite-orientation reductions, single-neighbor shields and chain rules PASS")
