def rotate(x,s):
    return ((x << s)|(x >> (17-s))) & ((1 << 17)-1)
masks=[m for m in range(1<<17) if m.bit_count()==4 and m==min(rotate(m,s) for s in range(17))]
print(len(masks))
print(*masks)
