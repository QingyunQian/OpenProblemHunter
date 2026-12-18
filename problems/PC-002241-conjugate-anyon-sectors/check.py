def rank(rows):
    piv = {}
    for row in rows:
        while row:
            k = row.bit_length()-1
            if k not in piv:
                piv[k] = row
                break
            row ^= piv[k]
    return len(piv)


for L in (4,6,8,10,12):
    def e(x,y,v):
        return 1 << (2*((x%L)*L+(y%L))+v)
    stars, faces = [], []
    z=xmask=0
    for x in range(L):
        for y in range(L):
            stars.append(e(x,y,0)|e(x-1,y,0)|e(x,y,1)|e(x,y-1,1))
            faces.append(e(x,y,0)|e(x,y+1,0)|e(x,y,1)|e(x+1,y,1))
            if x%2==0:
                z |= e(x,y,0)
                xmask |= e(x,y,1)
    if z&xmask or any((s&z).bit_count()!=1 for s in stars) or any((p&xmask).bit_count()!=1 for p in faces):
        raise ArithmeticError
    if any((s&p).bit_count()%2 for s in stars for p in faces):
        raise ArithmeticError
    k=2*L*L-rank(stars)-rank(faces)
    if k!=2:
        raise ArithmeticError
    print("L",L,"code rank",2**k,"all check signs reversed")
