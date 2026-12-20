"""Check the hypotheses behind the affine dimension and inversion arguments."""
import verify
for build in [verify.build_sigma216x3,verify.build_sigma360x3]:
    g=build()
    M=g['mul_tab']
    n=g['order']
    fixed=sum(i==j for i,j in enumerate(g['inv_tab']))
    assert fixed<=512 and (n-fixed)//2<=768
    squares={M[i][i] for i in range(n)}
    reached=set(squares)
    todo=list(reached)
    while todo:
        row=M[todo.pop()]
        for s in squares:
            if row[s] not in reached:
                reached.add(row[s])
                todo.append(row[s])
    assert len(reached)==n
    print(n,'inversion fixed points',fixed,'pairs',(n-fixed)//2,'square subgroup order',len(reached),'multiplication floor',(n-1).bit_length())
