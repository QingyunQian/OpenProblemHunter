from verify import check_candidate,recursive_sector_dp_table
V=recursive_sector_dp_table(12)
for x in [.303,float('nan'),float('inf'),.31]:
    ok,msg=check_candidate(dict(p=.5,rate=x),V,12)
    assert ok==(x==.31)
    print(x,ok,msg)
