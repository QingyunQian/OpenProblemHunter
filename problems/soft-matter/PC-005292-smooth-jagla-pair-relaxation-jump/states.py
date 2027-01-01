import collections,statistics
states=collections.defaultdict(list)
for f in ['sj_main_n1000.dat','sj_llpt_low_n1000.dat','kablj_npt_n1000.dat']:
    for line in open('data/'+f):
        if line.startswith('#') or not line.strip():continue
        p=line.split()
        if f.startswith('kablj'):states['KA',float(p[1])].append(float(p[2]))
        else:
            t=float(p[2])
            if p[0]=='SJ_LLPT' and ((t<.231)!=(f=='sj_llpt_low_n1000.dat')):continue
            states[p[0],t].append(float(p[4]))
for seed in [813,917]:
    for (mode,t),rs in sorted(states.items()):print(mode,seed,t,statistics.mean(rs))
