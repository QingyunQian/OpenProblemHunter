from polish import *
k=int(sys.argv[1])
spec=json.loads(Path("p1/instances.json").read_text())['tiers'][k-1]
p=Pulse(spec)
u=get(json.loads(Path('p2/submission/submission.json').read_text()),p.id)
if len(sys.argv)>3:
    n=int(sys.argv[3])
    ids=set(u[:,0].argsort()[-n:])
    u=np.array([r.copy()/np.array([m,1,1,1]) for i,r in enumerate(u) for m in [2 if i in ids else 1] for j in range(m)])
search(p,u,int(sys.argv[2]),'warm'+str(k)+('plus' if len(sys.argv)>3 else ''))
