from rect import *
L={'A':[-.13,.04,-.04,.145],'B':[-.19,.04,-.445,-.335],'C':[-.08,.04,-.604,-.39]}
G=[('A','A',0),('A','B',1),('B','A',0),('B','C',1),('C','A',0)]
def test(L,G,N=13):
 for p,t,b in G:
  a,d,e,f=L[p]
  A,D,E,F=L[t]
  def im(u,s):
   y=tr(u,s)
   return [c,-c]-y if b else y
  aa=np.array([[im(u,s) for s in np.linspace(e,f,N)] for u in np.linspace(a,d,N)])
  print(p+t, 'u margin', round(min(aa[0,:,0].min()-D,A-aa[-1,:,0].max()) if not b else min(A-aa[0,:,0].max(),aa[-1,:,0].min()-D),5),'s all', np.round([aa[:,:,1].min()-E,F-aa[:,:,1].max()],5), 'cond',np.round([aa[:,:,1][(aa[:,:,0]>=A-.02)&(aa[:,:,0]<=D+.02)].min()-E,F-aa[:,:,1][(aa[:,:,0]>=A-.02)&(aa[:,:,0]<=D+.02)].max()],5))
if __name__=='__main__':test(L,G,16)
def targets():
 boxes={'A':[-.13,.04,-.04,.157],'B':[-.2,.04,-.444,-.33],'C':[-.076,.04,-.612,-.388]}
 for p,t,b in G:
  nm=p+t
  a,d,e,f=boxes[p]
  a,d={'AA':(-.06,.04),'AB':(-.13,-.01),'BA':(-.074,.04),'BC':(-.2,-.035),'CA':(-.076,.04)}[nm]
  test({'X':[a,d,e,f],t:boxes[t]},[('X',t,b)],N=14)
