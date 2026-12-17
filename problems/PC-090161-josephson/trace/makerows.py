import ast
with open('release/weights.txt','w') as f:
 print('# anchor | sample frequencies | prices | q | t | cap | mixture weight',file=f)
 for h,nodes,ks,q,t,d,s in ast.literal_eval(open('multi.txt').read()):
  print(h,*[' '.join(map(str,z)) for z in (nodes,ks)],q,t,d,s,sep=' | ',file=f)
