import ast,csv
rows={}
for line in open('sweep.log'):
    if ' [' not in line or '[(' in line:continue
    q,r,e,c,t,vx,vy,ch,n,ridge=ast.literal_eval(line.split(' ',1)[1])
    rows[q,r,e]=[ch,n,t,ridge]
counts={(q,r,e):n for q,r,e,n in (ast.literal_eval(i) for i in open('counts.log'))}
assert len(rows)==8 and len(counts)==8
with open('summary.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['stripes','grid','channel_155','channel_168','ratio','N155','N165','N166','N168','tau155','tau168','ridge155','ridge168'])
    for q in (6,8):
        for r in (16,20):
            a,b=rows[q,r,1.55],rows[q,r,1.68]
            row=[q,r,a[0],b[0],b[0]/a[0],a[1],counts[q,r,1.65],counts[q,r,1.66],b[1],a[2],b[2],a[3],b[3]]
            print(row)
            w.writerow(row)
