string keyname(int f,int v){
 return "scratch/block-"+to_string(f)+"-"+to_string(v);
}
void dumpmat(int f,int v,Mat M){
 string name=keyname(f,v),tmp=name+".tmp";
 FILE*fp=fopen(tmp.c_str(),"wb");ck(fp);
 int n=M.r;ck(fwrite(&n,sizeof(int),1,fp)==1);
 for(int i=0;i<n;++i)ck(fwrite(&M(i,0),8,i+1,fp)==size_t(i+1));
 ck(fclose(fp)==0);ck(rename(tmp.c_str(),name.c_str())==0);
 printf("STORED %d %d %d %.3f\n",f,v,n,omp_get_wtime());fflush(stdout);
}
Mat loadmat(int f,int v){
 string name=keyname(f,v);FILE*fp=fopen(name.c_str(),"rb");ck(fp);
 int n;ck(fread(&n,sizeof(int),1,fp)==1);
 ck(n==bin(N-1,f)-bin(N-1,f-1));
 Mat M(n,n);
 for(int i=0;i<n;++i)ck(fread(&M(i,0),8,i+1,fp)==size_t(i+1));
 ck(fgetc(fp)==EOF);ck(fclose(fp)==0);
 #pragma omp parallel for schedule(dynamic,64)
 for(int i=0;i<n;++i)for(int j=0;j<i;++j)M(j,i)=M(i,j);
 return M;
}
Mom choices[]={{2,6,4},{2,16,4},{0,0,1},{0,10,2}};
void assemble(int f){
 mirror(0);Block b(f,1,true,false);
 int n=b.d[0]+b.d[1];ck(n==bin(N-1,f)-bin(N-1,f-1));
 printf("SPLIT %d %d %d\n",f,b.d[0],b.d[1]);fflush(stdout);
 string s=keyname(f,5);
 FILE*fp=fopen(s.c_str(),"w");ck(fp);fprintf(fp,"%d %d\n",b.d[0],b.d[1]);ck(fclose(fp)==0);
 dumpmat(f,0,b.build(true,{0,0,0}));
 for(int i=0;i<4;i++)dumpmat(f,i+1,b.build(false,choices[i]));
}
void evalcache(int f,const V& js,int start,int end){
 int d[2];string s=keyname(f,5);FILE*fp=fopen(s.c_str(),"r");ck(fp);
 ck(fscanf(fp,"%d%d",&d[0],&d[1])==2);ck(fclose(fp)==0);
 Mat E=loadmat(f,0);int n=E.r;ck(n==d[0]+d[1]);
 for(int v=start;v<=end;v++){
  Mat T=loadmat(f,v+1);
  for(int w=0;w<(v==3?1:2);w++){
   Mom k=choices[v];if(w){k.x=(k.x+10)%20;k.y=(k.y+10)%20;}
   int sub=v>=2?2:1;
   for(double j:js){
    V vals;
    for(int a=0;a<sub;a++){
     int m=sub==2?d[a]:n,off=a*d[0];Mat H(m,m);
     #pragma omp parallel for
     for(int i=0;i<m;i++)for(int l=0;l<m;l++){
      H(i,l)=j*E(i+off,l+off)+(w?-1.:1.)*T(i+off,l+off);
     }
     V more=diag(H,true);
     vals.insert(vals.end(),more.begin(),more.end());
    }
    ck(int(vals.size())==n);
    printf("H 20 0 %d 0 1 %d %d %d %d 1 %.9f %.16e\n",f,k.x,k.y,k.mult,n,j,part(vals));fflush(stdout);
   }
  }
 }
}
