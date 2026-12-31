MonomerModel mon(true);
    ScatterConfig c;
    c.Lmax=4;c.ML_cut=3;c.dlnr=.05;
    for(double E:{35.,65.,600.}){
      c.E_vcm=E;
      auto dm=mon.solve(E,0,4.5,2);
      for(int k=12;k<16;k++){
        if(dm.m2_exact[k]<0)continue;
        c.init_mon_a=c.init_mon_b=k;
        c.target_Mtot=2;c.use_ry_sym=false;
        auto r=run_block(mon,c);
        printf("E=%g k=%d m=%d M=2 #=%d K=%.6e\n",E,k,dm.m2_exact[k]/2,r.Nch,r.k_qu);
        fflush(stdout);
      }
    }
}
