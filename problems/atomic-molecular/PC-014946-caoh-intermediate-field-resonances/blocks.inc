if(mode!="blocks")return 1;
    MonomerModel mon(true);
    printf("field M entrances quench inelastic short L0 L2 L4\n");
    for(double E:{35.,65.,600.}){
        ScatterResult v[5];
        #pragma omp parallel for schedule(dynamic)
        for(int M=0;M<=4;M++){
          ScatterConfig c;
          c.E_vcm=E;c.ML_cut=c.Lmax=4;c.dlnr=.05;
          c.target_Mtot=M;c.use_ry_sym=(M==0);c.target_ry=1;
          auto dm=mon.solve(E,0,4.5,2);
          if(dm.m2_exact[15]!=0)std::abort();
          v[M]=run_block(mon,c);
        }
        for(int M=0;M<=4;M++){
          auto &r=v[M];
          printf("%.1f %d %d %.10e %.10e %.10e %.10e %.10e %.10e\n",
            E,M,r.Ninc,r.k_qu,r.k_inel,r.k_SR,r.k_qu_by_L[0],r.k_qu_by_L[2],r.k_qu_by_L[4]);fflush(stdout);
        }
    }
}
