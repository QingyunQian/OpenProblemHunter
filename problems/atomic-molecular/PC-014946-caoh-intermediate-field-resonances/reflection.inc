// Full X tensor. Only the two reflection parities are conserved.
    if(mode!="compare" || argc!=5)return 1;
    MonomerModel mon(true);
    ScatterConfig cfg;
    cfg.Lmax=std::atoi(argv[2]);
    cfg.ML_cut=cfg.Lmax;
    cfg.dlnr=std::atof(argv[3]);
    cfg.E_vcm=std::atof(argv[4]);
    for(int pol:{2,1}){
      cfg.pol_mode=pol;
      auto dm=mon.solve(cfg.E_vcm,0,4.5,pol);
      if(dm.m2_exact[15]!=0 || dm.ry_partner[15]!=15)return 2;
      double qu=0,el=0,in=0,sr=0;int n=0,N=0;
      auto acc=[&](ScatterResult r){
        qu+=r.k_qu;el+=r.k_el;in+=r.k_inel;sr+=r.k_SR;n+=r.Ninc;N+=r.Nch;
      };
      if(pol==2) acc(run_total(mon,cfg));
      else {
         for(int pm:{-1,1}) for(int ry:{-1,1}){
             cfg.target_pm=pm;cfg.target_ry=ry;cfg.target_Mtot=0;
             acc(run_block(mon,cfg));
         }
      }
      int expected=(cfg.Lmax+1)*(cfg.Lmax+2)/2;
      if(n!=expected || (pol==1&&N!=300*n) || std::abs(qu-in-sr)>1.e-20 || !std::isfinite(qu))return 3;
      printf("%g %d %.5f %d %d %d %.8e %.8e %.8e %.8e\n",cfg.E_vcm,cfg.Lmax,cfg.dlnr,pol,n,N,qu,el,in,sr);
      fflush(stdout);
    }
}
