if (cfg.pol_mode==1) {
                for(int L=0;L<=cfg.Lmax;L+=2) for(int ML=-L;ML<=L;ML++){
                    int pm=dm.pm[a]*dm.pm[b]*((std::abs(ML)&1)?-1:1);
                    if(pm==cfg.target_pm)raw.push_back({a,b,L,ML,Eth});
                }
                continue;
            }
