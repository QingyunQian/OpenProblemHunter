from verify_all import NuclearDataset,DATA_PATH,DecayNetwork
ds=NuclearDataset(DATA_PATH)
for mass,bar in [("FRDM2012","FRLDM2015"),("HFB27","HFB14")]:
 for g,beta in ([(1.25,"M19"),(1.25,"Mkt16"),(.25,"M19"),(.25,"Mkt16")] if mass=="FRDM2012" else [(1.25,"M19")]):
    nt=DecayNetwork(ds,mass_model=mass,barrier_model=bar,beta_model=beta,bdf_model="HF",sf_model="Karpov",neutron_model="HF",gamma_gt_override=g)
    print(mass,bar,g,beta,*[nt.solve_absorbing_chain(target,(96,208))["P_surv"] for target in ("Z>=104","290Ds")],flush=True)
