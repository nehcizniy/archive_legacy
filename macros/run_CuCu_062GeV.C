{

    gBenchmark = new TBenchmark();
    gBenchmark->Start("Glauber calculation");

    gSystem->Load("../install/lib/libglauberDP3Quark.so");

    GlauberCalculation calc;

    // description
    calc.sComment = "standard settings";

    // mass number of nucleus 1
    calc.A_Nucleus1 = 63;

    // number of protons of nucleus 1
    calc.Z_Nucleus1 = 29;

    // mass number of nucleus 2
    calc.A_Nucleus2 = 63;

    // number of protons of nucleus 1
    calc.Z_Nucleus2 = 29;

    // nuclear density distribution: Woods-Saxon radius nucleus 1 (protons)
    calc.ws_radius_p_1 = 4.2064;

    // nuclear desity distribution: Woods-Saxon diffuseness nucleus 1 (protons)
    calc.ws_diff_p_1 = 0.5977;

    // nuclear density distribution: Woods-Saxon radius nucleus 1 (neutrons)
    calc.ws_radius_n_1 = 4.2064;

    // nuclear desity distribution: Woods-Saxon diffuseness nucleus 1 (neutrons)
    calc.ws_diff_n_1 = 0.5977;

    // nuclear density distribution: Woods-Saxon radius nucleus 2 (protons)
    calc.ws_radius_p_2 = 4.2064;

    // nuclear desity distribution: Woods-Saxon diffuseness nucleus 2 (protons)
    calc.ws_diff_p_2 = 0.5977;

    // nuclear density distribution: Woods-Saxon radius nucleus 2 (neutrons)
    calc.ws_radius_n_2 = 4.2064;

    // nuclear desity distribution: Woods-Saxon diffuseness nucleus 2 (neutrons)
    calc.ws_diff_n_2 = 0.5977;

    // minimum impact parameter
    calc.bmin = 0.;

    // maximum impact parameter
    calc.bmax = 15.;

    // cms energy in GeV (potentially for ZDC simulation)
    calc.cmsEnergy = 62.4;

    // inelastic nucleon-nucleon cross section in mb  
    calc.sginel = 36.0;

    // total nucleon-nucleon cross section in mb
    // (only needed for gray disk nucleon-nucleon overlap function)
    calc.sgtot = 43.6;

    // inelastic quark-quark cross section in mb
    // (a negative value skips calculation of quark participants)
     calc.sginel_qq = 6.56;

    // J/Psi absorption cross section (in mb) in nuclear matter for the
    // calculation of the J/Psi survival probability.
    // A negative value skips calculation of survival prob. and saves
    // CPU time.
    calc.sg_jpsi_abs = -3.;

    // nucleon-nucleon overlap function
    // 0=black disk, 1=gray disk, 2=gaussian
    calc.nnOverlapFunc = 0;

    // minimum allowed distance between nucleons (in fm)
    calc.min_dist_nucleons = 0.4;  

    // ZDC cross check (different neutron loss function) 1=yes/0=no=default
    calc.ZdcCheck = 0;

    // parameter mu for the negative binomial distribution used for the simulation
    // of the signal of the centrality detector    
    calc.nbd_mu = 1.85;

    // parameter k for the negative binomial distribution used for the simulation
    // of the signal of the centrality detector    
    calc.nbd_k = 1.30;

    // power alpha that determines how the multiplicity of the centrality detector 
    // scales with N_part
    calc.alpha = 1.0;
 
    // number of events
    calc.fNevents = 1000000;

    // print every fNPrint-th line
    calc.fNprint = 10000;

    // output file
    calc.sfout = "glauberfile/g_CuCu_062_nn36_hard.root";
    
    calc.PrintParameters();

    // run it
    calc.Run();

    gBenchmark->Stop("Glauber calculation");
    gBenchmark->Print("Glauber calculation");

}
