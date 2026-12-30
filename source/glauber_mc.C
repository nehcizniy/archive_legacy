/*!
\mainpage Glauber Monte Carlo Code 

This program determines the number of participants (Npart)
and the number of binary nucleon-nucleon collisions (Ncoll) 
in heavy ion reactions. 

The root output file contains a ntuple with all necessary information
to extract Npart and Ncoll for given centrality cuts.

Klaus Reygers
 
*/

#include "glauber_mc.h"

//! random numbers from negative binomial distribution
ranNBD::ranNBD() : mu(1), k(1),
			   hNBD("hNBD","NBD histogram",101,-0.5,101-0.5),
			   nNBDBins(101) {

    nNBDBins = 101;

  init();
}


//! fill NBD histogram
void ranNBD::init() {
  hNBD.Reset();
  for (int i=0; i<nNBDBins; i++) {
    hNBD.SetBinContent(i+1,getValue(i));
  } 
}

//! Set parameters for negative binomial distr.
void ranNBD::SetParameters(double nbd_mu, double nbd_k) {
  mu = nbd_mu;
  k  = nbd_k;
  
  init();
}

//! Return the value of the negative binomial distribution
//! with parameters (mu, k) and for given n.
double ranNBD::getValue(int n) {

  double F;
  double f;
  
  // original function
  //F  = TMath::Gamma(n + k) / TMath::Gamma(n + 1.);
  //F /= TMath::Gamma(k);
  //f  = n * TMath::Log(mu/k) - (n + k) * TMath::Log(1.0 + mu/k);
  //f  = TMath::Exp(f);
  //F *= f;

  // function taken from nbd fitter
  F  = TMath::LnGamma(n + k)- TMath::LnGamma(n + 1.)- TMath::LnGamma(k);
  f  = n * TMath::Log(mu/k) - (n + k) * TMath::Log(1.0 + mu/k);
  F = F+f;
  F = TMath::Exp(F);
  
  return F;  
}

//! sample negative binomial distribution
int ranNBD::getRandom() {

  return int(hNBD.GetRandom() + 0.499999999);

}


// functions needed for nucleon class
// pointer to radial quark distribution 
// TF1 nucleon::rd = TF1("rd","x**2/(1+exp((x-1)/0.54))",0.,20.);
// TF1 nucleon::rd = TF1("rd","x**2 * exp(-0.5*(x/0.8)**2)",0.,10.);

// s. Povh, Teilchen und Kerne, p. 75:
// charge distribution in the proton: rho(r) = rho(0) exp(- a r) with a = 4.27 1/fm
TF1 nucleon::rd = TF1("rd","x*x * exp(-4.27*x)",0.,15.);

//TF1 nucleon::rdPS = TF1("rdPS","exp(-0.91*x)*(1.0+pow(x/3.0,2.0))",0.,15.); 


// charge distribution in the proton: rho(r) = rho(0) exp(- a r) with a = 4.27 1/fm, but modified for quark distributions (D. Perepilitsa)
TF1 nucleon::rdDP = TF1("rdDP","x*x * exp(-4.27*x)*(1.21466-1.888*x+2.03*x*x)*(1.0+1.0/x-0.03/(x*x))*(1.0+0.15*x)",0.001,15.);

//TH1F nucleon::hQTheta = TH1F("hQTheta","quark theta",200,-2.0*pi,2.0*pi);
//TH1F nucleon::hQPhi = TH1F("hQPhi","quark phi",200,-2.0*pi,2.0*pi);


// a quick test: pion charge distribution (Amendolia et al, Phys. Lett. B 146, 1986)
// (dipol fit: rho(r) = rho(0) exp(- a r) with a = 5.40 1/fm)
TF1 nucleon::rdpion = TF1("rdpion","x*x * exp(-5.4042*x)",0.,15.);

// sin-distribution
TF1 nucleon::th = TF1("th","sin(x)",0.,pi);

//! distribute quarks within nucleon
// This uses the prescription designed by P. Stankus
void nucleon::DistributeQuarks() {

  //double r, theta, phi;
  double xc[3], yc[3], zc[3];
  //double xp[3], yp[3], zp[3];
  double xcom, ycom, zcom;

  // Generate all 3 quarks
  float this_r = rdDP.GetRandom();
  float this_phi = 2.0*pi*gRandom->Rndm();
  float this_costheta = 2.0*gRandom->Rndm()-1.0;
  float this_sintheta = sqrt(1.0-pow(this_costheta,2));
  xc[0] = this_r*cos(this_phi)*this_sintheta;
  yc[0] = this_r*sin(this_phi)*this_sintheta;
  zc[0] = this_r*this_costheta;
  TVector3 cq1(xc[0],yc[0],zc[0]);

  this_r = rdDP.GetRandom();
  this_phi = 2.0*pi*gRandom->Rndm();
  this_costheta = 2.0*gRandom->Rndm()-1.0;
  this_sintheta = sqrt(1.0-pow(this_costheta,2));
  xc[1] = this_r*cos(this_phi)*this_sintheta;
  yc[1] = this_r*sin(this_phi)*this_sintheta;
  zc[1] = this_r*this_costheta;
  TVector3 cq2(xc[1],yc[1],zc[1]);

  this_r = rdDP.GetRandom();
  this_phi = 2.0*pi*gRandom->Rndm();
  this_costheta = 2.0*gRandom->Rndm()-1.0;
  this_sintheta = sqrt(1.0-pow(this_costheta,2));
  xc[2] = this_r*cos(this_phi)*this_sintheta;
  yc[2] = this_r*sin(this_phi)*this_sintheta;
  zc[2] = this_r*this_costheta;
  TVector3 cq3(xc[2],yc[2],zc[2]);

  //hQTheta.Fill(cq1.Theta());
  //hQPhi.Fill(cq1.Phi());
  //hQTheta.Fill(cq2.Theta());
  //hQPhi.Fill(cq2.Phi());
  //hQTheta.Fill(cq3.Theta());
  //hQPhi.Fill(cq3.Phi());

  // Recenter the center-of-mass on the origin in the local coordinate system
  xcom = 0.0;
  ycom = 0.0;
  zcom = 0.0;
  for (int j=0; j<3; j++) {
    xcom += xc[j];
    ycom += yc[j];
    zcom += zc[j];
  }
  xcom = (1.0/3.0)*xcom;
  ycom = (1.0/3.0)*ycom;
  zcom = (1.0/3.0)*zcom;
  //cout << "com: x = " << xcom << ", y = " << ycom << ", z = " << zcom << endl;
  for (int j=0; j<3; j++) {
    xc[j] -= xcom;
    yc[j] -= ycom;
    zc[j] -= zcom;
  }

  // add nucleon coordinates 
  for (int j=0; j<3; j++) {
    quark[j].x = x + xc[j];
    quark[j].y = y + yc[j];
    quark[j].z = z + zc[j];
  }

}


//! distribute 2 quarks within a pion (only a quick test)
void nucleon::DistributeQuarksInPion() {

  double r, theta, phi;
  double xc, yc, zc;

  for (int j=0; j<2; j++) {

      r     = rdpion.GetRandom();
      theta = th.GetRandom();
      phi   = 2.* pi * gRandom->Rndm();
    
      // coordinates in local coordinate system
      xc = r * sin(theta) * cos(phi);
      yc = r * sin(theta) * sin(phi);
      zc = r * cos(theta);

      // add nucleon coordinates 
      quark[j].x = x + xc;
      quark[j].y = y + yc;
      quark[j].z = z + zc;
  }

  // quick solution: set coordinates of third quark to 
  // unreasonably high values --> pion 
  quark[2].x = 10000.;
  quark[2].y = 10000.;
  quark[2].z = 10000.;
     
}


//! Creates a nucleus. Woods-Saxon parameters are taken
//! from parameterization. Same profile for protons and neutrons
nucleus::nucleus(int a_nucleus, int z_nucleus) {
 
  A = a_nucleus;
  Z = z_nucleus;

  // default Woods-Saxon parameters
  switch (A) {
    case 197: ws_radius_p = 6.38;
	      ws_diff_p   = 0.54;
              ws_radius_n = ws_radius_p;
	      ws_diff_n   = ws_diff_p;
              break;
    
    case  63: ws_radius_p = 4.2064;
              ws_diff_p   = 0.5977;
              ws_radius_n = ws_radius_p;
	      ws_diff_n   = ws_diff_p;
	      break;
 
    default:
              // new parameterization 
              // (from textbook: Povh, Rith, Scholz, Zetsche:
              //  Teilchen und Kerne)
              ws_radius_p = 1.07*pow(A,1./3.);
              ws_diff_p   = 0.546;
              ws_radius_n = ws_radius_p;
	      ws_diff_n   = ws_diff_p;
              break; 
  }

  InitNucleonPositions();
  DefineShape();
}


//! Creates a nucleus. Woods-Saxon parameters are explicitely
//! set by the user.
nucleus::nucleus(int a_nucleus, int z_nucleus, 
                 const double& wsr_p, const double& wsd_p,
                 const double& wsr_n, const double& wsd_n) {

  A = a_nucleus; 
  Z = z_nucleus;

  // Woods-Saxon parameters
  // for protons
  ws_radius_p = wsr_p;
  ws_diff_p   = wsd_p;

  // and neutrons
  ws_radius_n = wsr_n;
  ws_diff_n   = wsd_n;

  InitNucleonPositions();
  DefineShape();

}

//! Deallocates used memory
nucleus::~nucleus() {
  delete ws_p;
  delete ws_n;
  delete th;
  delete fDeutDist;
}

//! Defines Woods-Saxon distribution
void nucleus::DefineShape() {

  // probability distribution for protons
  ws_p = new TF1(Form("fp_%p", static_cast<void*>(this)),
                 "x*x/(1+exp((x-[0])/[1]))",0.,20.);
  ws_p->SetParameters(ws_radius_p,ws_diff_p);

  // probability distribution for neutrons
  ws_n = new TF1(Form("fn_%p", static_cast<void*>(this)),
                 "x*x/(1+exp((x-[0])/[1]))",0.,20.);
  ws_n->SetParameters(ws_radius_n,ws_diff_n);

  // probability distribution of theta
  th = new TF1(Form("f2_%p", static_cast<void*>(this)),"sin(x)",0.,pi);

  // For the deuteron: probability distribution for the distance 
  // between the proton and the neutron.
  // This is the square of the Hulthen wave function, see 
  // Hodgson, Nuclear Reactions and Nuclear Structure, p.453, 
  // where the parameters are taken from.
  // double fHulPar1 = 0.23; // 1/fm
  // double fHulPar2 = 1.61; // 1/fm
  
  // try Hulthen parameters from Dave's analysis note (AN165)
  double fHulPar1 = 0.228;  // 1/fm
  double fHulPar2 = 1.18;   // 1/fm

  fDeutDist = new TF1(Form("f3_%p", static_cast<void*>(this)),
    "x*x*([0]*[1]*([0]+[1]))/(6.283185307179586*(pow([0]-[1],2)))"
    "*pow((exp(-[0]*x)-exp(-[1]*x))/x,2)",0.,20.);

  fDeutDist->SetParameters(fHulPar1, fHulPar2);

}

//! Resets spatial coordinates of all nucleons of a nucleus
//! to zero
void nucleus::InitNucleonPositions() {

  x = 0.;
  y = 0.;
  z = 0.;
  for(int i=0; i<A; i++) {
    nucl[i].x     = 0.;
    nucl[i].y     = 0.;
    nucl[i].z     = 0.;
    nucl[i].type  = neutron;
    nucl[i].ncoll = 0;
    for(int j=0; j<3;j++) { 
      nucl[i].quark[j].x = 0; 
      nucl[i].quark[j].y = 0; 
      nucl[i].quark[j].z = 0; 
      nucl[i].quark[j].ncoll_qn = 0; 
      nucl[i].quark[j].ncoll_qq = 0; 
    }
  }

}


//! Return mass number of the nucleus
int nucleus::GetMass() {
  return A;
}

//! Return number of protons
int nucleus::GetProtons() {
  return Z;
}

//! Sets coordinates of the center of the nucleus
void nucleus::SetCoordinates(double xc, double yc, double zc) {
  x = xc;
  y = yc;
  z = zc;
}


//! Distribute nucleons according to the given radial density profile,
//! The nucleons are required to have a minimum distance given by min_dist_nucleons  
void nucleus::DistributeNucleons(const double& min_dist_nucleons) {

  double r, theta, phi, xc, yc, zc;
  double sum_xc = 0.;
  double sum_yc = 0.;

  // maximum and minumum x coordinate, can be used to make code faster
  max_x = 0.;
  min_x = 0.;
  
  int verbose = 0;  
  if (verbose > 10) {
    cout << endl;
    cout << "Entering nucleus::DistributeNucleons !" << endl;
    cout << "--------------------------------------" << endl; 
  }

  // check if we really have a nucleus and not just a single
  // proton or neutron or a deuteron
  if (A > 2) {

    int iNucleusTry = 0;   // number of attempted nucleus creations
    int nd = 0;            // number of already distributed nucleons
    do {
	
      // the first Z nucleons are protons
      if (nd < Z) r = ws_p->GetRandom();
      else r = ws_n->GetRandom();
      
      bool bOverlap;
      int iNucleonTry = 0;

      // sample theta and phi until there is no overlap, however,
      // try at maximum 1000 times
      do {
        
        iNucleonTry++;
        bOverlap = false;          
    
        theta = th->GetRandom();
        phi   = 2.* pi * gRandom->Rndm();
    
        xc = r * sin(theta) * cos(phi);
        yc = r * sin(theta) * sin(phi);
        zc = r * cos(theta);
    
        nucl[nd].x = xc;
        nucl[nd].y = yc;
        nucl[nd].z = zc;  
    
	// check whether the just added nucleon overlaps
	// with already present nucleons
	if (min_dist_nucleons > 0) {
	  for (int i=0; i<nd; i++) {

	    double d_squared = 
	      (nucl[i].x-xc)*(nucl[i].x-xc) 
	      + (nucl[i].y-yc)*(nucl[i].y-yc) 
	      + (nucl[i].z-zc)*(nucl[i].z-zc);

	    if (d_squared < min_dist_nucleons * min_dist_nucleons) {
	      bOverlap = true;
	      break;
	    }  
	  }      
	}
	
        
      } while (bOverlap && iNucleonTry<1000);
    

      // If the last nucleon couldn't be distributed,
      // start assembling the whole nucleus again.
      if (bOverlap) { 
        nd = 0;
        sum_xc = 0.;
        sum_yc = 0.;
        max_x  = 0.;
	min_x  = 0.;
        iNucleusTry++;
      }
      else {
        nd++;
        sum_xc += xc;
        sum_yc += yc;

	if(xc > max_x) max_x = xc;
	if(xc < min_x) min_x = xc;
        
        if (verbose > 10)
          cout << "Nucleon " << nd << ": " << iNucleonTry << " try/tries" 
               << ", r = " << r << endl;
      }
      
    } while (nd < A  && iNucleusTry<1000);
    
    if (nd < A) {
      cout << "nucleus::DistributeHardCoreNucleons: Couldn't Create Nucleus !"
           << endl;
      exit(-1);
    }
    else {

      // shift nucleus in x and y to the actual center of the nucleus
      // and translate to global coordinates
      double mean_xc = sum_xc / A;
      double mean_yc = sum_yc / A;

      for (int i=0; i<A; i++) {
        // add coordinated of center
        nucl[i].x += -mean_xc + x;
        nucl[i].y += -mean_yc + y;
        nucl[i].z += z; 
      }
    
      // also re-center minimum and maximum x coordinate
      max_x += -mean_xc + x;
      min_x += -mean_xc + x;

      // since nucleons are distributed randomly we can define
      // the first Z nucleons as protons, the rest as neutrons
      for (int i=0; i<Z; i++) nucl[i].type = proton;
    }

  }
  
  else if (A == 2) {
 
    // we have a deuteron
 
    double fProtonNeutronDist;
    int   iDeuteronTry = 0;
    int   iDeuteronTryMax = 10000;    

    do {
      iDeuteronTry++;
      fProtonNeutronDist = fDeutDist->GetRandom();
    } while (fProtonNeutronDist < min_dist_nucleons && iDeuteronTry < iDeuteronTryMax); 

    if (iDeuteronTry >= iDeuteronTryMax) {
      cout << "nucleus::DistributeHardCoreNucleons: Couldn't Create Deuteron !"
           << endl;
      exit(-1);
    }
    else {

      // the first nucleon
      double r1     = fProtonNeutronDist / 2.;
      double theta1 = th->GetRandom();
      double phi1   = 2.* pi * gRandom->Rndm();

      // the second nucleon
      double r2     = r1;
      double theta2 = pi - theta1;
      double phi2   = phi1 + pi;
      if (phi2 >= 2*pi) phi2 -= 2*pi; 
    
      // coordinates in global coordinate system
      nucl[0].x = x + (r1 * sin(theta1) * cos(phi1));
      nucl[0].y = y + (r1 * sin(theta1) * sin(phi1));
      nucl[0].z = z + (r1 * cos(theta1));

      nucl[1].x = x + (r2 * sin(theta2) * cos(phi2));
      nucl[1].y = y + (r2 * sin(theta2) * sin(phi2));
      nucl[1].z = z + (r2 * cos(theta2));

    }
  } 

  else {

    // don't distribute a single proton or neutron
    nucl[0].x = x;
    nucl[0].y = y;
    nucl[0].z = z;

    nucl[0].type = proton;
    if (Z == 0) nucl[0].type = neutron;
    
  }

}

//! distribute quarks within nucleons for all nucleons of the nucleus
//! (makes only sense if nucleons have already been distributed)
void nucleus::DistributeQuarks() {
  for(int i=0; i<A; i++) {
    nucl[i].DistributeQuarks();
  }
}


//! a quick test: pion+proton collisions
void nucleus::DistributeQuarksInPion() {
  for(int i=0; i<A; i++) {
    nucl[i].DistributeQuarksInPion();
  }
}


//! Reset the counter for the number of nn-collisions for each 
//! nucleon to zero 
void nucleus::ResetNucleonCollCounter() {
  for (int i=0; i<A; i++) { 
    nucl[i].ncoll = 0;  
    for (int j=0; j<3; j++) nucl[i].quark[j].ncoll_qn = 0;  
    for (int j=0; j<3; j++) nucl[i].quark[j].ncoll_qq = 0;  
  }
}


//! Creates an object that simulates a AA collision
AACollision::AACollision(nucleus* A,nucleus* B) {
  Projectile = A;
  Target     = B;
 
  // default values for switches
  min_dist_nucleons = 0.;
  ZdcCheck          = false;

  // default nucleon-nucleon overlap function = black disk
  NNOverlapFunc = 0;

}

//! minimum distance between to nucleons
void AACollision::SetMinDistNucleons(float d_min) {
  min_dist_nucleons = d_min;
}

//! Switch that controls the neutron loss function used 
//! in the ZDC simulation.
/*! 
The default simulation uses the neutron loss function that 
gave the best agreement with measured ZDC spectra. 
If the check is activated a worse neutron loss function
is used. The neutron loss function describes which fraction
of spectator neutrons is not seen in the ZDC due to
coalescence (formation of deuterons and heavier charged fragments).
*/
void AACollision::SetZdcCheck(bool bc) {
  ZdcCheck = bc;
}

//! Sets the used nucleon-nucelon overlap function.
//! 0 = black disk, 1 = gray disk, 2 = gaussian
void AACollision::SetNNOverlapFunc(int id) {
  NNOverlapFunc = id;
}

//! Sets inelastic nucleon-nucleon collision cross section
void AACollision::SetInelNNCrossSection(const double& sigma_inel_mb) {

  // input: mb  
  // internally used: fm^2

  // translate mb to fm^2
  sigma_nn_inel_fm2 = sigma_inel_mb / 10.;
}

//! Sets total nucleon-nucleon collision cross section
void AACollision::SetTotalNNCrossSection(const double& sigma_tot_mb) {

  // input: mb  
  // internally used: fm^2

  // translate mb to fm^2
  sigma_nn_tot_fm2 = sigma_tot_mb / 10.;
}

//! Sets inelastic quark-quark collision cross section
void AACollision::SetInelQQCrossSection(const double& sigma_qq_inel_mb) {

  // input: mb  
  // internally used: fm^2

  // translate mb to fm^2
  sigma_qq_inel_fm2 = sigma_qq_inel_mb / 10.;
}


//! Sets a cross section for the occurence of hard processes
/*!
The feature was only used as a check to see whether the ratio
Ncoll/sigma somehow depends on the cross section sigma.
As expected, Ncoll/sigma was found to be independent of 
sigma. 
*/
void AACollision::SetHardNNCrossSection(const double& sigma_hard_mb) {

  // input: mb  
  // internally used: fm^2

  // translate mb to fm^2
  sigma_nn_hard_fm2 = sigma_hard_mb / 10.;
}

//! Sets a cross section for the
void AACollision::SetJPsiAbsCrossSection(const double& sigma_jpsi_abs) {

  // input: mb  
  // internally used: fm^2

  // translate mb to fm^2
  sigma_jpsi_abs_fm2 = sigma_jpsi_abs / 10.;
}



//! Set center of mass energy per nn-pair of the AA collision.
/*!
The center of mass energy is needed in the simulation of 
the ZDC response. It is also used to determine the average
charged multiplicity in the BBC acceptance.
*/
void AACollision::SetCMSEnergy(double e) {
  // center of mass energy in GEV
  ecms = e;
}

//! set parameters for negative binomial distribution used 
//! in the simulation of the BBC signal
void AACollision::SetCentralityDetectorNbdParams(const double& mu, const double& k) {
  nbd.SetParameters(mu, k); // Au+Au at 200 GeV
}


//! set power alpha that determines scaling of BBC hit mult. with N_part
void AACollision::SetCentralityDetectorMultScalingPower(const double& a) {
  alpha = a;
}

//! This function decides whether a nucleon-nucleon collision
//! takes place or not. 
/*! Three different nn-overlap function are implemented:
    black disk, gray disk and a gaussian overlap function.
    The overlap function gives, as a function of the nucleon-
    nucleon impact parameter, the probability that a nucleon-
    nucleon collision takes place. It is normalized such that
    the area integral over the overlap function gives the total
    inelastic nucleon-nucleon cross section.
 */
inline bool AACollision::NNCollision(const double& dxy2) {

  switch(NNOverlapFunc) {

  case 0: {          // black disk   
    return (dxy2 < sigma_nn_inel_fm2/pi);
  }
  
  case 1: {          // gray disk
    if (dxy2 < sigma_nn_tot_fm2/pi) {
      double prob = sigma_nn_inel_fm2/sigma_nn_tot_fm2;
      if (gRandom->Rndm() <= prob) return true;
      else return false;          
    }
    else return false;
  }

  case 2: {          // gaussian overlap function
    double prob = 1.-pow(1-fGausOvlP1*exp(-fGausOvlP2*dxy2),2);

    if (gRandom->Rndm() <= prob) return true;
    else return false;          
  }

  default: 
    cout << "AACollision::NNCollision: overlap function not specified" << endl;
    exit(-1);

  } 

};


//! condition for quark-nucleon collision
bool AACollision::NucleonQuarkCollision(const double& dxy2quark) {
  return (dxy2quark < sigma_nn_inel_fm2/pi/3.);
};


//! condition for quark-quark collision
bool AACollision::QuarkQuarkCollision(const double& dxy2quark) {
  // const double sigma_qq_fm2 = 9.36 / 10.; // qq-cs of 9.36 fm yields pp cs of 42 mb
  // const double sigma_qq_fm2 = sigma_nn_inel_fm2 / 9.;
  // const double sigma_qq_fm2 = 42./9./ 10.;
  return (dxy2quark < sigma_qq_inel_fm2 / pi);
};


//! This function simulates the collision of two nuclei
//! and counts Npart and Ncoll.
int AACollision::Collide() {

  double dxy2, dxy2quark;

  // reset counters
  NpartProj        = 0;
  NpartTarg        = 0;
  Npart            = 0;
  NpartQuarkProjQN = 0;
  NpartQuarkTargQN = 0;
  NpartQuarkQN     = 0;
  NpartQuarkProjQQ = 0;
  NpartQuarkTargQQ = 0;
  NpartQuarkQQ     = 0;
  Ncoll            = 0; 
  NcollQQ          = 0; 
  NcollHard        = 0;
  NcollHardSurv    = 0;
  NSumSubsColl     = 0;

  // array for collisions which create a J/Psi for later evaluation of 
  // J/Psi survival probability
  const int NcollHardMax = 10000;
  jpsi_coll jpc[NcollHardMax];  

  // Reset counters of the two nuclei
  Target->ResetNucleonCollCounter();
  Projectile->ResetNucleonCollCounter();

  Target->DistributeNucleons(min_dist_nucleons);
  Projectile->DistributeNucleons(min_dist_nucleons);

  // distribute quarks (if desired)   
  if (sigma_qq_inel_fm2 >=0 ) {
    Target->DistributeQuarks();
    Projectile->DistributeQuarks();
    // Projectile->DistributeQuarksInPion();  // a quick test
  }

  // for performance reasons one can try to avoid the two nested loops
  // over the nucleons for collisions with larger impact parameters for
  // which x_min projectile is much larger than x_max target
  bool bUseMaximumAllowdDist = true;
  float d_int_max = 3.0; // fm, maximum distance 

  if (bUseMaximumAllowdDist && (Projectile->min_x - Target->max_x) > d_int_max ) return 0;

  for (int ip=0; ip<Projectile->GetMass(); ip++) {

    // in order to save CPU time check whether a collision is at all possible for this 
    // projectile nucleon
    if (bUseMaximumAllowdDist && (Projectile->nucl[ip].x > Target->max_x + d_int_max)) continue;

    for (int it=0; it<Target->GetMass(); it++) {

      // in order to save CPU time check whether a collision is at all possible for this 
      // target nucleon
      if (bUseMaximumAllowdDist && (Target->nucl[it].x < Projectile->min_x - d_int_max)) continue;
      
      // squared transverse distance of nucleons
      float dx = Projectile->nucl[ip].x - Target->nucl[it].x;
      float dy = Projectile->nucl[ip].y - Target->nucl[it].y;

      // save CPU time
      if (bUseMaximumAllowdDist && (dx > d_int_max || dy > d_int_max)) continue;

      dxy2 = dx*dx + dy*dy;

      // check if there is a nn collision
      if (NNCollision(dxy2)) {
        Ncoll++; 
        Projectile->nucl[ip].ncoll++;
        Target->nucl[it].ncoll++;

      } 


      // calculation of quark participants and collisions (if desired)
      if (sigma_qq_inel_fm2 > 0) {
	
        //
        // Method 1: quark-nucleon collisions
        // 

	// check for quark participants in nucleon from target nucleus
	for (int j=0; j<3; j++) {

	  float dx = Projectile->nucl[ip].x - Target->nucl[it].quark[j].x;
	  float dy = Projectile->nucl[ip].y - Target->nucl[it].quark[j].y;
	  dxy2quark = dx*dx + dy*dy;

	  if (NucleonQuarkCollision(dxy2quark)) Target->nucl[it].quark[j].ncoll_qn++; 
	}

	// check for quark participants in nucleon from projectile nucleus
	for (int j=0; j<3; j++) {

	  float dx = Projectile->nucl[ip].quark[j].x - Target->nucl[it].x;
	  float dy = Projectile->nucl[ip].quark[j].y - Target->nucl[it].y;
	  dxy2quark = dx*dx + dy*dy;

	  if (NucleonQuarkCollision(dxy2quark)) Projectile->nucl[ip].quark[j].ncoll_qn++; 
	}


        //
        // Method 2: quark-quark collisions
        // 

	// check for quark-quark interaction
	for (int jp=0; jp<3; jp++) {
	  for (int jt=0; jt<3; jt++) {

	    float dx = Projectile->nucl[ip].quark[jp].x - Target->nucl[it].quark[jt].x;
	    float dy = Projectile->nucl[ip].quark[jp].y - Target->nucl[it].quark[jt].y;

	    dxy2quark = dx*dx + dy*dy;
	      
	    if (QuarkQuarkCollision(dxy2quark)) { 
	      NcollQQ++;
	      Projectile->nucl[ip].quark[jp].ncoll_qq++; 
	      Target->nucl[it].quark[jt].ncoll_qq++; 
	    }
	  }
	}

      }


      // check if there was a collisions with very small cross section
      // (only black disk cross section here)
      if (dxy2 < sigma_nn_hard_fm2/pi) {
 
        if (NcollHard < NcollHardMax) {
          jpc[NcollHard].ip = ip;
          jpc[NcollHard].it = it;
          jpc[NcollHard].x  = (Projectile->nucl[ip].x + Target->nucl[it].x) / 2.;
          jpc[NcollHard].y  = (Projectile->nucl[ip].y + Target->nucl[it].y) / 2.;
    
          NcollHard++;
	}
        else {
          cout << "WARNING: counter for collisions which create a J/Psi out of bounds: "
               << "NCollHard = " << NcollHard << endl;
          cout << "J/Psi survival probability will be useless !!!" << endl;
	}
      }

    }
  }

  // get number of participants
  for (int ip=0; ip<Projectile->A; ip++) {

    // nucleon paricipants (projectile)
    if (Projectile->nucl[ip].ncoll != 0) {
    
      // for calculation of pathlength L  
      NSumSubsColl += int(Projectile->nucl[ip].ncoll * (Projectile->nucl[ip].ncoll - 1)/2.);

      Projectile->part[NpartProj] = &(Projectile->nucl[ip]);
      Part[Npart] = &(Projectile->nucl[ip]);
      Npart++;
      NpartProj++;
    }

    // quark participants (projectile)
    for (int j=0; j<3; j++) { 
      if (Projectile->nucl[ip].quark[j].ncoll_qn != 0) NpartQuarkProjQN++;
      if (Projectile->nucl[ip].quark[j].ncoll_qq != 0) NpartQuarkProjQQ++;
    }
  }

  for (int it=0; it<Target->A; it++) {

    // nucleon paricipants (target)
    if (Target->nucl[it].ncoll != 0) { 

      // for calculation of pathlength L  
      NSumSubsColl += int(Target->nucl[it].ncoll * (Target->nucl[it].ncoll - 1)/2.);

      Target->part[NpartTarg] = &(Target->nucl[it]);
      Part[Npart] = &(Target->nucl[it]);
      Npart++;
      NpartTarg++;
    }

    // quark participants (target)
    for (int j=0; j<3; j++) { 
      if (Target->nucl[it].quark[j].ncoll_qn != 0) NpartQuarkTargQN++;
      if (Target->nucl[it].quark[j].ncoll_qq != 0) NpartQuarkTargQQ++;
    }


  }

  // calculate eccentricity
  if (Npart > 0) CalcEccentricityAndArea();

  // constituent Quark participants   
  NpartQuarkQN = NpartQuarkProjQN + NpartQuarkTargQN;
  NpartQuarkQQ = NpartQuarkProjQQ + NpartQuarkTargQQ;

  //
  // determine how many of the created J/Psi survive
  //

  // negative absorption cross means: skip this part to save CPU time
  if (sigma_jpsi_abs_fm2 >= 0) {

    for (int ijpc=0; ijpc < NcollHard; ijpc++) {
  
      bool bAbsorbed = false;
      
      // z position of this hard interaction
      double z_pos_hard = Projectile->nucl[jpc[ijpc].ip].z;

      // check Projectile
      for (int ip=0; ip<Projectile->A; ip++) {

	if (jpc[ijpc].ip != ip && Projectile->nucl[ip].z < z_pos_hard) {

	  // squared transverse distance of nucleon and J/Psi
	  float dx = Projectile->nucl[ip].x - jpc[ijpc].x;
	  float dy = Projectile->nucl[ip].y - jpc[ijpc].y;
	  dxy2 = dx*dx + dy*dy;

	  if (dxy2 < sigma_jpsi_abs_fm2/pi) {
	    bAbsorbed = true;
	    break;  
	  }

	}
      }

      if (!bAbsorbed) { 
 
	// z position of this hard interaction
	double z_pos_hard = Target->nucl[jpc[ijpc].it].z;

	// check Target
	for (int it=0; it<Target->A; it++) {

	  if (jpc[ijpc].it != it && Target->nucl[it].z > z_pos_hard) {

	    // squared transverse distance of nucleon and J/Psi
	    float dx = Target->nucl[it].x - jpc[ijpc].x;
	    float dy = Target->nucl[it].y - jpc[ijpc].y;
	    dxy2 = dx*dx + dy*dy;
	    
	    if (dxy2 < sigma_jpsi_abs_fm2/pi) {
	      bAbsorbed = true;
	      break;  
	    }

	  }
	}
      } 

      if (!bAbsorbed) NcollHardSurv++;

    }

  }

  return (Ncoll == 0) ? 0 : 1; 
}

//! This function calculates the eccentricity and the overlap area
//! of the participating nucleons in the transverse plane.
void AACollision::CalcEccentricityAndArea() {

  double mean_x   = 0.;
  double mean_y   = 0.;
  double mean_x2  = 0.;
  double mean_y2  = 0.;
  double mean_xy  = 0.;

  for (int iPart=0; iPart<Npart; iPart++) { 
    float x = Part[iPart]->x;
    float y = Part[iPart]->y;
    mean_x  += x;
    mean_y  += y;
    mean_x2 += x*x;
    mean_y2 += y*y;
    mean_xy += x*y;
  }

  // calculate <x>, <y>, <x^2>, <y^2>
  mean_x /= Npart;
  mean_y /= Npart;
  mean_x2 /= Npart;
  mean_y2 /= Npart;
  mean_xy /= Npart;

  // sigmas
  double sig_x_2  = mean_x2 - mean_x * mean_x;
  double sig_y_2  = mean_y2 - mean_y * mean_y;
  double sig_xy = mean_xy - mean_x * mean_y; 
   
  // standard eccentricity
  double EccStandardNum = sig_y_2 - sig_x_2;
  double EccDen = sig_y_2 + sig_x_2;  
  if (EccDen != 0) EccStandard = EccStandardNum/EccDen;
  else             EccStandard = -9999.; 

  // participant eccentricity
  double EccPartTmp1 = 
      (sig_y_2 - sig_x_2)*(sig_y_2 - sig_x_2) + 4*sig_xy*sig_xy;
  if (EccDen != 0 && EccPartTmp1>=0) EccPart = sqrt(EccPartTmp1) / EccDen;

  // -----------------------------------------------------------
  // overlap area
  // -----------------------------------------------------------

  // from width in x and y of the Npart distribution
  OverlapArea = pi * sqrt(sig_x_2 * sig_y_2); 

  // and, alternatively, just from the overlap area of two discs with radius R
  // for the formula, see 
  // http://mathworld.wolfram.com/Circle-CircleIntersection.html
  
  // take weighted average of proton and neutron radius
  double wt = Target->Z / Target->A;
  double wp = Projectile->Z / Projectile->A;

  double r = wt * Target->ws_radius_p + (1-wt) * Target->ws_radius_n;
  double R = wp * Projectile->ws_radius_p + (1-wp) * Projectile->ws_radius_n;

  // make sure that R is the radius of the larger disk
  if (r > R) {
      double tmp = R;
      R = r;
      r = tmp;
  }

  if (b >= r+R) {
      // impact parameter larger than sum of the two radii: no overlap
      OverlapAreaGeo = 0.;
  }
  else if (b <= R-r) {
      // smaller disk (radius r) completely inside larger disk
      OverlapAreaGeo = pi*r*r;
  }
  else {
      OverlapAreaGeo = 
	  r*r * acos((b*b + r*r - R*R)/(2.*b*r)) + 
	  R*R * acos((b*b - r*r + R*R)/(2.*b*R)) -
	  0.5 * sqrt((-b+r+R)*(b+r-R)*(b-r+R)*(b+r+R));
  }      


};

//! Returns the standard eccentricity
double AACollision::GetEccStandard() {
  return EccStandard;
};

//! Returns the participant eccentricity
double AACollision::GetEccPart() {
  return EccPart;
};


//! Returns overlap area in the transverse plane
double AACollision::GetOverlapArea() {
  return OverlapArea;
};


//! Returns overlap area in the transverse plane calculated as overlap area of two disks
double AACollision::GetOverlapAreaGeo() {
  return OverlapAreaGeo;
};


//! Initialize parameters for Gaussian NN overlap function
void AACollision::InitGausOvlPara() {

  // Define parameters for Gaussian NN overlap function.
  // We leave the width of the overlapfunction constant and
  // change the absolute normalization according to the 
  // selected inelastic NN cross section. This recipe fails 
  // for large cross sections (LHC?). In this case, one would 
  // have to increase the width of the overlap function (fGausOvlP2)

  // width of Gaussian overlap function
  fGausOvlP2  = 0.89; // fm^2

  // calculate first parameter so that integral corresponds 
  // to total inelastic cross section 
  double fTmp = 4. - sigma_nn_inel_fm2 * fGausOvlP2 * 2. / pi;
  if (fTmp > 0. && fTmp < 4.) {
    fGausOvlP1 = 2. - sqrt(fTmp);
  }
  else {
    cout << "AACollision::InitGausOvlPara: Couldn't initialize parameters ..." << endl;
    exit(-1);
  }
  // cout << "fGausOvlP1 = " << fGausOvlP1 << ", fGausOvlP2 = " << fGausOvlP2 << endl;
};

//! Sets the impact parameter for the AA collision.
void AACollision::SetImpactParameter(const double& ImpactPara) {
  b = ImpactPara;
  Projectile->SetCoordinates(b/2.,0.,-30.);
  Target->SetCoordinates(-b/2.,0.,0.);
}

//! Returns the AA impact parameter
double AACollision::GetImpactParameter() {
  return b;
}

//! Returns Npart and Ncoll
void AACollision::GetNpartNcoll(int& npproj, int& nptarg, 
                                int& nc, int& nchard, 
				int& npquarkproj_qn, int& npquarktarg_qn,
				int& npquarkproj_qq, int& npquarktarg_qq, 
                                int& ncoll_qq, int& nchardsurv, int& nsubs) {
  npproj         = NpartProj;
  nptarg         = NpartTarg;
  nc             = Ncoll;
  nchard         = NcollHard;
  npquarkproj_qn = NpartQuarkProjQN;
  npquarktarg_qn = NpartQuarkTargQN;
  npquarkproj_qq = NpartQuarkProjQQ;
  npquarktarg_qq = NpartQuarkTargQQ;
  ncoll_qq       = NcollQQ;

  nchardsurv     = NcollHardSurv;
  nsubs          = NSumSubsColl;
}


//! returns impact parameter of the i-th target participant 
double AACollision::GetImpactParTargPart(int iPart) {

  if (iPart >= 0 && iPart < NpartTarg) {

    // coordinates of the nucleon
    double xNucleon = Target->part[iPart]->x;
    double yNucleon = Target->part[iPart]->y;

    // coordinates of the projectile nucleus
    double xNucleus = Projectile->x;
    double yNucleus = Projectile->y;

    double bNucleon = sqrt((yNucleon - yNucleus) * (yNucleon - yNucleus) +
                          (xNucleon - xNucleus) * (xNucleon - xNucleus));
  
    return bNucleon;
  }
  else {
    // cout << "Warning:: GetImpactParTargPart: out of range, iPart = " 
    //      << iPart << endl;
    return -1;
  }
}


//! returns impact parameter of the i-th target participant 
double AACollision::GetImpactParProjPart(int iPart) {

  if (iPart >= 0 && iPart < NpartProj) {

    // coordinates of the nucleon
    double xNucleon = Projectile->part[iPart]->x;
    double yNucleon = Projectile->part[iPart]->y;

    // coordinates of the target nucleus
    double xNucleus = Target->x;
    double yNucleus = Target->y;

    double bNucleon = sqrt((yNucleon - yNucleus) * (yNucleon - yNucleus)+
                          (xNucleon - xNucleus) * (xNucleon - xNucleus));
  
    return bNucleon;
  }
  else {
    // cout << "Warning:: GetImpactParProjPart: out of range, iPart = " 
    //      << iPart << endl;
    return -1;
  }
}


//! Returns the value of the simulated centrality variable (e.g. Q_BBC or N_PC1).
//! This quantity is obtained by sampling the NBD several times, as determined 
//! by Npart^alpha 
double AACollision::GetNhitsFromNBD() {

  // Allow non-linear scaling of BBC hit multiplicity with N_part:
  // Map Npart on N_cluster ~ N_part^alpha and sample NBD distribution
  // N_cluster times. Linear scaling with N_part ist then special case 
  // alpha = 1

  double nHits = 0;
  double npart = NpartProj+NpartTarg;

  TRandom3 ra;
  int samp = 0;
  int samp1 = (int) pow((double) npart, alpha);
  double prob = pow((double) npart, alpha) - (double) samp1;
  if (ra.Rndm() < prob) samp = samp1 + 1; // This will help smear rounding problems 
  else samp = samp1;
  for (int i=0; i < samp; i++) {
    nHits += nbd.getRandom();
  }

  //double nClus = pow(NpartProj+NpartTarg, alpha) + 0.5;
  //for (int i=0; i < nClus; i++) {
  //  nHits += nbd.getRandom();
  //}

  return nHits;

} 

ClassImp(GlauberCalculation)
void GlauberCalculation::PrintParameters() {

  cout << ">>> A_Nucleus1:                                 " << A_Nucleus1 << endl;
  cout << ">>> Z_Nucleus1:                                 " << Z_Nucleus1 << endl;
  cout << ">>> A_Nucleus2:                                 " << A_Nucleus2 << endl;
  cout << ">>> Z_Nucleus2:                                 " << Z_Nucleus2 << endl;
  cout << ">>> Woods-Saxon radius nucleus1, protons (fm):  " << ws_radius_p_1 << endl;
  cout << ">>> Woods-Saxon diff. nucleus1, protons (fm):   " << ws_diff_p_1 << endl;
  cout << ">>> Woods-Saxon radius nucleus1, neutrons (fm): " << ws_radius_n_1 << endl;
  cout << ">>> Woods-Saxon diff. nucleus1, neutrons (fm):  " << ws_diff_n_1 << endl;
  cout << ">>> Woods-Saxon radius nucleus2, protons (fm):  " << ws_radius_p_2 << endl;
  cout << ">>> Woods-Saxon diff. nucleus2, protons (fm):   " << ws_diff_p_2 << endl;
  cout << ">>> Woods-Saxon radius nucleus2, neutrons (fm): " << ws_radius_n_2 << endl;
  cout << ">>> Woods-Saxon diff. nucleus2, neutrons (fm):  " << ws_diff_n_2 << endl;
  cout << ">>> bmin (fm):                                  " << bmin << endl;  
  cout << ">>> bmax (fm):                                  " << bmax << endl;
  cout << ">>> cms-energy (GeV):                           " << cmsEnergy << endl;
  cout << ">>> inel. nn x-section (mb):                    " << sginel << endl;
  cout << ">>> total nn x-section (mb):                    " << sgtot << endl;
  cout << ">>> inel qq x-section (mb):                     " << sginel_qq << endl;
  cout << ">>> J/Psi abs. x-section (mb):                  " << sg_jpsi_abs << endl;

  switch (int(nnOverlapFunc)) {
  case 0:
      cout << ">>> nn overlap function:                        black disk" << endl;
      break;
  case 1:
      cout << ">>> nn overlap function:                        gray disk" << endl;
      break;
  case 2:
      cout << ">>> nn overlap function:                        gaussian" << endl;
      break;
  } 


  if (min_dist_nucleons > 0) { 
    cout << ">>> Nucleons with hard core:                    yes, d_min = " << min_dist_nucleons << endl;
  }
  else { 
    cout << ">>> Nucleons with hard core:                    no" << endl;
  }

  if (ZdcCheck != 0) { 
    cout << ">>> ZdcCheck:                                   yes" << endl;
  }
  else { 
    cout << ">>> ZdcCheck:                                   no" << endl;
  }

  cout << ">>> NBD parameter mu:                           " << nbd_mu << endl;
  cout << ">>> NBD parameter k:                            " << nbd_k << endl;
  cout << ">>> Npart scaling power alpha:                  " << alpha << endl;

  cout << ">>> output file:                                " << sfout << endl;
  cout << ">>> comment:                                    " << sComment << endl;
  cout << endl;
 
}

// Calculate the total inelastic cross section
double GlauberCalculation::GetTotXSectnn() const
{
   return (1.*fNnnevents/fNeventCount)*TMath::Pi()*bmax*bmax/100;
}

double GlauberCalculation::GetTotXSectnnErr() const
{
   return GetTotXSectnn()/TMath::Sqrt((Double_t)fNnnevents) * 
      TMath::Sqrt(Double_t(1.-fNnnevents/fNeventCount));
}

double GlauberCalculation::GetTotXSectqq() const
{
   return (1.*fNqqevents/fNeventCount)*TMath::Pi()*bmax*bmax/100;
}

double GlauberCalculation::GetTotXSectqqErr() const
{
   return GetTotXSectqq()/TMath::Sqrt((Double_t)fNqqevents) * 
      TMath::Sqrt(Double_t(1.-fNqqevents/fNeventCount));
}

double GlauberCalculation::GetTotXSectqn() const
{
   return (1.*fNqnevents/fNeventCount)*TMath::Pi()*bmax*bmax/100;
}

double GlauberCalculation::GetTotXSectqnErr() const
{
   return GetTotXSectqn()/TMath::Sqrt((Double_t)fNqnevents) * 
      TMath::Sqrt(Double_t(1.-fNqnevents/fNeventCount));
}



void GlauberCalculation::FillPars() {

  hGlauberPars.SetBinContent(1,A_Nucleus1);
  hGlauberPars.GetXaxis()->SetBinLabel(1,"A_Nucleus1");

  hGlauberPars.SetBinContent(2,Z_Nucleus1);
  hGlauberPars.GetXaxis()->SetBinLabel(2,"Z_Nucleus1");

  hGlauberPars.SetBinContent(3,A_Nucleus2);
  hGlauberPars.GetXaxis()->SetBinLabel(3,"A_Nucleus2");

  hGlauberPars.SetBinContent(4,Z_Nucleus2);
  hGlauberPars.GetXaxis()->SetBinLabel(4,"Z_Nucleus2");

  hGlauberPars.SetBinContent(5,ws_radius_p_1);
  hGlauberPars.GetXaxis()->SetBinLabel(5,"ws_radius_p_1");

  hGlauberPars.SetBinContent(6,ws_diff_p_1);
  hGlauberPars.GetXaxis()->SetBinLabel(6,"ws_diff_p_1");

  hGlauberPars.SetBinContent(7,0.); // for future use
  hGlauberPars.GetXaxis()->SetBinLabel(7,"ws_3rdpar_p_1");

  hGlauberPars.SetBinContent(8,ws_radius_n_1);
  hGlauberPars.GetXaxis()->SetBinLabel(8,"ws_radius_n_1");

  hGlauberPars.SetBinContent(9,ws_diff_n_1);
  hGlauberPars.GetXaxis()->SetBinLabel(9,"ws_diff_n_1");

  hGlauberPars.SetBinContent(10,0.); // for future use
  hGlauberPars.GetXaxis()->SetBinLabel(10,"ws_3rdpar_n_1");

  hGlauberPars.SetBinContent(11,ws_radius_p_2);
  hGlauberPars.GetXaxis()->SetBinLabel(11,"ws_radius_p_2");

  hGlauberPars.SetBinContent(12,ws_diff_p_2);
  hGlauberPars.GetXaxis()->SetBinLabel(12,"ws_diff_p_2");

  hGlauberPars.SetBinContent(13,0.); // for future use
  hGlauberPars.GetXaxis()->SetBinLabel(13,"ws_3rdpar_p_2");

  hGlauberPars.SetBinContent(14,ws_radius_n_2);
  hGlauberPars.GetXaxis()->SetBinLabel(14,"ws_radius_n_2");

  hGlauberPars.SetBinContent(15,ws_diff_n_2);
  hGlauberPars.GetXaxis()->SetBinLabel(15,"ws_diff_n_2");

  hGlauberPars.SetBinContent(16,0.); // for future use
  hGlauberPars.GetXaxis()->SetBinLabel(16,"ws_3rdpar_n_2");

  hGlauberPars.SetBinContent(17,bmin);
  hGlauberPars.GetXaxis()->SetBinLabel(17,"bmin");

  hGlauberPars.SetBinContent(18,bmax);
  hGlauberPars.GetXaxis()->SetBinLabel(18,"bmax");

  hGlauberPars.SetBinContent(19,cmsEnergy);
  hGlauberPars.GetXaxis()->SetBinLabel(19,"cmsEnergy");

  hGlauberPars.SetBinContent(20,sginel);
  hGlauberPars.GetXaxis()->SetBinLabel(20,"sginel");

  hGlauberPars.SetBinContent(21,sgtot);
  hGlauberPars.GetXaxis()->SetBinLabel(21,"sgtot");

  hGlauberPars.SetBinContent(22,sginel_qq);
  hGlauberPars.GetXaxis()->SetBinLabel(22,"sginel_qq");

  hGlauberPars.SetBinContent(23,sg_jpsi_abs);
  hGlauberPars.GetXaxis()->SetBinLabel(23,"sg_jpsi_abs");

  hGlauberPars.SetBinContent(24,sg_jpsi_abs);
  hGlauberPars.GetXaxis()->SetBinLabel(24,"sg_jpsi_abs");

  hGlauberPars.SetBinContent(25,nnOverlapFunc);
  hGlauberPars.GetXaxis()->SetBinLabel(25,"nnOverlapFunc");

  hGlauberPars.SetBinContent(26,min_dist_nucleons);
  hGlauberPars.GetXaxis()->SetBinLabel(26,"min_dist_nucleons");

  hGlauberPars.SetBinContent(27,ZdcCheck);
  hGlauberPars.GetXaxis()->SetBinLabel(27,"ZdcCheck");

  hGlauberPars.SetBinContent(28,nbd_mu);
  hGlauberPars.GetXaxis()->SetBinLabel(28,"nbd_mu");

  hGlauberPars.SetBinContent(29,nbd_k);
  hGlauberPars.GetXaxis()->SetBinLabel(29,"nbd_k");

  hGlauberPars.SetBinContent(30,alpha);
  hGlauberPars.GetXaxis()->SetBinLabel(30,"alpha");

  hGlauberPars.SetTitle(sComment.c_str());
}


void GlauberCalculation::Run() {


  cout << ">>> ------------------- " << endl;
  cout << ">>> Glauber calculation:" << endl;
  cout << ">>> --------------------" << endl;

  // define target and projectile nucleus
  nucleus* A;
  if (ws_radius_p_1 == 0 &&  ws_diff_p_1 == 0 && ws_radius_n_1 == 0 && ws_diff_n_1 == 0) {
    // take geometry parameters from default parameterization
    A = new nucleus((int)A_Nucleus1,(int)Z_Nucleus1);
  }
  else {
    // set geometry parameters 
    A = new nucleus((int)A_Nucleus1,(int)Z_Nucleus1,
		    ws_radius_p_1,ws_diff_p_1,ws_radius_n_1,ws_diff_n_1);
  }

  nucleus* B;
  if (ws_radius_p_2 == 0 &&  ws_diff_p_2 == 0 && ws_radius_n_2 == 0 && ws_diff_n_2 == 0) {
    // take geometry parameters from default parameterization
    B = new nucleus((int)A_Nucleus2,(int)Z_Nucleus2);
  }
  else {
    // set geometry parameters 
    B = new nucleus((int)A_Nucleus2,(int)Z_Nucleus2,
		    ws_radius_p_2,ws_diff_p_2,ws_radius_n_2,ws_diff_n_2);
  }

  // check impact parameter range
  if (bmin > bmax) {
    cout << "error: bmin > bmax" << endl;
    exit(-1);
  }

  // function for impact parameter sampling
  TF1* fImpact = new TF1("fImpact","x",bmin,bmax);  

  // define new collision
  AACollision* c = new AACollision(A,B);

  // cms energy
  c->SetCMSEnergy(cmsEnergy); 

  // cross sections
  c->SetInelNNCrossSection(sginel);
  c->SetTotalNNCrossSection(sgtot);
  c->SetInelQQCrossSection(sginel_qq);

  // J/Psi absorption cross section
  c->SetJPsiAbsCrossSection(sg_jpsi_abs);

  // the switches that specify details of the simulation
  c->SetNNOverlapFunc((int)nnOverlapFunc);
 
  if (int(nnOverlapFunc) == 2) c->InitGausOvlPara(); // only works if NN cross section is defined 

  c->SetMinDistNucleons(min_dist_nucleons);

  if (ZdcCheck != 0) { 
    c->SetZdcCheck(true);
  }
  else { 
    c->SetZdcCheck(false);
  }

  // parameters for negative binomial distribution used in 
  // the simulation of  the signal of a centrality detector
  c->SetCentralityDetectorNbdParams(nbd_mu, nbd_k);

  // power alpha that determines the scaling of the BBC hit 
  // multiplicity with N_part
  c->SetCentralityDetectorMultScalingPower(alpha);
 
  // set cross-section for hard processes 
  // (not really needed, just a check)
  // c->SetHardNNCrossSection(40./100.);
  c->SetHardNNCrossSection(5.);  // 5 mb

  // open new root file 
  TFile* myfile = new TFile(sfout.c_str(),"RECREATE");

  // book some histograms
  TH1F* hImpactAll = new TH1F("hImpactAll","Impact parameter (all collisions)",
                              2000,-0.005,19.995);
  TH1F* hImpactIn  = new TH1F("hImpactIn","Impact parameter (Ncoll >= 1)",
	                      2000,-0.005,19.995);
  TH1F* hImpactIn_qn  = new TH1F("hImpactIn_qn","Impact parameter (Ncoll,qq >= 1)",
	                      2000,-0.005,19.995);
  TH1F* hImpactIn_qq  = new TH1F("hImpactIn_qq","Impact parameter (Ncoll,qq >= 1)",
	                      2000,-0.005,19.995);
  TH1F* hNpartvsb  = new TH1F("hNpartvsb","N?part! vs. b",
                              2000,-.005,19.995);
  TH1F* hNpart     = new TH1F("hNpart","dN/dN?part! (Ncoll >= 1)",
                              500,-0.5,499.5);
  TH1F* hNcollvsb  = new TH1F("hNcollvsb","N?coll! vs. b",
                              2000,-.005,19.995);
  TH1F* hNcoll     = new TH1F("hNcoll","dN/dN?coll! (Ncoll >= 1)",
                              1000,-0.5,999.5);


  int       icount = 0;

  // define number of reactions to simulate 
  const int nAAColl = int(fNevents);
  const int nPrint  = int(fNprint);

  // Initialize number of events with interactions
  fNnnevents = 0.0;
  fNqqevents = 0.0;
  fNqnevents = 0.0;

  Int_t        npart;
  Int_t        npquark_qq;
  Int_t        npquark_qn;

  // variables which are written into tree
  Double_t     b;                 // impact parameter
  Int_t        npartproj;         // number of projectile participants
  Int_t        nparttarg;         // number of target participants
  Int_t        ncoll;             // number of inelastic nucleon-nucleon collisions
  Int_t        ncoll_qq;             // number of inelastic quark-quark collisions
  Int_t        ncollhard;         // number of hard (sigma_hard << sigma_inel) NN collisions
  Int_t        npquarkproj_qn;       // number of quark participants (projectile)
  Int_t        npquarktarg_qn;       // number of quark participants (target)
  Int_t        npquarkproj_qq;       // number of quark participants (projectile)
  Int_t        npquarktarg_qq;       // number of quark participants (target)
  Int_t        ncollhardsurv;     // ...
  Int_t        nsubs;             // needed for calculation of J/Psi path length
  Double_t     nHitsNBD;          // number of hits of centrality variable (e.g. BBC or PC1)
  Double_t     ecc_stand;         // standard eccentricity 
  Double_t     ecc_part;          // participant eccentricity 
  Double_t     OverlapArea;       // overlap area
  Double_t     OverlapAreaGeo;    // overlap area calculated as overlap of two disks

  // define output tree  TTree* gl = new TTree("gl","Glauber tree");
  TTree* gl = new TTree("gl","Glauber tree");  

  gl->Branch("b",  &b,  "b/D");
  gl->Branch("npartproj", &npartproj,  "npartproj/I");
  gl->Branch("nparttarg", &nparttarg,  "nparttarg/I");
  gl->Branch("ncoll", &ncoll,  "ncoll/I");
  gl->Branch("ncoll_qq", &ncoll_qq,  "ncoll_qq/I");
  gl->Branch("ncollhard", &ncollhard,  "ncollhard/I");
  gl->Branch("ncollhardsurv", &ncollhardsurv,  "ncollhardsurv/I");
  gl->Branch("npquarkproj_qn", &npquarkproj_qn,  "npquarkproj_qn/I");
  gl->Branch("npquarktarg_qn", &npquarktarg_qn,  "npquarktarg_qn/I");
  gl->Branch("npquarkproj_qq", &npquarkproj_qq,  "npquarkproj_qq/I");
  gl->Branch("npquarktarg_qq", &npquarktarg_qq,  "npquarktarg_qq/I");
  gl->Branch("nsubs", &nsubs,  "nsubs/I");
  gl->Branch("nhitsnbd", &nHitsNBD,  "nhitsnbd/D");
  gl->Branch("ecc_stand", &ecc_stand, "ecc_stand/D");
  gl->Branch("ecc_part", &ecc_part, "ecc_part/D");
  gl->Branch("area", &OverlapArea, "area/D");
  gl->Branch("area_geo", &OverlapAreaGeo, "area_geo/D");

  //
  // A+A collision loop
  //
  while (icount < nAAColl) {
    //for (int i=0; i<nAAColl; i++) {

    //
    // simulate collision
    //
    
    // get impact parameter b, allow bmim == bmax == b
    if (bmin != bmax) {
      b = fImpact->GetRandom();
    }
    else {
      b = bmin;
    }

    c->SetImpactParameter(b);
    c->Collide();
    c->GetNpartNcoll(npartproj, nparttarg, ncoll, ncollhard, 
		     npquarkproj_qn, npquarktarg_qn, npquarkproj_qq, npquarktarg_qq, 
		     ncoll_qq, ncollhardsurv, nsubs);
    npart   = npartproj + nparttarg;
    npquark_qn = npquarkproj_qn + npquarktarg_qn; 
    npquark_qq = npquarkproj_qq + npquarktarg_qq; 

    // eccentricities
    ecc_stand = c->GetEccStandard();
    ecc_part = c->GetEccPart();
    
    OverlapArea = c->GetOverlapArea();
    OverlapAreaGeo = c->GetOverlapAreaGeo();

    // fill histograms
    hImpactAll->Fill(b);

    // Increment the number of events with an interaction
    fNeventCount++;
    if (npart > 0) fNnnevents++;
    if (npquark_qn > 0) fNqnevents++;
    if (npquark_qq > 0) fNqqevents++;

    // Calculate and display the cross sections
    //if (!(((int) fNeventCount)%1000)) cout << "Event # " << fNeventCount << " nn x-sect = " << GetTotXSectnn() << " +- " << GetTotXSectnnErr() << " b : qq x-sect = " << GetTotXSectqq() << " +- " << GetTotXSectqqErr() << " b        \r" << flush;  

    // nucleon participant version: if (ncoll > 0) {
    if (npart > 0 || npquark_qn > 0 || npquark_qq > 0) {

      if (npart > 0) { 
	hImpactIn->Fill(b);
	hNpartvsb->Fill(b,double(npart));
	hNpart->Fill(double(npart));
	hNcollvsb->Fill(b,double(ncoll));
	hNcoll->Fill(double(ncoll));
      }

      if (npquark_qn > 0) hImpactIn_qn->Fill(b);
      if (npquark_qq > 0) hImpactIn_qq->Fill(b);

      // number of hits for centrality variable from sampling of NBD
      nHitsNBD = c->GetNhitsFromNBD();

      // fill the Glauber tree, but only if there is a collision
      //if (npart > 0) {
      //	icount++;
      //	gl->Fill();
      //}
      if (npquark_qq > 0) {
	icount++;
	gl->Fill();
      }

    }

    // print information
    if (npart>0 && icount%nPrint == 0) {
      cout << "Event " << icount;
      cout << " b = " << b;
      cout << " Npart = " << npart;
      cout << " Ncoll = " << ncoll;
      cout << " Nqp = " << npquarkproj_qq+npquarktarg_qq << endl;
    }

  }

  // free allocted memory
  delete c;
  delete fImpact;

  // save Glauber parameters in output file
  FillPars();
  hGlauberPars.Write();

  // save the histograms
  myfile->Write();
  myfile->Close();   
 
}


