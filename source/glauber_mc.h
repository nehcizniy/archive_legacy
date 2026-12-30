#ifndef __glauber_for_lhc__
#define __glauber_for_lhc__

#include <iostream>
#include <fstream>
#include <cctype>
#include <string>
#include <math.h>

#include "TF1.h"
#include "TH1.h"
#include "TH2.h"
#include "TNtuple.h"
#include "TFile.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TMath.h"
#include "TVector3.h"

using namespace std;

const double pi = 3.141592653589793238462643;

enum nucleonType {neutron, proton};

//! random numbers from negative binomial distribution
class ranNBD {
  double mu, k;    // parameters for negative binomial distr.
  TH1D   hNBD;     // histogram for negative binomial distr.
  int    nNBDBins; // number of bins for hNBD

  void init();

public:
  ranNBD(); 
    // ranNBD(double, double) : mu(1), k(1), hNBD(0), nNBDBins(101);
  void   SetParameters(double, double);
  double getValue(int);
  int getRandom();
};

class parton {
public:
  double x,y,z;   // spatial coordinates
  int ncoll_qn;      // number of quark nucleon collision it has suffered
  int ncoll_qq;      // number of quark nucleon collision it has suffered
};


//! Class to store nucleon properties
class nucleon {

  static TF1 rd;     // pointer to radial quark distribution in the nucleon
  static TF1 rdDP;   // pointer to modifed radial quark distribution in the nucleon
  static TF1 rdpion; // pointer to radial quark distribution in the pion
  static TF1 th;     // sin-distribution

public:
  double      x,y,z;  // spatial coordinates
  nucleonType type;   // proton or neutron
  int         ncoll;     // number of nn-collision it has suffered
  int         ncollHard; // also count coll. with very small x-section
                         // (used as a counter for collisions which create a J/Psi
  parton      quark[3];  // valence quarks
  // int         ncollQuark[3]; // count number of collisions for the 3 constituent quarks

  void DistributeQuarks();
  void DistributeQuarksInPion();

};


//! Class to store properties of the nuclei
class nucleus {
  int       A;                          // mass number
  int       Z;                          // proton number
  double    x,y,z;                      // spatial coordinates of the center
  double    max_x, min_x;               // maximum and minimum x coordinate, can be used to make code faster
  double    ws_radius_p;                // Woods-Saxon radius parameter for protons
  double    ws_diff_p;                  // Woods-Saxon diffuseness for protons
  double    ws_radius_n;                // Woods-Saxon radius parameter for neutrons
  double    ws_diff_n;                  // Woods-Saxon diffuseness for neutrons

  const static int MaxNucleons = 250; 
  nucleon   nucl[MaxNucleons];          // array of nucleons
  nucleon*  part[MaxNucleons];          // array with pointers to the participant nucleons

  // auxillary stuff
  TF1*    ws_p;       // pointer to Woods-Saxon Distribution for protons
  TF1*    ws_n;       // pointer to Woods-Saxon Distribution for neutrons
  TF1*    th;         // pointer to sin-distribution  
  TF1*    fDeutDist;  // for the deuteron: prob. distribution for 
                      // distance between the proton and the neutron

public:
       nucleus(int, int);   // Woods-Saxon param. from parameterization  
       nucleus(int, int, const double&, const double&, const double&, const double&);  
       ~nucleus();
  int  GetMass();
  int  GetProtons();  
  void SetCoordinates(double, double, double);
  void DistributeQuarks();
  void DistributeQuarksInPion();
  void DistributeNucleons(const double&); 
  void ResetNucleonCollCounter();

  friend class AACollision;

private:
  void DefineShape(); 
  void InitNucleonPositions(); 
};


class jpsi_coll {
public: 
  int ip; // nucleon number in projectile
  int it; // nucleon number in target
  double x;
  double y;
};

//! Class that simulates collisions of two nuclei 
class AACollision {
  nucleus* Projectile;
  nucleus* Target;
  nucleon* Part[500];            // pointers to the participants
  double    sigma_nn_inel_fm2;  // inel. nucleon-nucleon cross section in fm^2
  double    sigma_nn_tot_fm2;   // total nucleon-nucleon cross section in fm^2
  double    sigma_qq_inel_fm2;  // inel. quark-quark cross section in fm^2
  double    sigma_nn_hard_fm2;  // x-section for a hard process
  double    sigma_jpsi_abs_fm2; // J/Psi absorption cross section in normal nuclear matter
  double    ecms;               // center of mass energy in GeV
  double    b;
  int       NpartProj;
  int       NpartTarg;
  int       Npart;
  int       NpartQuarkProjQN;
  int       NpartQuarkTargQN;
  int       NpartQuarkQN;
  int       NpartQuarkProjQQ;
  int       NpartQuarkTargQQ;
  int       NpartQuarkQQ;
  int       Ncoll;
  int       NcollQQ;
  int       NcollHard;          // counter for collisions which create a J/Psi
  int       NcollHardSurv;      // counter for number of surviving J/Psi's
  int       NSumSubsColl;       // needed for calculation of average path length of 
                                // J/Psi in normal nuclear matter
  double    EccStandard;        // standard eccentricity
  double    EccPart;            // participant eccentricity
                                // Coordinate System

  double    OverlapArea;
  double    OverlapAreaGeo;
  double    alpha;              // Nhit,BBC ~ N_part ^ alpha
  
  // parameters for Gaussian overlap function
  double    fGausOvlP1;
  double    fGausOvlP2;

  // parameters the specify details of the simulation
  float min_dist_nucleons;
  bool ZdcCheck;
  int  NNOverlapFunc;

  ranNBD nbd;

public:
    // AACollision();
         AACollision(nucleus*, nucleus*); 
  void   SetInelNNCrossSection(const double&);
  void   SetTotalNNCrossSection(const double&);
  void   SetInelQQCrossSection(const double&);
  void   SetHardNNCrossSection(const double&);
  void   SetJPsiAbsCrossSection(const double&);
  void   SetCentralityDetectorNbdParams(const double&, const double& k);
  void   SetCentralityDetectorMultScalingPower(const double&);
  void   SetCMSEnergy(double );
  int    Collide();
  void   SetImpactParameter(const double&);
  double GetImpactParameter();
  double GetImpactParTargPart(int);
  double GetImpactParProjPart(int);
  void   GetNpartNcoll(int&, int&, int&, int&, int&, int&, int&, int&, int&, int&, int&);
  double GetNhitsFromNBD();

  double GetEccStandard();
  double GetEccPart();
  double GetOverlapArea();
  double GetOverlapAreaGeo();

  void   InitGausOvlPara();

  // switches
  void SetMinDistNucleons(float);
  void SetZdcCheck(bool);
  void SetNNOverlapFunc(int);

private:
  void CalcEccentricityAndArea();    
  inline bool NNCollision (const double&);
  bool NucleonQuarkCollision(const double&);
  bool QuarkQuarkCollision(const double&);
};


class GlauberCalculation {

public:

    // Glauber parameters
    double A_Nucleus1;
    double Z_Nucleus1;
    double A_Nucleus2;
    double Z_Nucleus2;
    double ws_radius_p_1;
    double ws_diff_p_1;
    double ws_radius_n_1;
    double ws_diff_n_1;
    double ws_radius_p_2;
    double ws_diff_p_2;
    double ws_radius_n_2;
    double ws_diff_n_2;
    double bmin;
    double bmax;
    double cmsEnergy;
    double sginel;
    double sginel_qq;
    double sgtot;
    double sg_jpsi_abs;
    double nnOverlapFunc;
    double min_dist_nucleons;
    double ZdcCheck;
    double nbd_mu;
    double nbd_k;
    double alpha;
    double fNevents;     // Total number of events to simulate
    double fNeventCount; // Number of events simulated so far
    double fNnnevents;   // Number of nucleon-nucleon events w/ interaction
    double fNqqevents;   // Number of quark-quark events w/ interaction
    double fNqnevents;   // Number of quark-nucleon events w/ interaction
    double fNprint;
    string sfout;
    string sComment;

    TH1F hGlauberPars; 

    GlauberCalculation() : A_Nucleus1(0), Z_Nucleus1(0), A_Nucleus2(0), Z_Nucleus2(0), 
			   ws_radius_p_1(0), ws_diff_p_1(0), ws_radius_n_1(0), ws_diff_n_1(0),
			   ws_radius_p_2(0), ws_diff_p_2(0), ws_radius_n_2(0), ws_diff_n_2(0),
			   bmin(0), bmax(0), cmsEnergy(0), sginel(0), sginel_qq(0),
			   sgtot(0), sg_jpsi_abs(0), nnOverlapFunc(0), min_dist_nucleons(0.),
			   ZdcCheck(0), nbd_mu(0), nbd_k(0), alpha(0), fNevents(0), fNprint(0),
	                   sfout("glauber_mc.root"), sComment("comment"), 
	                   hGlauberPars("hGlauberPars","Parameters",30,-0.5,29.5) {};

    virtual ~GlauberCalculation() {};    

    double GetTotXSectnn() const;
    double GetTotXSectnnErr() const;
    double GetTotXSectqq() const;
    double GetTotXSectqqErr() const;
    double GetTotXSectqn() const;
    double GetTotXSectqnErr() const;

    void PrintParameters();			 
    void Run();

private:
    void FillPars();

    ClassDef(GlauberCalculation,1)
};
#endif
