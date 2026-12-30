#include "TSystem.h"
#include <iostream>

void build() {
  gSystem->mkdir("install/lib", true);
  gSystem->SetBuildDir("install/lib", true);
  const int result = gSystem->CompileMacro("source/glauber_mc.C", "kfO");
  if (!result) {
    std::cerr << "FAIL: legacy generator compilation" << std::endl;
    gSystem->Exit(1);
  }
  // Keep ROOT's normal source/header discovery for the class dictionary,
  // while satisfying the original ZIP macros' historical library name.
  gSystem->Unlink("install/lib/libglauberDP3Quark.so");
  if (gSystem->Symlink("glauber_mc_C.so", "install/lib/libglauberDP3Quark.so") != 0) {
    std::cerr << "FAIL: cannot create the legacy library alias" << std::endl;
    gSystem->Exit(1);
  }
  std::cout << "PASS: built the legacy DP3Quark generator" << std::endl;
}
