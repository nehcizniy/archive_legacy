#include "TROOT.h"
#include "TSystem.h"
#include "TInterpreter.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TRandom.h"
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>
#include <iostream>

void run_legacy() {
  try {
    const char* scenario = gSystem->Getenv("LEGACY_SCENARIO");
    const char* countText = gSystem->Getenv("LEGACY_EVENTS");
    const char* seedText = gSystem->Getenv("LEGACY_SEED");
    const char* output = gSystem->Getenv("LEGACY_OUTPUT");
    if (!scenario || !countText || !seedText || !output)
      throw std::runtime_error("Use run.sh to supply the run configuration");
    const long long count = std::stoll(countText);
    const unsigned int seed = std::stoul(seedText);
    if (count < 1 || count > 999999999 || !seed)
      throw std::runtime_error("Invalid count or seed");
    if (!gSystem->AccessPathName(output))
      throw std::runtime_error("Refusing an existing output");
    if (gSystem->Load("install/lib/libglauberDP3Quark.so") < 0)
      throw std::runtime_error("Cannot load the legacy library; run build.sh");
    if (!gInterpreter->Declare("#include \"source/glauber_mc.h\"\n#include \"TBenchmark.h\""))
      throw std::runtime_error("Cannot declare the legacy interface");
    const std::string driver = std::string("macros/run_") + scenario + ".C";
    std::ifstream input(driver);
    if (!input) throw std::runtime_error("Missing supported ZIP run macro");
    std::ostringstream buffer;
    buffer << input.rdbuf();
    std::string code = buffer.str();
    const std::string anchor = "calc.PrintParameters();";
    const auto position = code.find(anchor);
    if (position == std::string::npos || code.find(anchor, position + anchor.size()) != std::string::npos)
      throw std::runtime_error("Unexpected driver structure");
    const std::string controls =
      "calc.fNevents = std::stoll(gSystem->Getenv(\"LEGACY_EVENTS\"));\n"
      "calc.fNprint = (calc.fNevents < 10 ? 1 : int(calc.fNevents / 10));\n"
      "calc.fNeventCount = 0;\n"
      "calc.sfout = gSystem->Getenv(\"LEGACY_OUTPUT\");\n";
    code.insert(position, controls);
    gRandom->SetSeed(seed);
    // Preserve the ZIP's relative library path without rewriting its macros.
    if (!gSystem->ChangeDirectory("macros")) throw std::runtime_error("Cannot enter macros directory");
    int error = 0;
    gROOT->ProcessLine(code.c_str(), &error);
    if (error) throw std::runtime_error("Legacy macro interpreter failure");
    TFile file(output, "UPDATE");
    if (file.IsZombie()) throw std::runtime_error("Invalid ROOT output");
    auto* tree = dynamic_cast<TTree*>(file.Get("gl"));
    auto* parameters = dynamic_cast<TH1*>(file.Get("hGlauberPars"));
    if (!tree || tree->GetEntries() != count || !parameters)
      throw std::runtime_error("Output entry count or parameters do not match request");
    if (tree->GetEntries("ncoll_qq<=0 || npquarkproj_qq+npquarktarg_qq<=0") != 0)
      throw std::runtime_error("Output violates archived QQ event selection");
    const int a1 = parameters->GetBinContent(1), a2 = parameters->GetBinContent(3);
    const std::string invalid = "npartproj<0 || nparttarg<0 || npartproj>" + std::to_string(a1)
      + " || nparttarg>" + std::to_string(a2)
      + " || npquarkproj_qq>" + std::to_string(3*a1)
      + " || npquarktarg_qq>" + std::to_string(3*a2)
      + " || !TMath::Finite(b) || !TMath::Finite(nhitsnbd)";
    if (tree->GetEntries(invalid.c_str()) != 0)
      throw std::runtime_error("Output violates participant bounds or has nonfinite geometry/response");
    TNamed("legacy_driver", driver.c_str()).Write();
    TNamed("legacy_event_selection", "QQ-selected; original Archive.zip generator selection").Write();
    TParameter<int>("random_seed", static_cast<int>(seed)).Write();
    TParameter<Long64_t>("requested_accepted_events", count).Write();
    file.Close();
    std::cout << "PASS legacy scenario=" << scenario << " accepted_events=" << count
              << " seed=" << seed << " ROOT=" << gROOT->GetVersion()
              << " output=" << output << std::endl;
  } catch (const std::exception& error) {
    std::cerr << "FAIL legacy run: " << error.what() << std::endl;
    gSystem->Exit(1);
  }
}
