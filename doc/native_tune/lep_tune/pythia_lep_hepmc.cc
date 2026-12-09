// Pythia 8 at the Z pole, written as HepMC3 events, so that the same reader as for Sherpa
// (doc/scripts/lep_observables.py) fills n_ch, the x_p spectra and the event shapes
// (pT_in, pT_out, 1 - T, aplanarity).  The settings are those of ../../lund_tune/lep_tune/pythia_lep.cc:
// e+e- -> gamma*/Z -> q qbar (u d s c b) at 91.2 GeV, no initial-state radiation (PDF:lepton off),
// Pythia's default (Monash) tune, particles with c tau > 1000 mm stable (as HADRON_DECAYS:
// Max_Proper_Lifetime 1000 in the Sherpa LEP runs).
//
//   g++ -O2 -std=c++17 pythia_lep_hepmc.cc -o pythia_lep_hepmc \
//     $(/Users/ekremorhandemiray/Downloads/pythia8318/bin/pythia8-config --cxxflags --libs) \
//     -I/Users/ekremorhandemiray/code_software/rivetbootstrap/local/include \
//     -L/Users/ekremorhandemiray/code_software/rivetbootstrap/local/lib -lHepMC3 \
//     -Wl,-rpath,/Users/ekremorhandemiray/code_software/rivetbootstrap/local/lib
//
//   mkfifo events.fifo
//   python3 ../../scripts/lep_observables.py events.fifo pythia/lep.json &
//   ./pythia_lep_hepmc 200000 1 events.fifo

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC3.h"
#include <string>

using namespace Pythia8;

int main(int argc, char* argv[]) {
  if (argc != 4) {
    std::cerr << "usage: pythia_lep_hepmc <events> <seed> <output HepMC3 file>" << std::endl;
    return 1;
  }
  int n_events = std::stoi(argv[1]);
  int seed = std::stoi(argv[2]);
  std::string out_name = argv[3];

  Pythia pythia;
  pythia.readString("Beams:idA = 11");
  pythia.readString("Beams:idB = -11");
  pythia.readString("Beams:eCM = 91.2");
  pythia.readString("PDF:lepton = off");
  pythia.readString("WeakSingleBoson:ffbar2gmZ = on");
  pythia.readString("23:onMode = off");
  pythia.readString("23:onIfAny = 1 2 3 4 5");
  pythia.readString("ParticleDecays:limitTau0 = on");
  pythia.readString("ParticleDecays:tau0Max = 1000");
  pythia.readString("Random:setSeed = on");
  pythia.readString("Random:seed = " + std::to_string(seed));
  pythia.readString("Next:numberCount = 100000");
  pythia.init();

  Pythia8ToHepMC to_hepmc(out_name);
  long accepted = 0;
  for (int i = 0; i < n_events; ++i) {
    if (!pythia.next()) continue;
    accepted += 1;
    to_hepmc.writeNextEvent(pythia);
  }
  pythia.stat();
  std::cout << accepted << " events -> " << out_name << std::endl;
  return 0;
}
