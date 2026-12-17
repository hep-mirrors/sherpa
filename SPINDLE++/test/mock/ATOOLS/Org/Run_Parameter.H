#ifndef STUB_RUNPAR_H
#define STUB_RUNPAR_H
#include "ATOOLS/Phys/Flavour.H"
#include <string>
namespace ATOOLS {
  struct Gen_Par {
    double Ecms() const { return 91.2; }
    //! mirrors production: the tolerance the dipole maps test against
    double SqrtAccu() const { return 1.e-8; }
    void AddCitation(int,const std::string &) {}
    Flavour Beam1() const { return Flavour(); }
    Flavour Beam2() const { return Flavour(); }
  };
  struct Run_Parameter { Gen_Par gen; };
  extern Run_Parameter * rpa;
}
#endif
