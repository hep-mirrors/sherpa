#include "METOOLS/SpinCorrelations/Polarized_CrossSections_Handler.H"
#include "METOOLS/SpinCorrelations/Amplitude2_Tensor.H"
#include "METOOLS/SpinCorrelations/Decay_Matrix.H"
#include "METOOLS/Main/Polarization_Tools.H"
#include "METOOLS/SpinCorrelations/PolWeights_Map.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Phys/Blob.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "METOOLS/SpinCorrelations/Spin_Density.H"
#include "ATOOLS/Math/Poincare_Spinor.H"
#include <complex>
#include <cmath>
#include <algorithm>
#include <limits>
#include <sstream>

using namespace METOOLS;
using namespace ATOOLS;

namespace {
  void CheckUnitary(const std::vector<std::vector<Complex> >& c, int number)
  {
    for (size_t i = 0; i < 2; ++i) for (size_t j = 0; j < 2; ++j) {
      Complex s(0., 0.);
      for (size_t k = 0; k < 2; ++k) s += c[i][k] * std::conj(c[j][k]);
      if (std::abs(s - (i == j ? Complex(1., 0.) : Complex(0., 0.))) > 1e-8) {
        std::cerr << "CheckUnitary: Teilchen " << number << " Eintrag " << i << j
                  << " = " << s << std::endl;
        THROW(fatal_error, "BasisTrafo is not unitary")
      }
    }
    std::cerr << "OK checkunitarity p" << number << std::endl;
  }
  void CheckDiagonalPhases(const std::vector<std::vector<Complex> >& c, int number)
  {
    for (size_t i = 0; i < 2; ++i) for (size_t j = 0; j < 2; ++j) {
      const double a = std::abs(c[i][j]);
      if ((i == j && std::abs(a - 1.0) > 1e-8) || (i != j && a > 1e-8)) {
        std::cerr << "CheckDiagonalPhases: Teilchen " << number << " c[" << i << "][" << j
                  << "] = " << c[i][j] << std::endl;
        THROW(fatal_error, "Lab helicity basis: coefficients not diagonal phases")
      }
    }
    std::cerr << "OK checkdiagonalphases p" << number << std::endl;
  }

  void CheckSpinorBasis(const METOOLS::Polarization_Spinor_Basis& b, const ATOOLS::Vec4D& p,
                      double M2, int number)
{
  typedef std::complex<double> C;
  const double m = std::sqrt(std::max(M2, 0.0));
  const C pp(p[0]+p[3]), pm(p[0]-p[3]), pt(p[1],p[2]), ptc(p[1],-p[2]);
  const double sgn = (b[0].R() > 0) ? +1.0 : -1.0;          // u: pslash u = +m u, v: pslash v = -m v
  for (size_t i = 0; i < 2; ++i) {
    const auto& u = b[i];
    const C t[4] = { pm*u[2]-ptc*u[3], -pt*u[2]+pp*u[3], pp*u[0]+ptc*u[1], pt*u[0]+pm*u[1] };
    double r = 0., n = 0.;
    for (int a = 0; a < 4; ++a) { r += std::norm(t[a]-sgn*m*u[a]); n += std::norm(u[a]); }
    if (std::sqrt(r/n) > 1e-8) {
      std::cerr << "Dirac residual p" << number << " i=" << i << ": " << std::sqrt(r/n) << std::endl;
      THROW(fatal_error, "spinor does not solve the Dirac equation at the lab momentum")
    }
    if (std::abs(n - 2.0*std::abs(p[0])) > 1e-8*n)
      THROW(fatal_error, "spinor normalisation u^dagger u != 2 E")
  }
  C ov(0., 0.);
  for (int a = 0; a < 4; ++a) ov += std::conj(b[0][a]) * b[1][a];
  if (std::abs(ov) > 1e-8 * 2.0*std::abs(p[0])) THROW(fatal_error, "spinors of one basis are not orthogonal")
  std::cerr << "OK checkspinorbasis p" << number << std::endl;
}
void CheckH(const METOOLS::Polarization_Spinor_Basis& b, const char* name)
{
  if (b[0].H() > 1 || b[1].H() > 1 || b[0].H() == b[1].H()) {
    std::cerr << name << ": H = " << b[0].H() << "," << b[1].H() << std::endl;
    THROW(fatal_error, "H flags of the spinor basis are not {0,1}")
  }
  std::cerr << "OK checkH p" << std::endl;
}

// ū γ5 v: Amplitude eines reinen J=0-Zustands
  Complex M5(const METOOLS::CSpinor<double>& u, const METOOLS::CSpinor<double>& v)
  {
    METOOLS::CSpinor<double> ub = u.Bar();                                // Zeilenspinor (B=-1)
    METOOLS::CSpinor<double> v5(v.R(), v.B(), -v[0], -v[1], v[2], v[3]);  // γ5 = diag(-1,-1,1,1)
    return ub * v5;                                                       // B verschieden: Skalarprodukt
  }

  struct SpinorChk {
    METOOLS::Polarization_Spinor_Basis old_b, new_b;
    std::vector<std::vector<Complex> > c;     // rohe BasisTrafo-Koeffizienten (nicht coeff_out)
    bool anti;
    SpinorChk(const METOOLS::Polarization_Spinor_Basis& o,
              const METOOLS::Polarization_Spinor_Basis& n,
              const std::vector<std::vector<Complex> >& cc, bool a)
      : old_b(o), new_b(n), c(cc), anti(a) {}
  };

  void CheckSingletTrafo(const std::vector<SpinorChk>& v)
  {
    if (v.size() != 2 || v[0].anti == v[1].anti) return;     // nur Teilchen + Antiteilchen
    const SpinorChk& t  = v[0].anti ? v[1] : v[0];
    const SpinorChk& tb = v[0].anti ? v[0] : v[1];

    const auto ct  = t.new_b.BasisTrafo(t.old_b, false);     // rohe Positionsmatrix, neu berechnet
const auto ctb = tb.new_b.BasisTrafo(tb.old_b, false);
double dc = 0.;
for (size_t i = 0; i < 2; ++i) for (size_t j = 0; j < 2; ++j)
  dc = std::max(dc, std::max(std::abs(ct[i][j]  - t.c[i][j]),
                             std::abs(ctb[i][j] - tb.c[i][j])));
std::cerr << "SingletChk: |c_gespeichert - c_neu| = " << dc << std::endl;

    Complex Mo[2][2], Mn[2][2];
    for (size_t i = 0; i < 2; ++i) for (size_t j = 0; j < 2; ++j) {
      Mo[i][j] = M5(t.old_b[i], tb.old_b[j]);
      Mn[i][j] = M5(t.new_b[i], tb.new_b[j]);
    }
    double dev = 0., ref = 0.;
    for (size_t i = 0; i < 2; ++i) for (size_t j = 0; j < 2; ++j) {
      Complex tr(0., 0.);
      for (size_t a = 0; a < 2; ++a) for (size_t b = 0; b < 2; ++b)
        tr += std::conj(t.c[i][a]) * tb.c[j][b] * Mo[a][b];
      dev = std::max(dev, std::abs(tr - Mn[i][j]));
      ref = std::max(ref, std::abs(Mn[i][j]));
    }
    std::cerr << "SingletChk: |Mn| = [[" << std::abs(Mn[0][0]) << "," << std::abs(Mn[0][1]) << "],["
              << std::abs(Mn[1][0]) << "," << std::abs(Mn[1][1]) << "]]  dev/ref=" << dev/ref << std::endl;
    if (dev > 1e-8*ref) THROW(fatal_error, "singlet amplitude does not transform with the BasisTrafo coefficients")
  }
}

Polarized_CrossSections_Handler::Polarized_CrossSections_Handler()
  : m_old_refmom(ATOOLS::Vec4D()), m_new_refmom(ATOOLS::Vec4D()), m_helicitybasis(false), m_trans_mode(1),
  m_customweights(std::map<std::string, std::string>())
 {
  // set polarization settings
  InitPolSettings();

  // Determine old and new reference momenta, if constant for all particles (spin basis is not helicity basis)
   InitRefMoms();
}


void Polarized_CrossSections_Handler::InitPolSettings() {
  auto& s = ATOOLS::Settings::GetMainSettings();
  auto pol = s["HARD_DECAYS"]["Pol_Cross_Section"];

  // set settings for polarization definition:

  // spin basis, reference system, transverse polarization definition
  // it is possible to specify more than one reference system but only one spin basis per simulation run
  m_spinbasis = pol["Spin_Basis"].SetDefault("Helicity").Get<std::string>();
  m_refsystem = pol["Reference_System"].SetDefault(std::vector<std::string>(1, "Lab"))
    .GetVector<std::string>();
  m_trans_mode = pol["Transverse_Weights_Mode"].SetDefault("1").Get<int>();

  // read in specified desired custom weights:
  // maximum number of custom weights is 12 (Weight0-Weight10 + Weight)
  // but can be increased by Number_Of_Custom_Weights setting in YAML-File
  // set defaults
  int number_of_custom_weights = pol["Number_Of_Custom_Weights"].SetDefault(10).Get<int>()+1;
  std::vector<std::string> weights(number_of_custom_weights, "no weight");
  pol["Weight"].SetDefault("no weight");
  for (size_t i = 0; i < weights.size(); ++i){
    pol["Weight" + ATOOLS::ToString(i)].SetDefault(weights[i]);
  }
  // only add weights to m_customweights (which transport custom_weights to PolWeightsMap) if there are some one
  if (pol["Weight"].Get<std::string>()!="no weight") {
    m_customweights.emplace("Weight", pol["Weight"].Get<std::string>());
  }
  for (size_t i(0);i<weights.size();++i) {
    if (pol["Weight" + ATOOLS::ToString(i)].Get<std::string>()!="no weight"){
      m_customweights.emplace("Weight" + ATOOLS::ToString(i), pol["Weight" + ATOOLS::ToString(i)].
        Get<std::string>());
    }
  }

  // this setting is only necessary for investigation of identical intermediate particles which decays via different
  // decay channels, and where the different decay channels should specify which of the intermediate particles should be
  // taken as polarized, the decay channel of the polarized particle is set here.
  m_singlepol_channel = pol["Single_Polarized_Channel"].SetDefault("no channel").Get<std::string>();

  // enable several checks (e.g. unpol=polsum+int or transformation checks) for debugging
  m_pol_checks = pol["Pol_Checks"].SetDefault(false).Get<bool>();
}

void Polarized_CrossSections_Handler::InitRefMoms() {
  // Determining currently used reference vector from COMIX_DEFAULT_GAUGE-Setting
  static const double invsqrttwo(1.0/sqrt(2.0));
  ATOOLS::Settings& s = ATOOLS::Settings::GetMainSettings();
  int n = s["COMIX_DEFAULT_GAUGE"].Get<int>();
  m_old_refmom = ATOOLS::Vec4D(1.0, 0.0, 1.0, 0.0);
  
  /*
  switch(n) {
    case 1: m_old_refmom=ATOOLS::Vec4D(1.0, 0.0, invsqrttwo, invsqrttwo); break;
    case 2: m_old_refmom=ATOOLS::Vec4D(1.0, invsqrttwo, 0.0, invsqrttwo); break;
    case 3: m_old_refmom=ATOOLS::Vec4D(1.0, invsqrttwo, invsqrttwo, 0.0); break;
  }
  */
  // PREPARATION FOR DEFINITION OF NEW SPINBASIS
  // setting reference vector for defining the spin basis for the polarization vectors in the new Amplitude2_Tensor
  // from user input
  // user input can only be constant reference vectors (not momentum dependent as in case of helicity basis)
  if (m_spinbasis!="Helicity" && m_spinbasis!="ComixDefault"){
    std::string spinbasis_temp(m_spinbasis);
    std::replace(spinbasis_temp.begin(),spinbasis_temp.end(),',',' ');
    auto new_ref_mom = ATOOLS::ToVector<double>(spinbasis_temp);
    if (new_ref_mom.size() > 4 || new_ref_mom.size() < 4){
      THROW(invalid_input, "Reference vector for spinbasis definition must have four components!")
    }
    for (size_t i(0); i<new_ref_mom.size(); ++i){
      m_new_refmom[i] = new_ref_mom[i];
    }
  }
  else if (m_spinbasis=="Helicity"){
    m_helicitybasis = true;
  }
    // setting new reference vector if ComixDefault is chosen for the spin basis
    // could be a problem for spinors (spin==0.5)
  else if (m_spinbasis=="ComixDefault"){
    m_new_refmom = ATOOLS::Vec4D(m_old_refmom);
  }
}

std::vector<METOOLS::PolWeights_Map*> Polarized_CrossSections_Handler::Treat(ATOOLS::Blob* signalblob,
                                                                             const METOOLS::Amplitude2_Tensor* prod_amps,
                                                                             const std::vector<METOOLS::Decay_Matrix>& decay_matrices)
const{
  if (decay_matrices.empty()){
    THROW(not_implemented, "Polarization for final or initial state particles is not supported yet.")
  }
  int num_particles= prod_amps->NumberParticles();
  if (num_particles!=decay_matrices.size()){
    std::cout << "number of decay matrices in DecayMatrices: " << decay_matrices.size() << std::endl;
    std::cout << "number of particles described by the Amplitude2_Tensor: " << num_particles << std::endl;
    THROW(fatal_error, "DecayMatrices vector does not contain the same number of decay matrices as particles are "
                       "described by the Amplitude2_Tensor pol_amps")
  }
  std::map<int, METOOLS::Polarization_Vector> default_polarization_vectors =
    std::map<int,METOOLS::Polarization_Vector>();
  //std::map<int, SpinorType> default_spinors = std::map<int, SpinorType>();
  // Calculate polarization fractions for each desired reference system
  //std::map<int, METOOLS::Polarization_Spinor_Basis> default_spinors = std::map<int,METOOLS::Polarization_Spinor_Basis>();
  //std::map<std::pair<int, bool>,METOOLS::Polarization_Spinor_Basis> default_spinors;
  //std::map<int, METOOLS::Polarization_Spinor> default_spinors;
  SpinorMap default_spinors;
  std::vector<METOOLS::PolWeights_Map*> polweights;
  for (const auto & current_refsystem : m_refsystem){
    ATOOLS::Vec4D beta = ATOOLS::Vec4D();
    if (current_refsystem != "Lab" && current_refsystem != "RestFrames") {
      beta = Beta(signalblob, prod_amps, current_refsystem);
    }
    polweights.push_back(Calculation(signalblob, prod_amps, decay_matrices, default_polarization_vectors,
                                     default_spinors, beta, current_refsystem, apply_decays));
  }
  return polweights;
}

ATOOLS::Vec4D Polarized_CrossSections_Handler::Beta(const ATOOLS::Blob* signalblob,
                                                    const METOOLS::Amplitude2_Tensor* prod_amps,
                                                    std::string refsystem) const {
  // PREPARATION FOR DEFINITION OF NEW REFERENCE FRAME
  // Polarization is by default defined in laboratory system
  // possible user input keywords: Lab, COM, PPFr
  // In simulations with ssWW @ fixed LO it could be seen, that Lab and RestFrames lead to the same results, which is
  // expected since using the spin direction along the VB Lab momentum when calculating the polarization vectors in the
  // VBs rest frame and then boosting the result to the Lab leads to the same polarization definition as if the Lab is
  // directly assumed as reference system: remove it from manual but leave it in code for further tests, perhaps also
  // with different choice of spin axis in VB rest frame
  // Selecting particles in which center of mass frame the polarization vectors should be defined
  std::vector<int> particles;
  ATOOLS::Vec4D beta = ATOOLS::Vec4D(0.0, 0.0, 0.0, 0.0);
  if (refsystem!="Lab" && refsystem!="RestFrames"){
    // TODO: Do only particles have a DecayBlob() which should also be decayed in hard decays?
    // Center-of-Mass frame of the hard decaying particles
    if (refsystem=="COM"){
      for (size_t i(0); i<signalblob->NOutP(); ++i){
        // select hard decaying particles from all outcoming particles of hard process blob
        if (signalblob->ConstOutParticle(i)->DecayBlob()){
          particles.push_back(signalblob->ConstOutParticle(i)->Number());
          //debugging print
           //std::cout << "calculating beta for COM" << std::endl;
          beta += (*(signalblob->ConstOutParticle(i)->DecayBlob()))["p_onshell"]->Get<ATOOLS::Vec4D>();
        }
      }
      if (particles.size() != prod_amps->NumberParticles()){
        THROW(fatal_error, "Internal error: Not all particles with hard decay blobs are used to define the COM "
                           "reference frame!")
      }
    }
      // Parton-Parton-frame
    else if (refsystem=="PPFr"){
      for (size_t i(0); i<signalblob->NInP(); ++i){
        particles.push_back(signalblob->ConstInParticle(i)->Number());
        beta += signalblob->ConstInParticle(i)->Momentum();
      }
      if (particles.size() != 2){
        std::cout << particles.size() << " Particles in initial state" << std::endl;
        THROW(fatal_error, "Internal error: More or less than two initial state particles")
      }
    }
      // TODO: Do we need other reference frames than all possible restframes which can be defined from hard process
      //       particles?
      // selecting the center of mass frame defining particles from the user input particle numbers,
      // only particles from hard process possible
      // particle numbers are used because with that particles can be identified without problems, with pdg-codes
      // one would run into problems if one particle is in the initial and the final states, furthermore
      // containers must be handled separately
    else {
      // TODO: Exception if user does not either give a valid key word nor valid particle numbers
      // Syntax is now z.B. 1.0 0.0 0.0 1.0 and not comma separated because "," separate different refsystems
      // only exception is, if only one weight is given, then comma separation is also possible
      std::replace(refsystem.begin(),refsystem.end(),',',' ');
      auto particle_numbers = ATOOLS::ToVector<int>(refsystem);
      for (int particle_number : particle_numbers){
        if (particle_number+1 > signalblob->NInP()+signalblob->NOutP()){
          THROW(invalid_input, "Particle number inputs for defining reference system for polarization "
                               "definition are not valid, particles numbers must be bigger than 0 and "
                               "only particles from hard process can be considered for system definition")
        }
        // +1 due to discrepancy between particle numbering in YAML-File and internal particle numbering
        // (former starts at 0, latter at 1)
        if (particle_number+1 <= signalblob->NInP()){
          for (size_t j(0); j<signalblob->NInP(); ++j){
            if (signalblob->ConstInParticle(j)->Number() == particle_number+1){
              particles.push_back(signalblob->ConstInParticle(j)->Number());
              beta+=signalblob->ConstInParticle(j)->Momentum();
              break;
            }
          }
        }
        else{
          for (size_t j(0); j<signalblob->NOutP(); ++j){
            if (signalblob->ConstOutParticle(j)->Number() == particle_number+1){
              particles.push_back(signalblob->ConstOutParticle(j)->Number());
              if (signalblob->ConstOutParticle(j)->DecayBlob()){
                beta += (*(signalblob->ConstOutParticle(j)->DecayBlob()))["p_onshell"]->Get<ATOOLS::Vec4D>();
              }
              else beta += signalblob->ConstOutParticle(j)->Momentum();
              break;
            }
          }
        }
      }
      if (particles.size() != particle_numbers.size()){
        std::cout << "Not all given particle numbers describe particles from the hard process. " <<
                  particle_numbers.size() << " particle numbers are specified in YAML, but only "
                  << particles.size() << " particle numbers are found in hard process! Continue with particles found: "
                  << std::endl;
        for (int particle : particles){
          std::cout << particle - 1 << std::endl;
        }
      }
    }

    if (particles.empty() && !(refsystem == "RestFrames" || refsystem=="Lab")){
      THROW(invalid_input, "Given reference frame " + refsystem + " is not supported/valid.")
    }
  }
  return beta;
}

PolWeights_Map* Polarized_CrossSections_Handler::Calculation(ATOOLS::Blob* signalblob,
                                                             const METOOLS::Amplitude2_Tensor* prod_amps,
                                                             const std::vector<METOOLS::Decay_Matrix>& decay_matrices,
                                                             std::map<int, METOOLS::Polarization_Vector>& default_polarization_vectors,
                                                             //std::map<int, METOOLS::Polarization_Spinor_Basis>& default_spinors,
                                                             SpinorMap& default_spinors,
                                                             ATOOLS::Vec4D beta, std::string refsystem, bool apply_decays) const {

  // pol_amps is copy of prod_amps
  apply_decays = false;
  METOOLS::Amplitude2_Tensor* pol_amps = new METOOLS::Amplitude2_Tensor(*prod_amps);
  //pol_amps->Print(std::cout, "POL_AMPS");
  //pol_amps->PrintStructure(std::cout, "POL_AMPS", 0);
  std::vector<METOOLS::Decay_Matrix> trafo_decay_matrices = std::vector<METOOLS::Decay_Matrix>();
  
  ATOOLS::Vec4D new_ref_mom(m_new_refmom);
  bool require_trafo = false;

  // DEBUG: print original COMIX spin-density tensor
  static bool tensor_dumped = true;

  if (!tensor_dumped && prod_amps != nullptr) {

    tensor_dumped = true;

    std::ostringstream output;

    prod_amps->Print(
        output,
        "COMIX ORIGINAL PRODUCTION TENSOR"
    );

    msg_Info()
        << "\n========== COMIX SPIN TENSOR ==========\n"
        << output.str()
        << "\n=======================================\n";

    msg_Info()
        << "COMIX tensor Trace = "
        << prod_amps->Trace()
        << std::endl;
  }
  if (!(m_spinbasis=="ComixDefault" && refsystem == "Lab")) {
    // Determination of transformation coefficients and transformation of decay matrices
    METOOLS::Amplitude2_Tensor *tmp_amps(pol_amps);

    // -- CALCULATION OF DEFAULT AND DESIRED POLARIZATION OBJECTS --
    // contains the transformation coefficient vectors for the several particles in the amplitude2_tensor
    std::vector<std::vector<std::vector<Complex>>> coeff_vec;
    std::vector<std::vector<std::vector<Complex>>> conj_coeff_vec;

    std::vector<SpinorChk> chk;
    do {
      if (tmp_amps->SpinDegreesofFreedom() != 3 && tmp_amps->SpinDegreesofFreedom() != 1
      && !(tmp_amps->CurrentParticle().Flav().IsFermion() && (refsystem == "Lab" || refsystem == "COM" )))
        THROW(fatal_error, "basis transformation for polarization definition is currently only implemented for "
                           "massive vector bosons")
      // if massive vector boson or fermion require basis transformation
      if (tmp_amps->SpinDegreesofFreedom()==3 || tmp_amps-> SpinDegreesofFreedom()==2) require_trafo = true;
      // Determination of necessary particle information
      ATOOLS::Vec4D mom(tmp_amps->CurrentParticle().Momentum());
      // is current particle a final state particle?
      bool out(false);
      bool found(false);
      for (size_t i(0); i < signalblob->NOutP(); ++i) {
        // TODO: Are there cases where p_onshell does not exist or where its use here is wrong?
        if (*(signalblob->OutParticle(i)) == tmp_amps->CurrentParticle()){
          out = true;
          found = true;
          // use on shell particle momenta for the calculation of the default and desired polarization objects for
          // intermediate particles
          if (signalblob->ConstOutParticle(i)->DecayBlob()) {
            mom = (*(signalblob->ConstOutParticle(i)->DecayBlob()))["p_onshell"]->Get<ATOOLS::Vec4D>();
          }
        }
      }
      if (!found)
        THROW(fatal_error, "A particle in Amplitude2_tensor is not an outgoing particle of the signal blob.")
      bool anti = tmp_amps->CurrentParticle().RefFlav().IsAnti();
      double spin = tmp_amps->CurrentParticle().RefFlav().Spin();
      // from comparison with literature: seems that W- has the same polarization vectors than W+
      // (not complex conjugate)
      if (tmp_amps->CurrentParticle().RefFlav().IDName()=="W-"){
        anti = false;
      }
      // TODO: particles with mom.PSpat()=0 in laboratory frame?
      ATOOLS::Vec4D direction = ATOOLS::Vec4D(1., ATOOLS::Vec3D(mom) / mom.PSpat());

      // CALCULATION OF DEFAULT POLARIZATION OBJECTS, if this is the first call of this function
      if (spin == 1) {
        if (default_polarization_vectors.find(tmp_amps->CurrentParticle().Number()) ==
        default_polarization_vectors.end()) {
          default_polarization_vectors.emplace(tmp_amps->CurrentParticle().Number(),
                                                 METOOLS::Polarization_Vector(mom, m_old_refmom));
        }
      }
      //hier werden default_spinors befüllt
      if (spin == 0.5) {
        const int number = tmp_amps->CurrentParticle().Number();
        const ATOOLS::Flavour fl = tmp_amps->CurrentParticle().Flav();  // Zugriff anpassen

        // Basis hängt von mom ab: jedes Mal neu bauen
        default_spinors.erase(number);
        default_spinors.emplace(number,
        METOOLS::Polarization_Spinor_Basis::FromComix(mom, ATOOLS::sqr(fl.Mass()), fl.MassSign(), anti, out));
        
        //std::vector<METOOLS::Decay_Matrix> trafo_decay_matrices = none;
  
        //debug -----------------------
       /* bool m_debug_spinors = false;
        if (m_debug_spinors) {
        const auto& basis = default_spinors.at(number);
        std::cout << "default spinors: particle " << number << " p=" << mom
              << " anti=" << anti << " out=" << out << "\n";
        for (size_t i = 0; i < basis.size(); ++i)
            std::cout << "  h=" << (i == 0 ? -1 : +1) << ": " << basis[i] << "\n";
        }
        static bool selftest_done = false;
        if (m_debug_spinors && !selftest_done) {
            selftest_done = true;
            const double M2 = ATOOLS::sqr(fl.Mass());                 // wie in deiner Factory
            //METOOLS::Polarization_Spinor_Basis::SelfTestRigidity(mom, M2, false);
            //METOOLS::Polarization_Spinor_Basis::SelfTestRigidity(mom, M2, true);
        }*/
        // ---------------------------
      }

      // for refsystem=RestFrames polarization of a particle is defined in its own rest frame, therefore beta is
      // different for each particle
      if (refsystem=="RestFrames") {
        beta = ATOOLS::Vec4D(mom);
      }
      // Boosting momentum to the desired reference frame
      ATOOLS::Poincare momboost(beta);
      if (beta != ATOOLS::Vec4D(0.0, 0.0, 0.0, 0.0)) {
        momboost.Boost(mom);
        //Debug print
        //static int nprint3 = 0;
        //if (m_pol_checks && nprint3++ < 20)
        //if (nprint3++ < 20)
        //std::cout << "COMCHECK nr=" << tmp_amps->CurrentParticle().Number()
          //  << " beta=" << beta << " mom_ref=" << mom << std::endl;

      }

      // DETERMINATION OF NEW REFERENCE VECTOR
      // For getting physical polarization in helicity basis a special reference vector must be used
      // Reference vector according to Alnefjord et al. 2021
      if (m_helicitybasis) {
        // more general if-condition than only regarding RestFrames refsystem, since if user chooses
        // the center of mass of one intermediate particle as reference frame the same problems in defining a spin
        // axis occur compared to the RestFrames reference system
        // in this case, the spin axis is defined as the particle's direction of flight in the laboratory frame too
       
        if (mom.PSpat() < 1e-12) new_ref_mom = ATOOLS::Vec4D(direction[0], -direction[1], -direction[2], -direction[3]);
        else new_ref_mom = ATOOLS::Vec4D(1., -ATOOLS::Vec3D(mom) / mom.PSpat());
      }
      if (new_ref_mom.Abs2() > 1e-8) {
        THROW(fatal_error, "new reference vector has to be light-like")
      }

      // CALCULATION OF POLARIZATION OBJECTS IN THE NEW POLARIZATION BASIS
      std::vector<std::vector<Complex>> coeff_in;
      std::vector<std::vector<Complex>> coeff_out;
      if (spin==0){
        coeff_vec.push_back(std::vector<std::vector<Complex>>(1, std::vector<Complex>(1,1)));
        conj_coeff_vec.push_back(std::vector<std::vector<Complex>>(1, std::vector<Complex>(1,1)));
        coeff_in.push_back(std::vector<Complex>(1,1));
        coeff_out.push_back(std::vector<Complex>(1,1));
      }
      else if (spin==0.5){
        
        //const double M2 = mom.Abs2(); 
        const int number = tmp_amps->CurrentParticle().Number();
        const ATOOLS::Flavour fl = tmp_amps->CurrentParticle().Flav();
        const double M2 =ATOOLS::sqr(fl.Mass()); //like in Comix
        const int ms = fl.MassSign();
        // building new spinors with reference momentum
        //METOOLS::Polarization_Spinor_Basis new_spinor_pair(mom,M2,new_ref_mom, anti, out);

         // mom liegt hier schon im Referenzsystem F
         // only need ref_mom for custom spinbasis
        METOOLS::Polarization_Spinor_Basis new_spinor_pair = m_helicitybasis
            ? METOOLS::Polarization_Spinor_Basis::HelicityBasis(mom, M2, ms, anti, out)
            : METOOLS::Polarization_Spinor_Basis(mom, M2, new_ref_mom, anti, out);


        //debug
        /*bool show_newspinorpair = false;
        if (show_newspinorpair){
        std::cout << "=== new_spinor_pair ===\n"
              << "anti = " << anti << ", out = " << out << '\n'
              << "mom = " << mom << '\n'
              << "M2 = " << M2 << '\n'
              << "new_ref_mom = " << new_ref_mom << '\n';

        for (size_t i = 0; i < new_spinor_pair.size(); ++i) {
            std::cout << "Spinor " << i << ":\n";
        for (size_t j = 0; j < 4; ++j) {
            std::cout << "  [" << j << "] = "
                      << new_spinor_pair[i][j] << '\n';
          }
        }
        std::cout << "========================\n";}*/
    
        if (beta != ATOOLS::Vec4D(0.0, 0.0, 0.0, 0.0)) {
          new_spinor_pair.BoostBack(beta);
          momboost.BoostBack(mom);    
        }

        
        auto it = default_spinors.find(number);

        if (it == default_spinors.end()) {
          //METOOLS::Polarization_Spinor_Basis default_basis(mom, mom.Abs2(), anti, false);
          //it = default_spinors.emplace(number, std::move(default_basis)).first;
          THROW(fatal_error,
          "default_spinors: no basis found for particle number");
        }
        // basis transformation
        coeff_in = new_spinor_pair.BasisTrafoTensor(it->second, m_pol_checks);
        bool m_pol_checks = true;
        //std::cerr << "CHK refsystem=" << refsystem << " helicity=" << m_helicitybasis
          //<< " beta=" << beta << " checks=" << m_pol_checks << std::endl;
          const auto& old_basis = default_spinors.at(number);
          
if (m_pol_checks) {
  CheckSpinorBasis(new_spinor_pair, mom, M2, number);              // Dirac + Norm, mom jetzt im Lab
  CheckSpinorBasis(old_basis, mom, M2, number);
  CheckH(old_basis, "old"); CheckH(new_spinor_pair, "new");
  CheckUnitary(coeff_in, number);
  if (m_helicitybasis && refsystem == "Lab") CheckDiagonalPhases(coeff_in, number);
  chk.push_back(SpinorChk(default_spinors.at(number), new_spinor_pair, coeff_in, anti));
}
  
        coeff_out = std::vector<std::vector<Complex>>(coeff_in);
        // determine complex conjugate coefficients
        for (size_t i(0); i < coeff_in.size(); ++i) {
          for (size_t j(0); j < coeff_in[i].size(); ++j) {
            coeff_out[i][j] = conj(coeff_in[i][j]);
          }
        }
        if ((out && !anti) || (!out && anti)) {
          coeff_vec.push_back(coeff_out);
          conj_coeff_vec.push_back(coeff_in);
        } else {
          coeff_vec.push_back(coeff_in);
          conj_coeff_vec.push_back(coeff_out);
        }
      }
      else if (spin==1){
        // calculate polarization vectors with new reference momentum
        METOOLS::Polarization_Vector new_polarization(mom, new_ref_mom);
        // transformation back to laboratory system where matrix elements are calculated
        if (beta != ATOOLS::Vec4D(0.0, 0.0, 0.0, 0.0)) {
          for (size_t i(0); i < 3; ++i) {
            momboost.BoostBack(new_polarization[i]);
          }
          momboost.BoostBack(mom);
        }
        // -- DETERMINATION OF THE TRANSFORMATION COEFFICIENTS BETWEEN THE DEFAULT AND THE DESIRED POLARIZATION
        // DEFINITION ---
        // determine transformation coefficients under consideration that constructor of polarization vector only
        // generate ingoing polarization vectors for particles, for outgoing ones or antiparticles (or equivalently the
        // complex conjugate ones in the squared amplitude tensor) the transformation coefficients should be the complex
        // conjugate of the ingoing coefficients
        
        //m_pol_checks=true;
        coeff_in = new_polarization.BasisTrafo(
            default_polarization_vectors.find(tmp_amps->CurrentParticle().Number())->second, m_pol_checks);

        coeff_out = std::vector<std::vector<Complex>>(coeff_in);
        // determine complex conjugate coefficients
        for (size_t i(0); i < coeff_in.size(); ++i) {
          for (size_t j(0); j < coeff_in[i].size(); ++j) {
            coeff_out[i][j] = conj(coeff_in[i][j]);
          }
        }
        if ((out && !anti) || (!out && anti)) {
          coeff_vec.push_back(coeff_out);
          conj_coeff_vec.push_back(coeff_in);
        } else {
          coeff_vec.push_back(coeff_in);
          conj_coeff_vec.push_back(coeff_out);
        }
      }
      // --- TRANSFORMATION OF THE DECAY MATRICES ---
      for (const auto & current_decay_matrix : decay_matrices){
        if (current_decay_matrix.Particle()->Number() == tmp_amps->CurrentParticle().Number()){
          METOOLS::Decay_Matrix decay_matrix(current_decay_matrix);
          if (spin==1 || spin==0.5) {
            if (anti) decay_matrix.PolBasisTrafo(coeff_out, coeff_in);
            else decay_matrix.PolBasisTrafo(coeff_in, coeff_out);
          }
          
          trafo_decay_matrices.push_back(decay_matrix);
          break;
        }
      }
      tmp_amps = tmp_amps->Next()[0];
    }
    //-------debug
    
    while (tmp_amps->IsP_Next());
    bool m_pol_checks = false;
    if (m_pol_checks) CheckSingletTrafo(chk);
    // Transformation of production tensor
    //static int n_dump = 0;
    //const bool dump = (n_dump < 8);

    // 1. Dump VOR der Transformation
    /*if (dump) {
        std::ostringstream before;
        pol_amps->Print(before, "pol_amps VOR PolBasisTrafo");

         msg_Info() << "\n===== [dump " << n_dump
               << "] VOR Trafo =====\n"
               << before.str()
               << "Trace = " << pol_amps->Trace()
               << std::endl;
    }*/
    if (require_trafo) pol_amps->PolBasisTrafo(coeff_vec, conj_coeff_vec, 0);
  }
  else trafo_decay_matrices = std::vector<METOOLS::Decay_Matrix>(decay_matrices);
  if (trafo_decay_matrices.size()!=decay_matrices.size()){
    THROW(fatal_error, "Vector of decay matrices does not contain the same hard decaying particles as the given "
                       "production tensor!")
  }
    // 3. Dump NACH der Transformation
   /*if (dump) {
    std::ostringstream after;
    pol_amps->Print(after, "pol_amps NACH PolBasisTrafo");

    msg_Info() << "\n===== [dump " << n_dump
               << "] NACH Trafo =====\n"
               << after.str()
               << "Trace = " << pol_amps->Trace()
               << std::endl;

    ++n_dump;
    }*/
      // Transformation of production tensor
   // static int n_dump = 0;
    //const bool dump = (n_dump < 8);            // erste Aufrufe: Lab und COM von ~4 Ereignissen

    /*if (dump) {
      std::ostringstream before;
      pol_amps->Print(before, "pol_amps VOR PolBasisTrafo");
      msg_Info() << "\n===== [dump " << n_dump << "] VOR Trafo =====\n" << before.str()
                 << "Trace = " << pol_amps->Trace() << std::endl;
    }

    if (require_trafo) pol_amps->PolBasisTrafo(coeff_vec, conj_coeff_vec, 0);
    else trafo_decay_matrices = std::vector<METOOLS::Decay_Matrix>(decay_matrices);
  if (trafo_decay_matrices.size()!=decay_matrices.size()){
    THROW(fatal_error, "Vector of decay matrices does not contain the same hard decaying particles as the given "
                       "production tensor!")
  }

    if (dump) {
      std::ostringstream after;
      pol_amps->Print(after, "pol_amps NACH PolBasisTrafo");
      msg_Info() << "\n===== [dump " << n_dump << "] NACH Trafo =====\n" << after.str()
                 << "Trace = " << pol_amps->Trace() << std::endl;
      ++n_dump;
    }
  }
  //}
  // Multiplication of production tensor and decay matrices to get the actual polarized matrix elements
  if (!decay_matrices.empty()){
    for (const auto & current_trafo_decay_matrix : trafo_decay_matrices){
      METOOLS::Decay_Matrix* pointer_to_Decay_Matrix = new METOOLS::Decay_Matrix(current_trafo_decay_matrix);
      pol_amps->Multiply(pointer_to_Decay_Matrix);
      delete pointer_to_Decay_Matrix;
    }
  }*/
  if (apply_decays && !decay_matrices.empty()) {
  for (const auto & current_trafo_decay_matrix : trafo_decay_matrices) {
    METOOLS::Decay_Matrix* pointer_to_Decay_Matrix = new METOOLS::Decay_Matrix(current_trafo_decay_matrix);
    pol_amps->Multiply(pointer_to_Decay_Matrix);
    delete pointer_to_Decay_Matrix;
  }
}
  // Labeling the polarized matrix elements and storing results in p_polweights
  PolWeights_Map* polWeightMap = new METOOLS::PolWeights_Map(pol_amps, m_trans_mode, m_customweights,
                                                             m_singlepol_channel, m_pol_checks && apply_decays);
  //bool m_pol_checks=true;
  if (m_pol_checks && apply_decays) Tests((*signalblob)["ATensor"]->Get<METOOLS::Amplitude2_Tensor*>(), pol_amps);
  delete pol_amps;
  return polWeightMap;
}

void Polarized_CrossSections_Handler::Tests(const METOOLS::Amplitude2_Tensor* amps,
                                            const METOOLS::Amplitude2_Tensor* trafo_pol_amps) const {
  // test, whether unpolarized cross-section determined by spin correlation algorithm is identical to the
  // unpolarized cross-section one receives after changing of bases for polarization definition and calculating of
  // polarized cross-sections
  METOOLS::Amplitude2_Tensor* tmpTensor = new METOOLS::Amplitude2_Tensor(*amps);
  METOOLS::Amplitude2_Tensor* tmpTrafoTensor = new METOOLS::Amplitude2_Tensor(*trafo_pol_amps);
  Complex unpol = tmpTensor->Sum();
  Complex trafo_unpol = tmpTrafoTensor->Sum();
  if ((trafo_unpol-unpol).real()>ATOOLS::dabs(trafo_unpol.real())*1e-8 || ATOOLS::dabs(trafo_unpol.imag())>1e-8 ||
      ATOOLS::dabs(unpol.imag())>1e-8){
    std::cout<<"Polarization_Warning in" << METHOD <<
               " Testing consistency between unpolarized cross section before and after transformation"
               " to another bases failed..." << std::endl;
    msg_Out() << "Unpolarized cross section resulting after spin correlation algorithm: "
              << std::setprecision(20) << unpol << std::endl;
    msg_Out() << "Unpolarized cross section after transformation:: " << std::setprecision(20) << trafo_unpol
              << std::endl;
  }
  delete tmpTensor;
  delete tmpTrafoTensor;
}

                                                             