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
                                     default_spinors, beta, current_refsystem));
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
                                                             ATOOLS::Vec4D beta, std::string refsystem) const {

  // pol_amps is copy of prod_amps
  METOOLS::Amplitude2_Tensor* pol_amps = new METOOLS::Amplitude2_Tensor(*prod_amps);
  //pol_amps->Print(std::cout, "POL_AMPS");
  //pol_amps->PrintStructure(std::cout, "POL_AMPS", 0);
  std::vector<METOOLS::Decay_Matrix> trafo_decay_matrices = std::vector<METOOLS::Decay_Matrix>();
  ATOOLS::Vec4D new_ref_mom(m_new_refmom);
  bool require_trafo = false;

  // DEBUG: print original COMIX spin-density tensor
/*static bool tensor_dumped = false;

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
}*/
  if (!(m_spinbasis=="ComixDefault" && refsystem == "Lab")) {
    // Determination of transformation coefficients and transformation of decay matrices
    METOOLS::Amplitude2_Tensor *tmp_amps(pol_amps);

    // -- CALCULATION OF DEFAULT AND DESIRED POLARIZATION OBJECTS --
    // contains the transformation coefficient vectors for the several particles in the amplitude2_tensor
    std::vector<std::vector<std::vector<Complex>>> coeff_vec;
    std::vector<std::vector<std::vector<Complex>>> conj_coeff_vec;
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
        bool m_debug_spinors = false;
        if (m_debug_spinors) {
        const auto& basis = default_spinors.at(number);
        std::cout << "default spinors: particle " << number << " p=" << mom
              << " anti=" << anti << " out=" << out << "\n";
        for (size_t i = 0; i < basis.size(); ++i)
            std::cout << "  h=" << (i == 0 ? -1 : +1) << ": " << basis[i] << "\n";
        }
      }

      /*if (spin == 0.5) {

    const int number = tmp_amps->CurrentParticle().Number();

    std::cout << "\n========== DEFAULT SPINORS ==========\n";
    std::cout << "Particle number: " << number << "\n";
    std::cout << "Momentum:        " << mom << "\n";
    std::cout << "Reference mom:   " << m_old_refmom << "\n";
    std::cout << "Anti:            " << anti << "\n";
    std::cout << "Out:             " << out << "\n";

    auto it = default_spinors.find(number);

    if (it == default_spinors.end()) {

        std::cout << "Status: NEW BASIS -> INSERTING\n";

        auto result = default_spinors.emplace(number,METOOLS::Polarization_Spinor_Basis(
                mom, mom.Abs2(), m_old_refmom, anti, out));

        const auto& basis = result.first->second;

        for (size_t i = 0; i < basis.size(); ++i) {
            std::cout << "\nSpinor " << i << ":\n";

            for (size_t mu = 0; mu < 4; ++mu) {
                std::cout << "  [" << mu << "] = "
                          << basis[i][mu] << "\n";
            }
        }

    } else {

        std::cout << "Status: BASIS ALREADY EXISTS -> REUSING\n";

        const auto& basis = it->second;

        for (size_t i = 0; i < basis.size(); ++i) {
            std::cout << "\nStored spinor " << i << ":\n";

            for (size_t mu = 0; mu < 4; ++mu) {
                std::cout << "  [" << mu << "] = " << basis[i][mu] << "\n";
            }
        }
    }

    std::cout << "=====================================\n";
}*/


      /*if (spin == 0.5) {
        
        //if (default_spinors.find(tmp_amps->CurrentParticle().Number()) == default_spinors.end()) {
        //  default_spinors.emplace(tmp_amps->CurrentParticle().Number(), METOOLS::Polarization_Spinor_Basis(mom, mom.Abs2()));
        //}
        std::cerr << "erste 0.5 schleife" << std::endl;
        const int number = tmp_amps->CurrentParticle().Number();

        // Key: particle number + particle/antiparticle
        const auto key = std::make_pair(number, anti);

        if (default_spinors.find(key) == default_spinors.end()) {

          default_spinors.emplace(
          key,
          METOOLS::Polarization_Spinor_Basis(
            mom, mom.Abs2(), m_old_refmom, anti, false
        )
        );
        std::cerr << "nach erster 0.5 schleife" << std::endl;
        }
        const int number = tmp_amps->CurrentParticle().Number();
        const auto key = std::make_pair(number, anti);
        const double M2 = mom.Abs2();

        METOOLS::Polarization_Spinor_Basis tmp_basis(mom, mom.Abs2(), m_old_refmom, anti, out);
        std::cout << "=== new_spinor_pair ===\n"
              << "anti = " << anti << ", out = " << out << '\n'
              << "mom = " << mom << '\n'
              << "M2 = " << M2 << '\n'
              << "new_ref_mom = " << m_old_refmom << '\n';
        for (size_t i = 0; i < tmp_basis.size(); ++i) {
        std::cout << "Spinor " << i << ":\n";

        for (size_t j = 0; j < 4; ++j) {
            std::cout << "  [" << j << "] = "
                      << tmp_basis[i][j] << '\n';
        }
        }

      std::cout << "========================\n";

        auto result = default_spinors.emplace(
          key, std::move(tmp_basis)
        );

      }*/
      
      /*if (spin == 0.5) {
        const int number =
        tmp_amps->CurrentParticle().Number();
      std::cout << "\n========== DEFAULT SPINORS ==========\n";
      std::cout << "Particle number: " << number << "\n";
      std::cout << "Momentum:        " << mom << "\n";
      std::cout << "Reference mom:   " << m_old_refmom << "\n";
      std::cout << "Anti:            " << anti << "\n";
      std::cout << "Out:             " << out << "\n";


      if (default_spinors.find(number) == default_spinors.end()) {

        default_spinors.emplace(number,
            METOOLS::Polarization_Spinor_Basis(mom,mom.Abs2(),m_old_refmom,anti,out));
      }
        /*const int number = tmp_amps->CurrentParticle().Number();
        const auto key = std::make_pair(number, anti);
        const double M2 = mom.Abs2();

        std::cout << "\nTrying spinor basis:"
              << "\n number = " << number
              << "\n anti   = " << anti
              << "\n out    = " << out
              << "\n mom    = " << mom
              << "\n ref    = " << m_old_refmom
              << '\n';

        auto it = default_spinors.find(key);

        if (it == default_spinors.end()) {

          auto result = default_spinors.emplace(key,METOOLS::Polarization_Spinor_Basis(mom, M2, m_old_refmom, anti, out));

          std::cout << "New basis inserted: " << result.second << '\n';
        }
        else {
          std::cout << "Basis ALREADY EXISTS!\n";

          for (size_t i = 0; i < it->second.size(); ++i) {
            std::cout << "Stored spinor " << i
                      << " hel=" << it->second[i].Hel()
                      << " B=" << it->second[i].B()
                      << " anti=" << it->second[i].IsAnti()
                      << " out=" << it->second[i].IsOut()
                      << '\n';

            for (size_t j = 0; j < 4; ++j) {
                std::cout << "  [" << j << "] = "
                          << it->second[i][j] << '\n';
            }
          }
        }*/
    
        /*if (default_spinors.find(key) == default_spinors.end()){
          default_spinors.emplace(key,METOOLS::Polarization_Spinor_Basis(mom,mom.Abs2(),m_old_refmom,anti,out));
          auto result = default_spinors.emplace(key, METOOLS::Polarization_Spinor_Basis(
              mom, mom.Abs2(), m_old_refmom, anti, out));
        std::cout << "Spinor basis inserted: "<< result.second << '\n';
        }*/

      //}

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
        static int nprint3 = 0;
        if (m_pol_checks && nprint3++ < 20)
        std::cout << "COMCHECK nr=" << tmp_amps->CurrentParticle().Number()
            << " beta=" << beta << " mom_ref=" << mom << std::endl;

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
        
        const double M2 = mom.Abs2();            
        
        METOOLS::Polarization_Spinor_Basis new_spinor_pair(mom,M2,new_ref_mom, anti, out);
        /*std::cout << "=== new_spinor_pair ===\n"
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

        std::cout << "========================\n";*/
    
        if (beta != ATOOLS::Vec4D(0.0, 0.0, 0.0, 0.0)) {
          new_spinor_pair.BoostBack(beta);
          momboost.BoostBack(mom);    
        }

        const int number = tmp_amps->CurrentParticle().Number();
        //const auto key_anti = std::make_pair(number, anti);
        //auto it = default_spinors.find(key_anti);
        auto it = default_spinors.find(number);

        if (it == default_spinors.end()) {

          METOOLS::Polarization_Spinor_Basis default_basis(mom, mom.Abs2(), anti, false);

          //it = default_spinors.emplace(key_anti, std::move(default_basis)).first;
          it = default_spinors.emplace(number, std::move(default_basis)).first;
        }
       
        coeff_in = new_spinor_pair.BasisTrafo(it->second, m_pol_checks);
        //std::cout << "coeff_in = " << coeff_in << "  refsystem = " << refsystem << std::endl;
     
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
  }*/
  //}
  // Multiplication of production tensor and decay matrices to get the actual polarized matrix elements
  if (!decay_matrices.empty()){
    for (const auto & current_trafo_decay_matrix : trafo_decay_matrices){
      METOOLS::Decay_Matrix* pointer_to_Decay_Matrix = new METOOLS::Decay_Matrix(current_trafo_decay_matrix);
      pol_amps->Multiply(pointer_to_Decay_Matrix);
      delete pointer_to_Decay_Matrix;
    }
  }
  // Labeling the polarized matrix elements and storing results in p_polweights
  PolWeights_Map* polWeightMap = new METOOLS::PolWeights_Map(pol_amps, m_trans_mode, m_customweights,
                                                             m_singlepol_channel, m_pol_checks);
  //bool m_pol_checks=true;
  if (m_pol_checks) Tests((*signalblob)["ATensor"]->Get<METOOLS::Amplitude2_Tensor*>(), pol_amps);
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

                                                             