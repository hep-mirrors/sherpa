#include <complex>
#include <iomanip>
#include <array>
#include <vector>
#include "ATOOLS/Math/Vector.H"
#include "METOOLS/Currents/C_Spinor.H"
#include "METOOLS/Main/Polarization_Tools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Exception.H"
#include "assert.h"
#include "ATOOLS/Math/Poincare_Spinor.H"

#ifndef SQRT_05
#define SQRT_05 0.70710678118654757
#endif

#ifndef sqrttwo
#define sqrttwo 1.4142135623730950488
#endif

using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

namespace{ //Question: should this better be a member-function?
typedef std::complex<double> C;
//std::complex<double> RigidPhase(const std::complex<double> u[4], const ATOOLS::Vec4D& p){
C RigidPhase(const C u[4], const ATOOLS::Vec4D& p){
  double umax = 0.;
    // finds the largest entry of the spinor u
    for (size_t a = 0; a < 4; ++a) umax = std::max(umax, std::abs(u[a]));
    if (umax == 0.) return complex<double>(1., 0.);
    size_t c = 0;
    while (c < 3 && std::abs(u[c]) < 1e-9*umax) ++c;   // Betraege sind drehinvariant: gleiche Komponente
    const double sigma = (c % 2 == 0) ? -1.0 : +1.0;
    const double phi   = std::atan2(p[2], p[1]); // calculate the right phi value
    // make my spinor independent of phi
    return std::polar(1.0, 0.5*sigma*phi - std::arg(u[c]));
  }
}
Polarization_Vector::Polarization_Vector(Vec4D p, bool anti,
                                         bool out) : std::vector<Vec4C>()
{
  Init(p);
}

Polarization_Vector::Polarization_Vector(Vec4D p, double m2, bool anti,
                                         bool out) : std::vector<Vec4C>()
{
  if(!IsZero((p.Abs2()-m2)/(fabs(p[0])+fabs(m2)), 1e-6)) {
    PRINT_INFO("Undefined for p.Abs2()="<<p.Abs2()<<" and m2="<<m2);
  }
  Init(p);
}

Polarization_Vector::Polarization_Vector(Vec4D p, Vec4D ref_mom) : std::vector<Vec4C>()
{
  Init(p, ref_mom);
  // delete auxiliary polarization vector
  pop_back();
}

Polarization_Spinor_Basis::Polarization_Spinor_Basis(const ATOOLS::Vec4D& p,double M2,const ATOOLS::Vec4D& ref_mom,bool anti, bool out)
{
    m_s.reserve(2);
    // Helicity -1
    //m_s.emplace_back(p, M2, +1, ref_mom, anti, out);
    // Helicity +1
    //m_s.emplace_back(p, M2, -1, ref_mom, anti, out);
    //std::cout << "bin in polarisation_spinor_basis" << std::endl;
    Polarization_Spinor_Basis basis =
        FromComix(p, M2, 1, anti, out);

    for (size_t i = 0; i < 2; ++i) {
        m_s.emplace_back(
            static_cast<const METOOLS::CSpinor<double>&>(basis[i]),
            p, M2, basis[i].Hel(), anti, out
        );
    }

}

Polarization_Spinor::Polarization_Spinor(const METOOLS::CSpinor<double>& s,
                                         const ATOOLS::Vec4D& p, double M2,
                                         int h, bool anti, bool out)
  : m_hel(h), m_p(p), m_M2(M2), m_anti(anti), m_out(out)
{ 
  // m_u liegt in der Basisklasse: Zuweisung kopiert Komponenten, r, b, On, H, Farben
  // needed after FromComix
  static_cast<METOOLS::CSpinor<double>&>(*this) = s; //explizite typumwandlug durch static_cast
}

/*Polarization_Spinor::Polarization_Spinor(
    ATOOLS::Vec4D p,
    double M2,
    int h,
    ATOOLS::Vec4D ref_mom,
    bool anti,
    bool out
)
  : m_hel(h), m_p(p), m_M2(M2), m_anti(anti), m_out(out)
{
    static_cast<METOOLS::CSpinor<double>&>(*this) = s; //explizite typumwandlug durch static_cast
}*/

 Polarization_Spinor_Basis
Polarization_Spinor_Basis::FromComix(const ATOOLS::Vec4D& p, double M2,
                                     int masssign, bool anti, bool out)
{  //method for getting default_spinors directly from COMIX -> maybe change name
   // goal is to have a vector with two spinors
  // m_out > 0 incoming
  const int m_out = out ? -1 : +1; //if out=true -1 otherwise +1

  // Entspricht anti ^ (m_dir > 0) in ConstructJ()
  // maybe think about another name
  const bool first_branch = anti ^ (m_out > 0); //set  true when out=1 and false if out=-1, ^ true if one is true and false if both are the same
  const int r = first_branch ? -1 : +1; 
  const int b = +1; //bar flag
  std::vector<Polarization_Spinor> s;
  s.reserve(2);

  for (int h : {+1, -1}) {
    // b=+1: Spaltenspinor, Construct macht dann kein Bar()
    METOOLS::CSpinor<double> c(r, b, h, p, 0, 0, 0, 0, M2, masssign);
    if (h==+1){
      c.SetH(first_branch ? 1 : 0);
    }
    else{
      c.SetH(first_branch ? 0 : 1);
    }
    s.emplace_back(c, p, M2, h, anti, out);
  }
  return Polarization_Spinor_Basis(std::move(s));
}

void Polarization_Spinor_Basis::ApplyRigidityPhase(const ATOOLS::Vec4D& p)
{ // could be put together with rigidphase methode, but is necessary
  for (size_t i = 0; i < m_s.size(); ++i) {
    const C u[4] = { m_s[i][0], m_s[i][1], m_s[i][2], m_s[i][3] };
    static_cast<METOOLS::CSpinor<double>&>(m_s[i]) *= RigidPhase(u, p);   // respektiert die On-Flags
  }
}

Polarization_Spinor_Basis Polarization_Spinor_Basis::HelicityBasis
(const ATOOLS::Vec4D& p, double M2, int ms, bool anti, bool out)
{ 
  Polarization_Spinor_Basis b = FromComix(p, M2, ms, anti, out);
  b.ApplyRigidityPhase(p); // test if necessary and why if yes -> leads to different weights
  // so is necessary
  return b;
}
/*
spinor are build in Frame F and than boosted back to lab, BaisTrafo then determines the 
overlap with the Lab helicityspinors
the overall amplitude does not care about any phase factor in the spinors because |M|^2
but if we look at interference terms there might be an effect rho_ab = M_a M_b*
so a relative phase difference is physical because it determines in which directions the 
axis r and n are oriented (transversal axis). There should be also a phase factor in the
Comix spinors -> each maplitude M(h_t,h_bar{t}) reseives e^(i(h_t-h_\bar{t})*a/2), coherence
coefficients with different h_t-h_\bar{t} are rotating with the azimut and averange out
-> explains why my coherence terms where not visible (0)
-> the whole buissness with the phase only necessary for helicity basis, maybe I can find 
a smarter way to build my spinors, currently I am getting them from xspinors like in comix

*/

// this method is for fixed spin axis ( spindirection is not in direction of particle momentum)
// axis is spin axis in the corresponding rest frame of desire -> check what happens with Lab in this implementation (maybe causes an error)
// gets p in the frame (Lab or COM) and an axis, gives back two spinors
Polarization_Spinor_Basis Polarization_Spinor_Basis::FixedAxisBasis
(const ATOOLS::Vec4D& p, double M2, bool anti, const ATOOLS::Vec3D& axis){
  const double m = std::sqrt(std::max(M2,0.0));
  if (m < 1e-8) { THROW(fatal_error, "fixed spin axis needs a massive fermion") }
  const double length_spinaxis = std::sqrt(axis[0]*axis[0] + axis[1]*axis[1] + axis[2]*axis[2]);
  /*std::cout << "FixedAxisBasis called with axis = ("
          << axis[0] << ", "
          << axis[1] << ", "
          << axis[2] << ")"
          << std::endl;

std::cout << "length_spinaxis = " << length_spinaxis << std::endl;*/
  if (length_spinaxis == 0.) { THROW(fatal_error, "spin axis must not be zero") }

  //translate axis to Weylspinors, construct spinors in restframe
  // spinaxis in spherical coordinates \vec{s}=|\vec{s}|(c theta c phi, s theta, s phi, c theta)
  // cos theta = s_z/length_spinaxis (spherical coordinates), phi = atan2(s_y,s_x)
  const double theta = std::acos(std::max(-1.0, std::min(1.0, axis[2]/length_spinaxis)));
  const double phi = (axis[0] != 0. || axis[1] != 0.) ? std::atan2(axis[1], axis[0]) : 0.;

  const double c2 = std::cos(0.5*theta), s2 = std::sin(0.5*theta);
  // eigenstates of spinoperator which is pointing in direction of chosen axis
  const C up[2] = {  std::polar(c2, -0.5*phi), std::polar(s2, +0.5*phi) };   // spin +1/2 \chi_+ = (cos(theta/2)exp(-i phi/2),sin(theta/2)exp(+i phi/2))
  const C dn[2] = { -std::polar(s2, -0.5*phi), std::polar(c2, +0.5*phi) };   // spin -1/2 \chi_- = (-sin(theta/2)exp(-i phi/2),cos(theta/2)exp(+i phi/2))

  // differentiate between particles and antiparticles as in other methodes
  const int    r  = anti ? -1 : +1;
  const double sg = anti ? -1.0 : +1.0;
  const double rm = std::sqrt(m);                       //  sqrt(m) * (chi, +-chi)
  ATOOLS::Spinor_Boost boost(p);                        // p auf der Massenschale, im Frame F
  // build a vector which will be filled later
  std::vector<Polarization_Spinor> s; s.reserve(2);
  for (int h : {+1, -1}) {                              // Position 0: h=+1, Position 1: h=-1 (like FromComix)
    C w[2];
    for (int a = 0; a < 2; ++a)
      w[a] = anti ? (h > 0 ? dn[a] : -up[a]) : (h > 0 ? up[a] : dn[a]);   // v: eta = -i sigma_2 chi*, Konvention
    //construct 4component spinor
    METOOLS::CSpinor<double> c(r, +1, rm*w[0], rm*w[1], sg*rm*w[0], sg*rm*w[1]);
    boost.BoostBack(c);                                 // restframe -> Frame F,  Boost
    c.SetH(((h > 0) == (r > 0)) ? 0 : 1);               // set helicity lables
    c.SetOn();
    s.emplace_back(c, p, M2, h, anti, true);
  }
  return Polarization_Spinor_Basis(std::move(s));
  
}

void METOOLS::Polarization_Spinor_Basis::BoostBack(const ATOOLS::Vec4D& beta) {
  // methode for spinor boost (need to boost back to the labframe)
  // if beta is zero we dont need a boost
  if (beta== ATOOLS::Vec4D(0.,0.,0.,0.)) return;
  
  // basis needs to have two spinors
  if (m_s.size() != 2) {
        std::cerr << "ERROR: unexpected basis size=" << m_s.size() << std::endl;
        THROW(fatal_error, "Invalid spinor basis size");
    }
  
  ATOOLS::Spinor_Boost boost(beta);

  // each component of spinor vector gets a boost
  for (size_t i(0); i<m_s.size(); ++i) {
    
    if (m_s[i].B() < 0){ //row spinor ubar is replaced by ubar*S^-1 (thats why I need to make it a collumn) 
      METOOLS::CSpinor<double> tmp = m_s[i].Bar();
      boost.BoostBack(tmp); // spinor is boosted back in Labframe
      tmp = tmp.Bar(); 
      static_cast<METOOLS::CSpinor<double>&>(m_s[i]) = tmp; 
    }
    else{ //collumn spinor u is replaced by S*u
      boost.BoostBack(m_s[i]); // spinor is boosted back in Labframe
    }
  }
}

void Polarization_Vector::Init(Vec4D p, Vec4D ref_mom)
{
  if (ref_mom.Abs2() > 1e-8) {
    THROW(fatal_error, "new reference vector has to be light-like")
  }
  m_k=ref_mom;
  m_kp=SpinorType(1,m_k);
  m_km=SpinorType(-1,m_k);

  push_back(EMP(p));
  push_back(EMM(p));
  push_back(EML(p));
  push_back(Vec4C(Complex(0.,0.), Complex(0.,0.), Complex(0.,0.),
                  Complex(0.,0.)));
}

Vec4C Polarization_Vector::VT(const SpinorType &a,const SpinorType &b)
{
  Vec4C e;
  e[0]=a.U1()*b.U1()+a.U2()*b.U2();
  e[SpinorType::R3()]=a.U1()*b.U1()-a.U2()*b.U2();
  e[SpinorType::R1()]=a.U1()*b.U2()+a.U2()*b.U1();
  e[SpinorType::R2()]=Complex(0.0,1.0)*(a.U1()*b.U2()-a.U2()*b.U1());
  return e;
} 

Vec4C Polarization_Vector::EM(const Vec4D &p)
{
  SpinorType pp(1,p);
  Vec4C e(VT(pp,m_km));
  return e/(sqrttwo*std::conj(m_kp*pp));
}

Vec4C Polarization_Vector::EP(const Vec4D &p)
{
  SpinorType pm(-1,p);
  Vec4C e(VT(m_kp,pm));
  return e/(sqrttwo*std::conj(m_km*pm));
}

Vec4C Polarization_Vector::EMM(const Vec4D &p)
{
  return EM(p-p.Abs2()/(2.0*m_k*p)*m_k);
}

Vec4C Polarization_Vector::EMP(const Vec4D &p)
{
  return EP(p-p.Abs2()/(2.0*m_k*p)*m_k);
}

Vec4C Polarization_Vector::EML(const Vec4D &p)
{
  double a(p.Abs2()/(2.0*m_k*p));
  Vec4D b(p-a*m_k);
  SpinorType bm(-1,b), bp(1,b), am(-1,m_k), ap(1,m_k);
  Vec4C e(VT(bp,bm)-a*VT(ap,am));
  return e/(2.0*p.Mass());
}


Polarization_Tensor::Polarization_Tensor(Vec4D p, double m2, bool anti,
                                         bool out) : std::vector<CMatrix>()
{
  Polarization_Vector eps(p,m2);
  
  CMatrix tensor(4);
  for(int mu = 0; mu < 4; mu++){
    for(int nu = 0; nu < 4; nu++){
      Complex eps_munu = (eps[0][mu]*eps[0][nu]);
      tensor[mu][nu] = eps_munu;
    }
  }
  push_back(tensor);

  for(int mu = 0; mu < 4; mu++){
    for(int nu = 0; nu < 4; nu++){
      Complex eps_munu = (eps[0][mu]*eps[2][nu]+eps[2][mu]*
                          eps[0][nu])/sqrt(2.0);
      tensor[mu][nu] = eps_munu;
    }
  }
  push_back(tensor);

  for(int mu = 0; mu < 4; mu++){
    for(int nu = 0; nu < 4; nu++){
      Complex eps_munu = (eps[0][mu]*eps[1][nu]+eps[1][mu]*
                          eps[0][nu]
                          -2.0*eps[2][mu]*eps[2][nu])/sqrt(6.0);
      tensor[mu][nu] = eps_munu;
    }
  }
  push_back(tensor);

  for(int mu = 0; mu < 4; mu++){
    for(int nu = 0; nu < 4; nu++){
      Complex eps_munu = (eps[1][mu]*eps[2][nu]+eps[2][mu]*
                          eps[1][nu])/sqrt(2.0);
      tensor[mu][nu] = eps_munu;
    }
  }
  push_back(tensor);

  for(int mu = 0; mu < 4; mu++){
    for(int nu = 0; nu < 4; nu++){
      Complex eps_munu = (eps[1][mu]*eps[1][nu]);
      tensor[mu][nu] = eps_munu;
    }
  }
  push_back(tensor);
}


double g(int mu, int nu)
{
  if (mu<0 || mu>3 || nu<0 || nu>3)
    std::cout<<"wrong indices in g(mu, nu)."<<std::endl;
  if (mu!=nu) return 0.0;
  if (mu==0) return 1.0;
  if (mu>0 && mu<4) return -1.0;
  return 0.0;
}

double S(int mu, int nu, Vec4D p)
{
  return p[mu]*p[nu]/p.Abs2()-g(mu, nu);
}

void Polarization_Vector::Test(Vec4D p)
{
  bool massless(IsZero(p.Mass(),1e-6));

  std::cout<<METHOD<<": Testing transversality..."<<std::endl;
  bool success=true;
  for(int s=0;s<(massless?2:3);s++) {
    Complex d = (*this)[s]*p;
    if(!IsZero(d)) {
      success=false;
      msg_Out()<<"s="<<s<<std::endl;
      msg_Out()<<"  d="<<d<<" should be: 0.0"<<std::endl;
    }
  }
  std::cout<<METHOD<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;

  std::cout<<METHOD<<": Testing orthogonality..."<<std::endl;
  success=true;
  for(int s=0;s<(massless?2:3);s++) {
    for(int sp=0;sp<(massless?2:3);sp++) {
      Complex d = conj((*this)[s])*(*this)[sp];
      if( (s==sp && !IsEqual(d,Complex(-1.0,0.0))) ||
          (s!=sp && !IsZero(d))) {
        success=false;
        msg_Out()<<"s="<<s<<" sp="<<sp<<std::endl;
        msg_Out()<<"  d="<<d<<" should be: "<<(s==sp?-1.0:0.0)<<std::endl;
      }
    }
  }
  std::cout<<METHOD<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;

  std::cout<<METHOD<<": Testing completeness..."<<std::endl;
  success=true;
  for(int mu=0;mu<4;mu++) {
    for(int nu=0;nu<4;nu++) {
      Complex d(0.0,0.0);
      Complex ref;
      if (massless) {
        for(int s=0;s<2;s++) {
          d+=conj((*this)[s])[nu]*(*this)[s][mu];
        }
        Vec4D q(p[0], -p[1], -p[2], -p[3]);
        ref=(p[mu]*q[nu]+p[nu]*q[mu])/(p*q)-g(mu, nu);
      }
      else {
        for(int s=0;s<3;s++) {
          d+=conj((*this)[s])[nu]*(*this)[s][mu];
        }
        ref=p[mu]*p[nu]/p.Abs2()-g(mu, nu);
      }
      if(!IsEqual(d,ref)) {
        success=false;
        msg_Out()<<"  mu="<<mu<<std::endl;
        msg_Out()<<"    nu="<<nu<<std::endl;
        msg_Out()<<"      d="<<d<<std::endl;
        msg_Out()<<"      r="<<ref<<std::endl;
      }
    }
  }
  std::cout<<METHOD<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;
}


std::vector<std::vector<Complex>>
Polarization_Spinor_Basis::BasisTrafo(const Polarization_Spinor_Basis& old_basis, bool pol_checks) const
{
    const size_t n  = 2;
    const size_t nc = 4;
    const bool anti = (*this)[0].IsAnti();

    for (size_t i = 0; i < n; ++i)
    if ((*this)[i].B() != old_basis[i].B() || (*this)[i].R() != old_basis[i].R()){
      THROW(fatal_error, "BasisTrafo: bases differ in B() or R()")
    }
   
    if (size() != n || old_basis.size() != n) {
        THROW(fatal_error,"BasisTrafo: spinor bases must contain exactly two spinors");
    }
    
  //std::array<std::array<Complex,3>, 3> array_old_basis;
  //std::array<std::array<Complex,3>, 3> array_old_basis_inv;
  //std::array<std::array<Complex,3>, 3> array_new_basis;
    // maybe switch to arrays as in the vectorboson part? then it would be consistent
    // G_jk = <old_j|old_k> and rhs = <old_j|new_i>
    Complex G[2][2]   = {};
    Complex rhs[2][2] = {};
    Complex Ginv[2][2] = {};
    // Gram matrix
    for (size_t j = 0; j < n; ++j) {
        for (size_t k = 0; k < n; ++k) {
            for (size_t mu = 0; mu < nc; ++mu) {
                G[j][k] += conj(old_basis[j][mu]) * old_basis[k][mu];
            }
        }
    }

    // Right-hand side  
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t mu = 0; mu < nc; ++mu) {
                rhs[j][i] += conj(old_basis[j][mu]) * (*this)[i][mu];
            }
        }
    }

    // Inverese of Gram matrix
    const Complex det = G[0][0] * G[1][1] - G[0][1] * G[1][0];
    static const bool pol_dbg = (std::getenv("POL_DEBUG") != nullptr);
    static long nE = 0;
    if (pol_dbg && nE < 50) {
      // für zwei euklidisch orthogonale Spinoren gleicher Norm: rel_det == 1 und G00 == G11
      const double rel = std::abs(det) / (std::abs(G[0][0]) * std::abs(G[1][1]));
      if (std::abs(rel - 1.0) > 1e-6 || std::abs(G[0][0]/G[1][1] - 1.0) > 1e-6) {
        ++nE;
        std::cerr << "POLDBG E gram rel_det=" << rel << " G00=" << G[0][0]
                  << " G11=" << G[1][1] << " G01=" << G[0][1] << std::endl;
      }
    }

    if (std::abs(det) < 1e-14) {
        THROW(fatal_error,
              "BasisTrafo: old basis is linearly dependent");
    }

    Ginv[0][0] =  G[1][1] / det;
    Ginv[0][1] = -G[0][1] / det;
    Ginv[1][0] = -G[1][0] / det;
    Ginv[1][1] =  G[0][0] / det;

    // Calculate transformation coefficients (2x2 matrix)
    std::vector<std::vector<Complex>> coeff(n, std::vector<Complex>(n, Complex(0.0, 0.0)));
    // coeff[i][j]: new_i = sum_j coeff[i][j] old_j  
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k < n; ++k) {
                coeff[i][j] += Ginv[j][k] * rhs[k][i];
            }
        }
    }
    
    // Reconstruction test (braucht Array-Reihenfolge, daher VOR dem Umsortieren)
    if (pol_checks) {
      for (size_t i = 0; i < n; ++i) {
        double error2 = 0.0, norm2 = 0.0;
        for (size_t mu = 0; mu < nc; ++mu) {
          Complex reconstructed(0.0, 0.0);
          for (size_t j = 0; j < n; ++j)
          reconstructed += coeff[i][j] * old_basis[j][mu];
          error2 += std::norm((*this)[i][mu] - reconstructed);
          norm2  += std::norm((*this)[i][mu]);
        }
      const double rel_error = norm2 > 0.0 ? std::sqrt(error2 / norm2) : 0.0;
      std::cout << "BasisTrafo: spinor " << i
                << ", relative reconstruction error = " << rel_error << '\n';
      }
    }
    //return coeff;
    // Umsortieren nach Helizitätsindex (früher BasisTrafoTensor)
    std::vector<std::vector<Complex>> T(n, std::vector<Complex>(n, Complex(0.0, 0.0)));
    for (size_t i = 0; i < n; ++i) {
      const size_t Hi = (*this)[i].H();
      if (Hi > 1) THROW(fatal_error, "BasisTrafo: H index of new basis not set");
      for (size_t j = 0; j < n; ++j) {
        const size_t Hj = old_basis[j].H();
        if (Hj > 1) THROW(fatal_error, "BasisTrafo: H index of old basis not set");
        T[Hi][Hj] = coeff[i][j];
      }
    }
  return T;
}


vector<vector<Complex>> Polarization_Vector::BasisTrafo(const Polarization_Vector& old_basis, bool pol_checks) const {
  // TODO: Generalization to other particles than massive spin 1 particles
  // TODO: Avoid matrix formulation
  int m_nhel = old_basis.size();
  vector<vector<Complex>> coeff(m_nhel, vector<Complex>(m_nhel, Complex(0, 0)));
  if (m_nhel != this->size()){
    THROW(fatal_error, "polarisation vectors in new and old basis describes particles with different helicity "
                       "degrees of freedom!")
  }
  if (m_nhel != 3){
    THROW(not_implemented, "basis trafo not implemented for others then massive vector bosons")
  }
  std::array<std::array<Complex,3>, 3> array_old_basis;
  std::array<std::array<Complex,3>, 3> array_old_basis_inv;
  std::array<std::array<Complex,3>, 3> array_new_basis;
  // Inverse of matrix of old basis, using explizit form for 3x3 matrix inverse (polarisation components as rows)
  // determinante of 3*3 matrix (Sarrus rule)
  Complex det = old_basis[0][1] * old_basis[1][2] * old_basis[2][3]
                + old_basis[0][2] * old_basis[1][3] * old_basis[2][1]
                + old_basis[0][3] * old_basis[1][1] * old_basis[2][2]
                - old_basis[0][3] * old_basis[1][2] * old_basis[2][1]
                - old_basis[0][1] * old_basis[1][3] * old_basis[2][2]
                - old_basis[0][2] * old_basis[1][1] * old_basis[2][3];
  if (abs(det.real()) < 1e-8 && abs(det.imag()) < 1e-8){
    std::cout << "determinante is" << det << std::endl;
    THROW(fatal_error, "matrix of polarisation vectors in old spin basis is not invertible")
  }
  // inverse
  array_old_basis_inv[0][0]= (Complex(1, 0) / det)*(old_basis[1][2]*old_basis[2][3]-old_basis[1][3]*old_basis[2][2]);
  array_old_basis_inv[0][1]= (Complex(1, 0) / det)*(old_basis[0][3]*old_basis[2][2]-old_basis[0][2]*old_basis[2][3]);
  array_old_basis_inv[0][2]= (Complex(1, 0) / det)*(old_basis[0][2]*old_basis[1][3]-old_basis[0][3]*old_basis[1][2]);
  array_old_basis_inv[1][0]= (Complex(1, 0) / det)*(old_basis[1][3]*old_basis[2][1]-old_basis[1][1]*old_basis[2][3]);
  array_old_basis_inv[1][1]= (Complex(1, 0) / det)*(old_basis[0][1]*old_basis[2][3]-old_basis[0][3]*old_basis[2][1]);
  array_old_basis_inv[1][2]= (Complex(1, 0) / det)*(old_basis[0][3]*old_basis[1][1]-old_basis[0][1]*old_basis[1][3]);
  array_old_basis_inv[2][0]= (Complex(1, 0) / det)*(old_basis[1][1]*old_basis[2][2]-old_basis[1][2]*old_basis[2][1]);
  array_old_basis_inv[2][1]= (Complex(1, 0) / det)*(old_basis[0][2]*old_basis[2][1]-old_basis[0][1]*old_basis[2][2]);
  array_old_basis_inv[2][2]= (Complex(1, 0) / det)*(old_basis[0][1]*old_basis[1][2]-old_basis[0][2]*old_basis[1][1]);

  // formulate polarisation vector in new and old basis as array for easier matrix multiplikation afterwards
  for (size_t i(0); i<m_nhel; i++){
    for (size_t j(0); j<m_nhel; j++){
      array_new_basis[i][j] = (*this)[i][j+1];
      array_old_basis[i][j] = old_basis[i][j+1];
    }
  }
  // calculate basis transformation matrix: coeff = new_basis * (old_basis)^-1; each row contains the coeff for one
  // polarisation vector in new basis
  Complex tmp(0, 0);
  Complex test(0, 0);
  for (size_t i(0); i<m_nhel; i++){
    Complex zero_comp(0, 0), one_comp(0, 0), two_comp(0, 0), three_comp(0, 0);
    for (size_t j(0); j<m_nhel; j++){
      tmp = Complex(0, 0);
      test = Complex(0, 0);
      for (size_t k(0); k<m_nhel; k++){
        tmp += (array_new_basis[i][k] * array_old_basis_inv[k][j]);
        test += (array_old_basis_inv[i][k] * array_old_basis[k][j]);
      }

      coeff[i][j] = tmp;

      // test, whether inverse matrix is calculated correctly
      if ((i==j && (abs(test.real()-1)>1e-8 || abs(test.imag())>1e-8)) || (i!=j &&
                                                                           (abs(test.real())>1e-8 || abs(test.imag())>1e-8))){
        THROW(fatal_error, "multiplication of matrix and its inverse does not result in identity matrix")
      }
      // test, whether transformation also works for the zeroth component of the polarisation vectors
      zero_comp += coeff[i][j] * old_basis[j][0];
      // test system of equation's solution
      one_comp += coeff[i][j] * old_basis[j][1];
      two_comp += coeff[i][j] * old_basis[j][2];
      three_comp += coeff[i][j] * old_basis[j][3];
    }
    if (pol_checks) {
      if (((fabs(zero_comp.real()) > 1e-8 || fabs((*this)[i][0].real()) > 1e-8) &&
           (((*this)[i][0] - zero_comp).real() > fabs(zero_comp.real()) * 1e-8)) ||
          ((fabs(zero_comp.imag()) > 1e-8 || fabs((*this)[i][0].imag()) > 1e-8) &&
           (((*this)[i][0] - zero_comp).imag() > fabs(zero_comp.imag()) * 1e-8))) {
        std::cout << "Polarization_Warning in " << METHOD <<
                  ": Testing polarisation vector transformation's system of equations - "
                  "zeroth component of polarization vector failed..." << std::endl;
        msg_Out() << "zeroth component of the new polarization vector calculated from linear superposition "
                  << std::setprecision(20) << (*this)[i][0] << std::endl;
        msg_Out() << "has to be the same as the zeroth component in new "
                     "polarization vector" << std::setprecision(20) <<
                  zero_comp << std::endl;
      }
      if (((fabs(one_comp.real()) > 1e-8 || fabs((*this)[i][1].real()) > 1e-8) &&
           (((*this)[i][1] - one_comp).real() > fabs(one_comp.real()) * 1e-8)) ||
          ((fabs(one_comp.imag()) > 1e-8 || fabs((*this)[i][1].imag()) > 1e-8) &&
           (((*this)[i][1] - one_comp).imag() > fabs(one_comp.imag()) * 1e-8))) {
        std::cout << "Polarization_Warning in " << METHOD <<
                  ": Testing polarisation vector transformation's system of equations - "
                  "first component of polarization vector failed..." << std::endl;
        msg_Out() << "first component of the new polarization vector calculated from linear superposition "
                  << std::setprecision(20) << (*this)[i][1] << std::endl;
        msg_Out() << "has to be the same as the first component in new polarization vector" <<
                  std::setprecision(20) << one_comp << std::endl;
      }
      if (((fabs(two_comp.real()) > 1e-8 || fabs((*this)[i][2].real()) > 1e-8) &&
           (((*this)[i][2] - two_comp).real() > fabs(two_comp.real()) * 1e-8)) ||
          ((fabs(two_comp.imag()) > 1e-8 || fabs((*this)[i][2].imag()) > 1e-8) &&
           (((*this)[i][2] - two_comp).imag() > fabs(two_comp.imag()) * 1e-8))) {
        std::cout << "Polarization_Warning in " << METHOD <<
                  ": Testing polarisation vector transformation's system of equations - "
                  "second component of polarization vector failed..." << std::endl;
        msg_Out() << "second component of the new polarization vector calculated from linear superposition "
                  << std::setprecision(20) << (*this)[i][2] << std::endl;
        msg_Out() << "has to be the same as the second component in new polarization vector" <<
                  std::setprecision(20) << two_comp << std::endl;
      }
      if (((fabs(three_comp.real()) > 1e-8 || fabs((*this)[i][3].real()) > 1e-8) &&
           (((*this)[i][3] - three_comp).real() > fabs(three_comp.real()) * 1e-8)) ||
          ((fabs(three_comp.imag()) > 1e-8 || fabs((*this)[i][3].imag()) > 1e-8) &&
           (((*this)[i][3] - three_comp).imag() > fabs(three_comp.imag()) * 1e-8))) {
        std::cout << "Polarization_Warning in " << METHOD <<
                  ": Testing polarisation vector transformation's system of equations - "
                  "third component of polarization vector failed... " << std::endl;
        msg_Out() << "third component of the new polarization vector calculated from linear superposition "
                  << std::setprecision(20) << (*this)[i][3] << std::endl;
        msg_Out() << "has to be the same as the third component in new polarization vector" <<
                  std::setprecision(20) << three_comp << std::endl;
      }
    }
  }

  // test, whether transformation matrix is unitary
  if (pol_checks){
    for (size_t i(0); i<m_nhel; i++){
      for (size_t j(0); j<m_nhel; j++){
        tmp = Complex(0,0);
        for (size_t k(0); k<m_nhel; k++){
          tmp += coeff[i][k] * conj(coeff[j][k]);
        }
        if ((i==j && (abs((tmp-Complex(1, 0)).real()) > 1e-8 || abs(tmp.imag()) > 1e-8)) ||
            (i!=j && (abs(tmp.real()) > 1e-8 || abs(tmp.imag()) > 1e-8))) {
          std::cout<<"Polarization_Warning in "<< METHOD <<
                   ": Testing unitarity of transformation matrix failed..." << std::endl;
          msg_Out() << "failed for matrix entry" << i << j << "of unit matrix" << std::endl;
          msg_Out() << std::setprecision(20) << "actual value of this entry is " << tmp << std::endl;
        }
      }
    }
  }
  return coeff;
}

void Polarization_Tensor::Test(Vec4D p)
{
  bool massless(IsZero(p.Mass(),1e-6));
  if (massless) {
    THROW(not_implemented, "Massless polarisation tensors not implemented.");
  }
  
  bool success = true;
  std::cout<<METHOD<<": Testing symmetry..."<<std::endl;
  for(int s=0;s<5;s++) {
    for(int mu=0;mu<4;mu++) {
      for(int nu=mu+1;nu<4;nu++) {
        if(!IsEqual((*this)[s][mu][nu],(*this)[s][nu][mu])) {
        success=false;
        msg_Out()<<"s="<<s<<std::endl;
        msg_Out()<<"  eps["<<mu<<"]["<<nu<<"]="<<(*this)[s][mu][nu]<<std::endl
                 <<"  eps["<<nu<<"]["<<mu<<"]="<<(*this)[s][nu][mu]<<std::endl;
        }
      }
    }
  }
  std::cout<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;

  success=true;
  std::cout<<METHOD<<": Testing transversality..."<<std::endl;
  for(int s=0;s<5;s++) {
    Vec4C test1;
    for(int nu=0;nu<4;nu++) {
      for(int mu=0;mu<4;mu++) {
        double pmu = mu==0 ? p[mu] : -p[mu];
        test1[nu] += (*this)[s][mu][nu]*pmu;
      }
      if(!IsZero(test1[nu])) {
        success=false;
        msg_Out()<<"s="<<s<<std::endl;
        msg_Out()<<"  test1["<<nu<<"]="<<test1[nu]<<std::endl;
      }
    }
  }
  std::cout<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;

  success=true;
  std::cout<<METHOD<<": Testing tracelessness..."<<std::endl;
  for(int s=0;s<5;s++) {
    Complex d(0.0,0.0);
    for(int mu=0;mu<4;mu++) {
      double facmu = mu==0 ? 1.0 : -1.0;
      // should the metric go here, or is it really a trace?
      d += facmu*(*this)[s][mu][mu];
    }
    if(!IsZero(d)) {
      success=false;
      msg_Out()<<"s="<<s<<std::endl;
      msg_Out()<<"  d="<<d<<std::endl;
    }
  }
  std::cout<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;

  success=true;
  std::cout<<METHOD<<": Testing orthonormality..."<<std::endl;
  for(int s=0;s<5;s++) {
    for(int sp=0;sp<5;sp++) {
      Complex d(0.0,0.0);
      for(int nu=0;nu<4;nu++) {
        for(int mu=0;mu<4;mu++) {
          double facmu = mu==0 ? 1.0 : -1.0;
          double facnu = nu==0 ? 1.0 : -1.0;
          d += facmu*facnu*(*this)[s][mu][nu]*(*this)[sp].Conjugate()[mu][nu];
        }
      }
      if( (s==sp && !IsEqual(d,Complex(1.0,0.0))) ||
          (s!=sp && !IsZero(d))) {
        success=false;
        msg_Out()<<"s="<<s<<" sp="<<sp<<std::endl;
        msg_Out()<<"  d="<<d<<" should be: "<<(s==sp?1.0:0.0)<<std::endl;
      }
    }
  }
  std::cout<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;

  success=true;
  std::cout<<METHOD<<": Testing completeness..."<<std::endl;
  for(int mu=0;mu<4;mu++) {
    for(int nu=0;nu<4;nu++) {
      for(int rho=0;rho<4;rho++) {
        for(int sigma=0;sigma<4;sigma++) {
          Complex d(0.0,0.0);
          for(int s=0;s<5;s++) {
            d+=(*this)[s][mu][nu]*(*this)[s].Conjugate()[rho][sigma];
          }
          Complex ref=S(mu,rho,p)*S(nu,sigma,p)/2.0+
                      S(mu,sigma,p)*S(nu,rho,p)/2.0-
                      S(mu,nu,p)*S(rho,sigma,p)/3.0;
          if(!IsEqual(d,ref)) {
            success=false;
            msg_Out()<<"  mu="<<mu<<std::endl;
            msg_Out()<<"    nu="<<nu<<std::endl;
            msg_Out()<<"      rho="<<rho<<std::endl;
            msg_Out()<<"        sigma="<<sigma<<std::endl;
            msg_Out()<<"          d="<<d<<std::endl;
            msg_Out()<<"          r="<<ref<<std::endl;
          }
        }
      }
    }
  }
  std::cout<<"... "<<(success?"passed":"failed")<<std::endl<<std::endl;
}

