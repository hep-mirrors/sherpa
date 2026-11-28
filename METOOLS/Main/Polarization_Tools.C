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

namespace {
  typedef std::complex<double> C;

  // Phase, die die Basis starr unter Drehungen um z macht.
  // Bedingung: arg u[c] = sigma_c * phi/2 + const, sigma = (-1,+1,-1,+1), phi = Azimut von p.
  C RigidPhase(const C u[4], const ATOOLS::Vec4D& p)
  {
    double umax = 0.;
    for (size_t a = 0; a < 4; ++a) umax = std::max(umax, std::abs(u[a]));
    if (umax == 0.) return C(1., 0.);
    size_t c = 0;
    while (c < 3 && std::abs(u[c]) < 1e-9*umax) ++c;   // Betraege sind drehinvariant: gleiche Komponente
    const double sigma = (c % 2 == 0) ? -1.0 : +1.0;
    const double phi   = std::atan2(p[2], p[1]);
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

void Polarization_Spinor::Init(Vec4D p, Vec4D ref_mom)
{
    if (std::fabs(ref_mom.Abs2()) > 1e-8) {
        THROW(fatal_error,
              "new reference vector has to be light-like")
    }

    m_k = ref_mom;
    m_kp = SpinorType(+1, m_k);
    m_km = SpinorType(-1, m_k);

}
Polarization_Spinor_Basis::Polarization_Spinor_Basis(const ATOOLS::Vec4D& p,double M2,const ATOOLS::Vec4D& ref_mom,bool anti, bool out)
{
    m_s.reserve(2);
    // Helicity -1
    m_s.emplace_back(p, M2, +1, ref_mom, anti, out);
    // Helicity +1
    m_s.emplace_back(p, M2, -1, ref_mom, anti, out);

}

Polarization_Spinor_Basis::Polarization_Spinor_Basis(const ATOOLS::Vec4D& p,double M2,bool anti,bool out)
  : Polarization_Spinor_Basis(p,M2,ATOOLS::Vec4D(1.0, 0.0, 1.0, 0.0),anti,out)
{
}

void Polarization_Spinor::FillComponents()
{
  const double m = std::sqrt(std::max(m_M2, 0.0));

  const int r   = m_anti ? -1 : +1;    // u / v, wie ConstructJ (m_anti = physikalische Flavour)
  const int b   = +1;                  // immer Spaltenspinor
  const int hel = -m_hel;              // Referenzspinor: umgekehrte Helizitaet (Kleiss-Stirling)

  METOOLS::CSpinor<double> ref(r, b, hel, m_k, 0, 0, 0, 0, 0.0, 1);   // masselos erzwingen

  const double pk = m_p * m_k;
  if (!(pk > 1e-12*std::abs(m_p[0])*std::abs(m_k[0])))
    THROW(fatal_error, "p and ref_mom are (anti)parallel or invalid: p.k <= 0")
  const double N = std::sqrt(2.0*pk);

  // pslash in der Weyl-Darstellung (wie im Header C_Spinor.H)
  const C pp(m_p[0]+m_p[3], 0.), pm(m_p[0]-m_p[3], 0.);
  const C pt(m_p[1], m_p[2]),    ptc(m_p[1], -m_p[2]);
  const C t[4] = { pm*ref[2] - ptc*ref[3],
                  -pt*ref[2] + pp*ref[3],
                   pp*ref[0] + ptc*ref[1],
                   pt*ref[0] + pm*ref[1] };

  // u: (pslash + m), v: (pslash - m). Bei MassSign<0 dreht Comix dieses Vorzeichen (siehe Construct).
  const double sgn = (r > 0) ? +1.0 : -1.0;
  C u[4];
  for (size_t a = 0; a < 4; ++a) u[a] = (t[a] + sgn*m*ref[a]) / N;

  const C ph = RigidPhase(u, m_p);
  for (size_t a = 0; a < 4; ++a) m_u[a] = ph * u[a];

  static_cast<METOOLS::CSpinor<double>&>(*this) =
      METOOLS::CSpinor<double>(r, b, m_u[0], m_u[1], m_u[2], m_u[3]);

  // H-Flag wie in FromComix / ConstructJ (first_branch == anti)
  const bool first_branch = (r < 0);
  this->SetH(m_hel > 0 ? (first_branch ? 1 : 0) : (first_branch ? 0 : 1));
  this->SetOn();     // masselos: bis auf Rundungsrauschen eine Haelfte; die Lorentz-Calculators verzweigen auf On()
}
/*void Polarization_Spinor::FillComponents()
{  
  // method to construct spinors like in comix from 
  //TODO: avoid this, I think its unneccasary, i can directly use CSpinors
  // just have to make sure that init fits
  typedef std::complex<double> C;
  
  const double m = sqrt(std::max(m_M2, 0.0));

  //particles: h=-1 antiparticles: h=+1
  //const int hel = m_anti ? m_hel : -m_hel;
  const int hel = m_hel;

  // construct column spinor, r=+1 particle (u), r=-1 antiparticle (v)
  const int r = m_anti ? -1 : +1;
  //const int b = +1;
  const int m_out_sign = m_out ? -1 : +1;

  //const bool first_branch = m_anti ^ (m_out_sign > 0);

  //const int r = first_branch ? -1 : +1;
  const int b = +1;  // Wichtig: eigene Spinorkonstruktion!

  // const int hel = m_hel; // zunächst unverändert testen

  METOOLS::CSpinor<double> spinor(r, b, hel, m_k);
  
  // reference momentum normalization
  const double pk = m_p * m_k;            // Minkowski-Produkt
  //std::cout << "FC 3: p.k=" << pk << std::endl;

  if (pk < 1e-12) {
    THROW(fatal_error, "p and ref_mom are (anti)parallel: p.k = 0")
  }
  const double N = sqrt(2.0 * pk);

  // momentum components
  const double p0 = m_p[0], p1 = m_p[1], p2 = m_p[2], p3 = m_p[3];
  const C i(0.0, 1.0);

  // p·sigma = ((p3, p1 - i p2), (p1 + i p2, -p3)) Pauli Matrizen
  // weyl representation of p.sigma and p.bar_sigma
  const C s00 = p3,          s01 = p1 - i*p2;
  const C s10 = p1 + i*p2,   s11 = -p3;

  // (pslash uk): oben = (p0 - p·sigma) * uk[2..3], unten = (p0 + p·sigma) * uk[0..1]
  // for massive spinors -> have to take into account that is done another way for adjoint spinors
  // apply p splash to the reference vector
  C t[4];
  t[0] = (p0 - s00)*spinor[2] - s01*spinor[3];
  t[1] = -s10*spinor[2] + (p0 - s11)*spinor[3];
  t[2] = (p0 + s00)*spinor[0] + s01*spinor[1];
  t[3] = s10*spinor[0] + (p0 + s11)*spinor[1];

  // construct the massive spinor
  //const double phi = std::atan2(m_p[2], m_p[1]);
  //const double sign = m_anti ? -1.0 : +1.0;
  const double sign = (r>0) ? +1.0 : -1.0;
  //const std::complex<double> ph = std::polar(1.0, sign * m_hel * phi / 2.0);
  //for (size_t a = 0; a < 4; ++a) m_u[a] *= ph;
  //for (size_t a(0); a<4; ++a) m_u[a] = (t[a] + sign*m*spinor[a]) / N;
  C u[4];
  for (size_t a = 0; a < 4; ++a) u[a] = (t[a] + sign*m*spinor[a]) / N;
  //for (size_t a(0); a<4; ++a) m_u[a] = (t[a] + sign*m*spinor[a]) / N;
  const C ph = RigidPhase(u, m_p);
  for (size_t a = 0; a < 4; ++a) m_u[a] = ph * u[a];
  
  // have to check if necessary
  //const double phi = std::atan2(m_p[2], m_p[1]);
  //const double s   = m_anti ? -1.0 : +1.0;
  //const std::complex<double> ph = std::polar(1.0, s * m_hel * phi / 2.0);

  static_cast<METOOLS::CSpinor<double>&>(*this) =
      METOOLS::CSpinor<double>(r, b, m_u[0], m_u[1], m_u[2], m_u[3]);
  //for (size_t a = 0; a < 4; ++a) m_u[a] *= ph;
  //static_cast<METOOLS::CSpinor<double>&>(*this) =
    //  METOOLS::CSpinor<double>(r, b, m_u[0], m_u[1], m_u[2], m_u[3]);

  // H-Flag wie in FromComix / ConstructJ (first_branch == anti)
  const bool first_branch = (r < 0);
  this->SetH(m_hel > 0 ? (first_branch ? 1 : 0) : (first_branch ? 0 : 1));
  this->SetOn();
  
}*/

Polarization_Spinor::Polarization_Spinor(Vec4D p, double M2, int h, Vec4D ref_mom, bool anti, bool out)
    : m_hel(h), m_p(p), m_ref(ref_mom), m_M2(M2), m_anti(anti), m_out(out)
{
    if (h != 1 && h != -1) {
        THROW(fatal_error, "helicity must be +1 or -1")
    }

    Init(p, ref_mom);
    FillComponents();
}

Polarization_Spinor::Polarization_Spinor(const METOOLS::CSpinor<double>& s,
                                         const ATOOLS::Vec4D& p, double M2,
                                         int h, bool anti, bool out)
  : m_hel(h), m_p(p), m_M2(M2), m_anti(anti), m_out(out)
{
  // m_u liegt in der Basisklasse: Zuweisung kopiert Komponenten, r, b, On, H, Farben
  static_cast<METOOLS::CSpinor<double>&>(*this) = s;
}
 Polarization_Spinor_Basis
Polarization_Spinor_Basis::FromComix(const ATOOLS::Vec4D& p, double M2,
                                     int masssign, bool anti, bool out)
{  //method for getting default_spinors directly from COMIX
  // m_out > 0 incoming
  const int m_out = out ? -1 : +1;

  // Entspricht anti ^ (m_dir > 0) in ConstructJ()
  const bool first_branch = anti ^ (m_out > 0);
  const int r = first_branch ? -1 : +1;
  const int b = +1; //anti ? -1 : +1;               u-artig / v-artig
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

void METOOLS::Polarization_Spinor_Basis::BoostBack(const ATOOLS::Vec4D& beta) {
  //ATOOLS::Poincare_Spinor spinboost(beta);       // wie Poincare momboost(beta)

  //QUESTION: is it smart to give beta to this method instead of the spinor?
  if (beta== ATOOLS::Vec4D(0.,0.,0.,0.)) {
     //std::cerr << "[BB] Zero boost, return" << std::endl;
    return;
    }
  if (m_s.size() != 2) {
        std::cerr << "ERROR: unexpected basis size="
                  << m_s.size() << std::endl;

        THROW(fatal_error, "Invalid spinor basis size");
    }
  //TODO: adjungierte spinoren richtig behandeln
  ATOOLS::Spinor_Boost boost(beta);

  // each component of spinor vector gets a boost
  for (size_t i(0); i<m_s.size(); ++i) {
    
    if (m_s[i].B() < 0){
      METOOLS::CSpinor<double> tmp = m_s[i].Bar();
      //m_s[i] = m_s[i].Bar();
      boost.BoostBack(tmp);
      tmp = tmp.Bar();
      //m_s[i] = m_s[i].Bar();
      static_cast<METOOLS::CSpinor<double>&>(m_s[i]) = tmp;
    }
    else{
      boost.BoostBack(m_s[i]);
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
} //Das transformiert den vector dann im Endeffekt?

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
    //Polarization_Spinor_Basis old_work = old_basis;

//Polarization_Spinor_Basis old_work = old_basis;

/*if (old_basis[0].IsAnti()) {
    for (size_t j = 0; j < old_work.size(); ++j) {
        static_cast<METOOLS::CSpinor<double>&>(old_work[j]) =
            old_basis[j].Bar();
    }
}*/

    
    const size_t n  = 2;
    const size_t nc = 4;
    for (size_t i = 0; i < n; ++i)
  if ((*this)[i].B() != old_basis[i].B() || (*this)[i].R() != old_basis[i].R())
    THROW(fatal_error, "BasisTrafo: bases differ in B() or R()")
   
    if (size() != n || old_basis.size() != n) {
        THROW(fatal_error,"BasisTrafo: spinor bases must contain exactly two spinors");
    }
    
    const bool anti = (*this)[0].IsAnti();
    for (size_t i = 0; i < n; ++i) {
        if ((*this)[i].B() != old_basis[i].B() || (*this)[i].R() != old_basis[i].R()) {
            THROW(fatal_error,"BasisTrafo: bases differ in B() or R() (row/column or u/v)");
        }
    }

    Complex G[2][2]   = {};
    Complex rhs[2][2] = {};
    Complex Ginv[2][2] = {};

    // Dirac metric: gamma^0 = diag(1,1,-1,-1)
    const double metric[4] = {1.0, 1.0, 1.0, 1.0};
   /* std::cout << "\n===== OLD BASIS =====\n";

for (size_t i = 0; i < 2; ++i) {
    std::cout << "old[" << i << "]"
              << " B=" << old_work[i].B()
              << " R=" << old_work[i].R()
              << " anti=" << old_work[i].IsAnti()
              << '\n';

    for (size_t mu = 0; mu < 4; ++mu) {
        std::cout << "  [" << mu << "] = "
                  << old_work[i][mu] << '\n';
    }
}

std::cout << "\n===== NEW BASIS =====\n";

for (size_t i = 0; i < 2; ++i) {
    std::cout << "new[" << i << "]"
              << " B=" << (*this)[i].B()
              << " R=" << (*this)[i].R()
              << " anti=" << (*this)[i].IsAnti()
              << '\n';

    for (size_t mu = 0; mu < 4; ++mu) {
        std::cout << "  [" << mu << "] = "
                  << (*this)[i][mu] << '\n';
    }
}*/
    // --------------------------------------------------
    // 1. Gram matrix of the old basis
    // --------------------------------------------------
    for (size_t j = 0; j < n; ++j) {
        for (size_t k = 0; k < n; ++k) {
            for (size_t mu = 0; mu < nc; ++mu) {

                const double g = anti ? metric[mu] : 1.0;
                G[j][k] += g * conj(old_basis[j][mu]) * old_basis[k][mu];
                //G[j][k] += g * conj(old_work[j][mu]) * old_work[k][mu];
            }
        }
    }

    // --------------------------------------------------
    // 2. Right-hand side
    // --------------------------------------------------
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t mu = 0; mu < nc; ++mu) {
                const double g = anti ? metric[mu] : 1.0;
                rhs[j][i] += g * conj(old_basis[j][mu]) * (*this)[i][mu];
                //rhs[j][i] += g * conj(old_work[j][mu]) * (*this)[i][mu];
            }
        }
    }

    // 3. Invert the 2x2 Gram matrix

    const Complex det = G[0][0] * G[1][1] - G[0][1] * G[1][0];

    if (std::abs(det) < 1e-14) {
        THROW(fatal_error,
              "BasisTrafo: old basis is linearly dependent");
    }

    Ginv[0][0] =  G[1][1] / det;
    Ginv[0][1] = -G[0][1] / det;
    Ginv[1][0] = -G[1][0] / det;
    Ginv[1][1] =  G[0][0] / det;

    // --------------------------------------------------
    // 4. Calculate transformation coefficients
    // --------------------------------------------------
    std::vector<std::vector<Complex>> coeff(
        n, std::vector<Complex>(n, Complex(0.0, 0.0)));

    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k < n; ++k) {
                //coeff[i][j] += rhs[k][i] * Ginv[k][j];
                coeff[i][j] += Ginv[j][k] * rhs[k][i];
            }
        }
    }
    for (size_t i = 0; i < 2; ++i) {

    Complex a(0.0, 0.0);
    Complex b(0.0, 0.0);

    // Best fit using ordinary component-wise least squares
    for (size_t j = 0; j < 2; ++j) {
        for (size_t mu = 0; mu < 4; ++mu) {
            a += conj(old_basis[j][mu]) * (*this)[i][mu];
            //a += conj(old_work[j][mu]) * (*this)[i][mu];
            b += conj((*this)[i][mu]) * (*this)[i][mu];
        }
    }

    //std::cout << "new spinor " << i
      //        << " norm = " << b << '\n';
}
    // Print transformation matrix
//std::cout << "\n===== BasisTrafo matrix =====" << std::endl;

/*for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < n; ++j) {
        std::cout << "coeff[" << i << "][" << j << "] = "
                  << coeff[i][j] << std::endl;
    }
  }*/
  pol_checks=false;
   // 6. Reconstruction test
    // --------------------------------------------------
    if (pol_checks) {
        for (size_t i = 0; i < n; ++i) {
            double error2 = 0.0;
            double norm2  = 0.0;

            for (size_t mu = 0; mu < nc; ++mu) {
                Complex reconstructed(0.0, 0.0);

                for (size_t j = 0; j < n; ++j) {
                    reconstructed +=
                        coeff[i][j] * old_basis[j][mu];
                        //coeff[i][j] * old_work[j][mu];
                }

                const Complex diff =
                    (*this)[i][mu] - reconstructed;

                error2 += std::norm(diff);
                norm2  += std::norm((*this)[i][mu]);
            }

            const double rel_error =
                norm2 > 0.0
                ? std::sqrt(error2 / norm2)
                : 0.0;

            std::cout << "BasisTrafo: spinor " << i
                      << ", relative reconstruction error = "
                      << rel_error << '\n';
        }
    }


    return coeff;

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

void Polarization_Spinor_Basis::ApplyRigidityPhase(const ATOOLS::Vec4D& p)
{
  for (size_t i = 0; i < m_s.size(); ++i) {
    const C u[4] = { m_s[i][0], m_s[i][1], m_s[i][2], m_s[i][3] };
    static_cast<METOOLS::CSpinor<double>&>(m_s[i]) *= RigidPhase(u, p);   // respektiert die On-Flags
  }
}

Polarization_Spinor_Basis Polarization_Spinor_Basis::HelicityBasis
(const ATOOLS::Vec4D& p, double M2, int ms, bool anti, bool out)
{
  Polarization_Spinor_Basis b = FromComix(p, M2, ms, anti, out);
  b.ApplyRigidityPhase(p);
  return b;
}

// Polarization_Spinor_Basis (neu): Trafo im Tensor-Index (H) statt in Basispositionen
std::vector<std::vector<Complex>>
Polarization_Spinor_Basis::BasisTrafoTensor(const Polarization_Spinor_Basis& old, bool chk) const
{
  const auto c = BasisTrafo(old, chk);                       // c[i][j]: new_i = sum_j c_ij old_j
  std::vector<std::vector<Complex>> T(2, std::vector<Complex>(2, Complex(0.,0.)));
  for (size_t i = 0; i < 2; ++i)
    for (size_t j = 0; j < 2; ++j) {
      const size_t Hi = (*this)[i].H();
      const size_t Hj = old[j].H();
      if (Hi > 1 || Hj > 1) THROW(fatal_error, "BasisTrafoTensor: H index not set");
      T[Hi][Hj] = c[i][j];
    }
  return T;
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

namespace {
  typedef std::complex<double> C;

  ATOOLS::Vec4D RotZ(const ATOOLS::Vec4D& v, double a) {
    const double c = std::cos(a), s = std::sin(a);
    return ATOOLS::Vec4D(v[0], c*v[1]-s*v[2], s*v[1]+c*v[2], v[3]);
  }

  // Helizitäts-Referenzvektor wie in deinem Code: k = (1, -n)
  ATOOLS::Vec4D HelRef(const ATOOLS::Vec4D& p) {
    const double ps = std::sqrt(p[1]*p[1]+p[2]*p[2]+p[3]*p[3]);
    return ATOOLS::Vec4D(1., -p[1]/ps, -p[2]/ps, -p[3]/ps);
  }

  METOOLS::CSpinor<double> Column(const Polarization_Spinor& s) {
    METOOLS::CSpinor<double> c = s;       // Slicing ist gewollt
    if (c.B() < 0) c = c.Bar();           // sicherheitshalber auf Spaltenform
    return c;
  }
}

void METOOLS::Polarization_Spinor_Basis::SelfTestRigidity
(const ATOOLS::Vec4D& p, double M2, bool anti)
{
  std::cout << "\n=== SelfTestRigidity: anti=" << anti << " p=" << p << " ===\n";
  for (double a : {0.3, 1.7, -2.4}) {
    const ATOOLS::Vec4D pr = RotZ(p, a);
    Polarization_Spinor_Basis b0(p,  M2, HelRef(p),  anti, true);
    Polarization_Spinor_Basis b1(pr, M2, HelRef(pr), anti, true);

    const C S[4] = { std::polar(1.,-a/2), std::polar(1.,a/2),
                     std::polar(1.,-a/2), std::polar(1.,a/2) };

    for (size_t i = 0; i < 2; ++i) {                 // i=0: h=-1, i=1: h=+1
      const int h = i ? +1 : -1;
      const auto u0 = Column(b0[i]);
      const auto u1 = Column(b1[i]);
      C ratio[4];
      double dev = 0.;
      for (size_t c = 0; c < 4; ++c) {
        ratio[c] = u1[c] / (S[c]*u0[c]);
        dev = std::max(dev, std::abs(ratio[c]-ratio[0]));
      }
      const C expect = std::polar(1., (anti ? +1. : -1.) * h * a / 2.);
      std::cout << "  alpha=" << a << " h=" << h
                << "  ratio=" << ratio[0]
                << "  |Komponenten-Abw.|=" << dev
                << "  erwartet(Herleitung)=" << expect << "\n";
    }
  }
  std::cout << "=== Ende SelfTestRigidity ===\n";
}