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

void Polarization_Spinor::Init(
    Vec4D p,
    Vec4D ref_mom)
{
    /*std::cerr << "[INIT 1] Enter"
              << " p=" << p
              << " ref=" << ref_mom
              << " ref2=" << ref_mom.Abs2()
              << std::endl;*/

    if (std::fabs(ref_mom.Abs2()) > 1e-8) {
        THROW(fatal_error,
              "new reference vector has to be light-like")
    }

    m_k = ref_mom;
    m_kp = SpinorType(-1, m_k);
    m_km = SpinorType(+1, m_k);

}
Polarization_Spinor_Basis::Polarization_Spinor_Basis(const ATOOLS::Vec4D& p,double M2,const ATOOLS::Vec4D& ref_mom,bool anti, bool out)
{
    m_s.reserve(2);
    // Helicity -1
    m_s.emplace_back(p, M2, -1, ref_mom, anti, out);
    // Helicity +1
    m_s.emplace_back(p, M2, +1, ref_mom, anti, out);

}

Polarization_Spinor_Basis::Polarization_Spinor_Basis(const ATOOLS::Vec4D& p,double M2,bool anti,bool out)
  : Polarization_Spinor_Basis(p,M2,ATOOLS::Vec4D(1.0, 0.0, 1.0, 0.0),anti,out)
{
}

void Polarization_Spinor::FillComponents()
{  
/*std::cout << "FILL COMPONENTS"
          << " this=" << static_cast<const void*>(this)
          << " anti=" << m_anti
          << " out=" << m_out
          << " hel=" << m_hel
          << " p=" << m_p
          << " k=" << m_k
          << std::endl;*/
  typedef std::complex<double> C;
  //std::cout << "FC 1: start, m_k=" << m_k << " m_p=" << m_p << " hel=" << m_hel << std::endl;
  const double m = sqrt(std::max(m_M2, 0.0));

  //particles: h=-1 antiparticles: h=+1

  // should this be the other way around? ---> checked and is correct
  const int hel = m_anti ? m_hel : -m_hel;
  /*std::cout << "FILL COMPONENTS"
          << " anti=" << m_anti
          << " hel=" << m_hel
          << std::endl;*/

  //
  // masseloser Spinor zur Referenz k mit entgegengesetzter Helizität

  // ahhhhhhh hier könnte ein fehler sein, eventuell ist das nicht der adjungierte spinor wenn 
  // ich anti oder out entsprechend hab
  /*int m_b = 1;
  int m_r = 1;
  if ((!(m_out==1) && m_anti==1)|| (m_out==1 && !(m_anti==1))) {
    std::cout << "bar construction" << std::endl;
    if (m_anti==1) m_b = -1;
    if (m_out==1) m_r = 1;
    else m_r = -1;
  }
  else {
    std::cout << "no bar construction" << std::endl;
  }*/

  // construct column spinor, r=+1 particle (u), r=-1 antiparticle (v)
  const int r = m_anti ? -1 : +1;
  const int b = +1;

  METOOLS::CSpinor<double> spinor(r, b, hel, m_k);
  //std::cout << "FC 2: uk gebaut " << uk[0] << " " << uk[1] << " " << uk[2] << " " << uk[3] << std::endl;
  std::cout << "\n===== REFERENCE SPINOR =====\n";
std::cout << "r = " << r << " b = " << b
          << " hel = " << hel << "\n";

std::cout << "k = " << m_k << "\n";

std::cout << "Reference spinor components:\n";

for (size_t a = 0; a < 4; ++a) {
    std::cout << "spinor[" << a << "] = "
              << spinor[a] << "\n";
}

std::cout << "============================\n";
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
  // --> für gebarte spinoren muss das andersrum

  // apply p splash to the reference vector
  C t[4];
  t[0] = (p0 - s00)*spinor[2] - s01*spinor[3];
  t[1] = -s10*spinor[2] + (p0 - s11)*spinor[3];
  t[2] = (p0 + s00)*spinor[0] + s01*spinor[1];
  t[3] = s10*spinor[0] + (p0 + s11)*spinor[1];

  // construct the massive spinor
  const double sign = m_anti ? -1.0 : +1.0;

  for (size_t a(0); a<4; ++a) m_u[a] = (t[a] + sign*m*spinor[a]) / N;

  // Dirac adjoint for outgoing particles and incoming antis
  if (m_out != m_anti){
    METOOLS::CSpinor<double> result(r,b,m_u[0],m_u[1],m_u[2],m_u[3]);
    result = result.Bar();

    for (size_t a = 0; a < 4; ++a) {
      m_u[a] = result[a];
    }
    static_cast<METOOLS::CSpinor<double>&>(*this) = result;
  }
  else{
    static_cast<METOOLS::CSpinor<double>&>(*this) =
      METOOLS::CSpinor<double>(r, b, m_u[0], m_u[1], m_u[2], m_u[3]);
  }

  // ------------------------------------------------------------
// DEBUG: Test Dirac equation
// ------------------------------------------------------------

/*if (m_out == m_anti)
{
  typedef std::complex<double> C;

  const double p0 = m_p[0];
  const double p1 = m_p[1];
  const double p2 = m_p[2];
  const double p3 = m_p[3];

  const C I(0.0, 1.0);

  const C s00 = p3;
  const C s01 = p1 - I*p2;
  const C s10 = p1 + I*p2;
  const C s11 = -p3;

  C t[4];

  t[0] = (p0-s00)*m_u[2] - s01*m_u[3];
  t[1] = -s10*m_u[2] + (p0-s11)*m_u[3];

  t[2] = (p0+s00)*m_u[0] + s01*m_u[1];
  t[3] = s10*m_u[0] + (p0+s11)*m_u[1];

  const double sign = m_anti ? +1.0 : -1.0;

  double residual = 0.0;
  double norm = 0.0;

  for (int a = 0; a < 4; ++a)
  {
    const C r = t[a] + sign*m*m_u[a];

    residual += std::norm(r);
    norm += std::norm(m_u[a]);
  }

  residual = std::sqrt(residual);
  norm = std::sqrt(norm);

  std::cout << "\n--- Dirac equation test ---\n";
  std::cout << "anti = " << m_anti
            << ", out = " << m_out << '\n';
  std::cout << "Residual = " << residual << '\n';
  std::cout << "Relative residual = "
            << residual / std::max(norm, 1e-30) << '\n';

  if (residual / std::max(norm, 1e-30) > 1e-10)
    std::cout << "WARNING: Dirac equation NOT satisfied!\n";
  else
    std::cout << "Dirac equation OK\n";
}*/
// ------------------------------------------------------------
// DEBUG: Test Dirac equation for adjoint spinors
// ------------------------------------------------------------

/*if (m_out != m_anti)
{
  typedef std::complex<double> C;

  const double p0 = m_p[0];
  const double p1 = m_p[1];
  const double p2 = m_p[2];
  const double p3 = m_p[3];

  const C I(0.0, 1.0);

  const C s00 = p3;
  const C s01 = p1 - I*p2;
  const C s10 = p1 + I*p2;
  const C s11 = -p3;

  C t[4];

  // Right multiplication: bar(psi) * slash(p)
  t[0] = (p0+s00)*m_u[2] + s10*m_u[3];
  t[1] = s01*m_u[2] + (p0+s11)*m_u[3];

  t[2] = (p0-s00)*m_u[0] - s10*m_u[1];
  t[3] = -s01*m_u[0] + (p0-s11)*m_u[1];

  // u-bar: (slash(p)-m) = 0
  // v-bar: (slash(p)+m) = 0
  const double sign = m_anti ? +1.0 : -1.0;

  double residual = 0.0;
  double norm = 0.0;

  for (int a = 0; a < 4; ++a)
  {
    const C r = t[a] + sign*m*m_u[a];

    residual += std::norm(r);
    norm += std::norm(m_u[a]);
  }

  residual = std::sqrt(residual);
  norm = std::sqrt(norm);

  std::cout << "\n--- Adjoint Dirac equation test ---\n";
  std::cout << "anti = " << m_anti
            << ", out = " << m_out << '\n';
  std::cout << "Residual = " << residual << '\n';
  std::cout << "Relative residual = "
            << residual / std::max(norm, 1e-30) << '\n';

  if (residual / std::max(norm, 1e-30) > 1e-10)
    std::cout << "WARNING: Adjoint Dirac equation NOT satisfied!\n";
  else
    std::cout << "Adjoint Dirac equation OK\n";
}*/
// ------------------------------------------------------------
// DEBUG: Test Bar consistency
// ------------------------------------------------------------

/*if (m_out != m_anti)
{
  METOOLS::CSpinor<double> check(
    m_anti ? -1 : +1,
    +1,
    m_u[0], m_u[1], m_u[2], m_u[3]
  );
  METOOLS::CSpinor<double> original(
  r, +1,
  m_u[0], m_u[1], m_u[2], m_u[3]
);
  const auto expected = original.Bar();

double error = 0.0;

for (int a = 0; a < 4; ++a)
  error += std::norm(expected[a] - m_u[a]);

std::cout << "Bar consistency error = "
          << std::sqrt(error) << '\n';
}
typedef std::complex<double> Cu;

    Cu norm(0., 0.);
    bool finite = true;

    for (size_t i = 0; i < 4; ++i) {
        norm += std::conj(m_u[i]) * m_u[i];

        if (!std::isfinite(m_u[i].real()) ||
            !std::isfinite(m_u[i].imag())) {
            finite = false;
        }
    }

    std::cout << "\n===== SPINOR DEBUG =====\n";
    std::cout << "p      = " << m_p << "\n";
    std::cout << "M2     = " << m_M2 << "\n";
    std::cout << "hel    = " << m_hel << "\n";
    std::cout << "anti   = " << m_anti << "\n";
    std::cout << "out    = " << m_out << "\n";
    std::cout << "ref    = " << m_ref << "\n";

    for (size_t i = 0; i < 4; ++i) {
        std::cout << "u[" << i << "] = "
                  << m_u[i] << "\n";
    }

    std::cout << "Euclidean norm^2 = " << norm << "\n";
    std::cout << "Finite components = " << finite << "\n";
    std::cout << "========================\n";*/
}
  //std::cout << "FC 4: fertig" << std::endl;
  // --------------------------------------------------------
// Dirac equation test
//
// particle:     (pslash - m) u = 0
// antiparticle: (pslash + m) v = 0
// --------------------------------------------------------

/*const double dirac_sign = m_anti ? -1.0 : +1.0;

const double pp = m_p[0] + m_p[3];
const double pm = m_p[0] - m_p[3];

const C pt(m_p[1], m_p[2]);

C R[4];

R[0] = -dirac_sign*m*m_u[0]
       + pm*m_u[2] - std::conj(pt)*m_u[3];

R[1] = -dirac_sign*m*m_u[1]
       - pt*m_u[2] + pp*m_u[3];

R[2] = pp*m_u[0] + std::conj(pt)*m_u[1]
       - dirac_sign*m*m_u[2];

R[3] = pt*m_u[0] + pm*m_u[1]
       - dirac_sign*m*m_u[3];

double residual2 = 0.0;
double norm2 = 0.0;

for (size_t a = 0; a < 4; ++a) {
    residual2 += std::norm(R[a]);
    norm2 += std::norm(m_u[a]);
}

const double pabs = sqrt(
    m_p[1]*m_p[1] +
    m_p[2]*m_p[2] +
    m_p[3]*m_p[3]
);

const double residual =
    sqrt(residual2) /
    ((std::abs(m_p[0]) + pabs + m) * sqrt(norm2));

std::cout << std::setprecision(12)
          << "DIRAC TEST"
          << " anti=" << m_anti
          << " hel=" << m_hel
          << " residual=" << residual
          << std::endl;

  // Dirac scalar: ubar*u or vbar*v

const double ubaru =
    2.0 * (
        std::conj(m_u[0])*m_u[2] +
        std::conj(m_u[1])*m_u[3]
    ).real();

const double udu =
    std::norm(m_u[0]) +
    std::norm(m_u[1]) +
    std::norm(m_u[2]) +
    std::norm(m_u[3]);

const double ratio = ubaru / udu;

const double expected =
    (m_anti ? -1.0 : +1.0) * m / m_p[0];*/

/*std::cout << std::setprecision(12)
          << "NORM TEST"
          << " anti=" << m_anti
          << " hel=" << m_hel
          << " ratio=" << ratio
          << " expected=" << expected
          << " diff=" << std::abs(ratio-expected)
          << std::endl;


const double eps =
    1e-12 * std::max(1.0, std::abs(m_p[0]));

if (std::isfinite(pabs) && pabs > eps) {


    const double nx = m_p[1] / pabs;
    const double ny = m_p[2] / pabs;
    const double nz = m_p[3] / pabs;

    const Complex H0 =
        nz*m_u[0] + Complex(nx,-ny)*m_u[1];

    const Complex H1 =
        Complex(nx,ny)*m_u[0] - nz*m_u[1];

    const Complex H2 =
        nz*m_u[2] + Complex(nx,-ny)*m_u[3];

    const Complex H3 =
        Complex(nx,ny)*m_u[2] - nz*m_u[3];

    const double norm2 =
        std::norm(m_u[0]) +
        std::norm(m_u[1]) +
        std::norm(m_u[2]) +
        std::norm(m_u[3]);

    const double helicity =
        (
            std::conj(m_u[0])*H0 +
            std::conj(m_u[1])*H1 +
            std::conj(m_u[2])*H2 +
            std::conj(m_u[3])*H3
        ).real() / norm2;

    std::cout << "HELICITY TEST"
              << " anti=" << m_anti
              << " out=" << m_out
              << " m_hel=" << m_hel
              << " physical_helicity=" << helicity
              << std::endl;
}
//else {
    std::cerr << "HELICITY TEST skipped"
              << " E=" << m_p[0]
              << " pabs=" << pabs
              << " eps=" << eps
              << std::endl;*/
//}

/*std::cerr << "MOMENTUM CHECK"
          << " E=" << m_p[0]
          << " pabs=" << pabs
          << " p2=" << m_p.Abs2()
          << std::endl;*/

//const double pabs = m_p.PSpat();

/*if (pabs > 1e-12) {

    const double nx = m_p[1] / pabs;
    const double ny = m_p[2] / pabs;
    const double nz = m_p[3] / pabs;

    const double kabs = std::sqrt(
        m_k[1]*m_k[1] +
        m_k[2]*m_k[2] +
        m_k[3]*m_k[3]
    );

    const double alignment =
        -(m_k[1]*nx + m_k[2]*ny + m_k[3]*nz) / kabs;

    const double null_error =
        std::abs(m_k.Abs2());

    const double pk = m_p * m_k;

    std::cerr << "\n========== HELICITY AXIS CHECK ==========\n";

    std::cerr << "anti=" << m_anti
              << " hel=" << m_hel
              << " out=" << m_out << "\n";

    std::cerr << "Reference alignment = " << alignment << "\n";
    std::cerr << "Reference null error = " << null_error << "\n";
    std::cerr << "p.k = " << pk << "\n";

    const bool axis_ok =
        std::abs(alignment - 1.0) < 1e-10 &&
        null_error < 1e-8 &&
        pk > 1e-12;

    std::cerr << "HELICITY AXIS: "
              << (axis_ok ? "PASSED" : "FAILED")
              << std::endl;*/
//}
//}


//bool Polarization_Spinor::s_triad = false;

/*void Polarization_Spinor::FillComponentsTriad()
{
  typedef std::complex<double> C;
  const C I(0.0, 1.0);
  const double m = std::sqrt(std::max(m_M2, 0.0));
  const double E = m_p[0], px = m_p[1], py = m_p[2], pz = m_p[3];
  const double pa = std::sqrt(px*px + py*py + pz*pz);
  if (pa < 1.0e-12) THROW(fatal_error, "triad basis needs |p| > 0")

  // k = Flugrichtung des Tops im ttbar-Ruhesystem, Strahlachse = z
  const double sg = m_anti ? -1.0 : 1.0;
  const double k[3] = { sg*px/pa, sg*py/pa, sg*pz/pa };
  const double c = k[2], s = std::sqrt(std::max(0.0, 1.0 - c*c));
  double r[3];
  if (s > 1.0e-9) { r[0] = -k[0]*c/s; r[1] = -k[1]*c/s; r[2] = (1.0 - k[2]*c)/s; }
  else            { r[0] = 1.0; r[1] = 0.0; r[2] = 0.0; }
  const double n[3] = { k[1]*r[2]-k[2]*r[1], k[2]*r[0]-k[0]*r[2], k[0]*r[1]-k[1]*r[0] };  // n = k x r

  // Rotationsmatrix mit Spalten (r, n, k) -> Quaternion (Shepperd)
  const double R[3][3] = { {r[0], n[0], k[0]}, {r[1], n[1], k[1]}, {r[2], n[2], k[2]} };
  double q0, qx, qy, qz;
  const double t = R[0][0] + R[1][1] + R[2][2];
  if (t > 0.0) {
    const double w = 2.0*std::sqrt(1.0 + t);
    q0 = 0.25*w; qx = (R[2][1]-R[1][2])/w; qy = (R[0][2]-R[2][0])/w; qz = (R[1][0]-R[0][1])/w;
  } else if (R[0][0] > R[1][1] && R[0][0] > R[2][2]) {
    const double w = 2.0*std::sqrt(1.0 + R[0][0] - R[1][1] - R[2][2]);
    q0 = (R[2][1]-R[1][2])/w; qx = 0.25*w; qy = (R[0][1]+R[1][0])/w; qz = (R[0][2]+R[2][0])/w;
  } else if (R[1][1] > R[2][2]) {
    const double w = 2.0*std::sqrt(1.0 + R[1][1] - R[0][0] - R[2][2]);
    q0 = (R[0][2]-R[2][0])/w; qx = (R[0][1]+R[1][0])/w; qy = 0.25*w; qz = (R[1][2]+R[2][1])/w;
  } else {
    const double w = 2.0*std::sqrt(1.0 + R[2][2] - R[0][0] - R[1][1]);
    q0 = (R[1][0]-R[0][1])/w; qx = (R[0][2]+R[2][0])/w; qy = (R[1][2]+R[2][1])/w; qz = 0.25*w;
  }
  // U = q0 - i q.sigma;  Spalte 0 = Spin +1/2 entlang k, Spalte 1 = Spin -1/2 (Dreibein r,n,k)
  const C u00 = q0 - I*qz, u01 = -I*qx - qy, u10 = -I*qx + qy, u11 = q0 + I*qz;

  C xi[2];
  if (!m_anti) {                       // Teilchen: '+' = Spin +k, '-' = Spin -k
    if (m_hel > 0) { xi[0] = u00;  xi[1] = u10; }
    else           { xi[0] = u01;  xi[1] = u11; }
  } else {                             // Antiteilchen: eta = -i sigma2 chi^*
    if (m_hel > 0) { xi[0] = u01;  xi[1] = u11; }      // phys. Spin +k  -> eta = Spalte 1
    else           { xi[0] = -u00; xi[1] = -u10; }     // phys. Spin -k  -> eta = -Spalte 0
  }

  const double N = std::sqrt(2.0*(E + m));
  const C pt(px, py);                                  // px + i py
  const C A00 = E - pz + m, A01 = -std::conj(pt), A10 = -pt,         A11 = E + pz + m;  // p.sigma + m
  const C B00 = E + pz + m, B01 =  std::conj(pt), B10 =  pt,         B11 = E - pz + m;  // p.sigmabar + m
  const double sgn = m_anti ? -1.0 : 1.0;
  m_u[0] =       (A00*xi[0] + A01*xi[1]) / N;
  m_u[1] =       (A10*xi[0] + A11*xi[1]) / N;
  m_u[2] = sgn * (B00*xi[0] + B01*xi[1]) / N;
  m_u[3] = sgn * (B10*xi[0] + B11*xi[1]) / N;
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
Polarization_Spinor_Basis::BasisTrafo(
    const Polarization_Spinor_Basis& old_basis,
    bool pol_checks) const
{
    const size_t n  = 2;
    const size_t nc = 4;

    if (size() != n || old_basis.size() != n) {
        THROW(fatal_error,
              "BasisTrafo: spinor bases must contain exactly two spinors");
    }

    for (size_t i = 0; i < n; ++i) {
        if ((*this)[i].IsAnti() != old_basis[i].IsAnti()) {
            THROW(fatal_error,
                  "BasisTrafo: particle/antiparticle mismatch");
        }
    }

    Complex G[2][2]   = {};
    Complex rhs[2][2] = {};
    Complex Ginv[2][2] = {};

    // --------------------------------------------------
    // 1. Gram matrix of the old basis
    // --------------------------------------------------
    for (size_t j = 0; j < n; ++j) {
        for (size_t k = 0; k < n; ++k) {
            for (size_t mu = 0; mu < nc; ++mu) {
                G[j][k] +=
                    conj(old_basis[j][mu]) * old_basis[k][mu];
            }
        }
    }

    // --------------------------------------------------
    // 2. Right-hand side
    // --------------------------------------------------
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t mu = 0; mu < nc; ++mu) {
                rhs[j][i] +=
                    conj(old_basis[j][mu]) * (*this)[i][mu];
            }
        }
    }

    // --------------------------------------------------
    // 3. Invert the 2x2 Gram matrix
    // --------------------------------------------------
    const Complex det =
        G[0][0] * G[1][1] - G[0][1] * G[1][0];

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
                coeff[i][j] += rhs[k][i] * Ginv[k][j];
            }
        }
    }
    // Print transformation matrix
std::cout << "\n===== BasisTrafo matrix =====" << std::endl;

for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < n; ++j) {
        std::cout << "coeff[" << i << "][" << j << "] = "
                  << coeff[i][j] << std::endl;
    }
  }
  pol_checks=true;
    // --------------------------------------------------
    // 5. Reconstruct new basis and calculate errors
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
                }

                const Complex diff =
                    (*this)[i][mu] - reconstructed;

                error2 += std::norm(diff);
                norm2  += std::norm((*this)[i][mu]);
            }

            const double rel_error =
                norm2 > 0.0 ? std::sqrt(error2 / norm2) : 0.0;

            std::cout << "BasisTrafo: spinor " << i
                      << ", relative reconstruction error = "
                      << rel_error << std::endl;
        }
    }
    

    return coeff;

}


/*std::vector<std::vector<Complex>>Polarization_Spinor_Basis::BasisTrafo(
    const Polarization_Spinor_Basis& old_basis,bool pol_checks) const
{
    const size_t n = 2;
    const size_t nc = 4;

    if (size() != n || old_basis.size() != n) {
        THROW(fatal_error,
              "BasisTrafo_Spinor expects two spinors in both bases");
    }

    // Particle / antiparticle sector check
    for (size_t i = 0; i < n; ++i) {
        if ((*this)[i].IsAnti() != old_basis[i].IsAnti()) {
            THROW(fatal_error,
                  "BasisTrafo: particle/antiparticle mismatch");
        }
    }

    // ---------------------------------------------------------
    // Gram matrix of old basis:
    //
    // G[j][k] = sum_mu conj(old[j][mu]) * old[k][mu]
    // ---------------------------------------------------------

    Complex G[2][2] = {};
    Complex rhs[2][2] = {};

    for (size_t i = 0; i < n; ++i) {

        for (size_t j = 0; j < n; ++j) {

            for (size_t k = 0; k < n; ++k) {

                for (size_t mu = 0; mu < nc; ++mu) {

                    G[j][k] +=
                        std::conj(old_basis[j][mu])
                        * old_basis[k][mu];

                }
            }

            // rhs[j][i] = old[j]^dagger * new[i]

            for (size_t mu = 0; mu < nc; ++mu) {

                rhs[j][i] +=
                    std::conj(old_basis[j][mu])
                    * (*this)[i][mu];

            }
        }
    }

    // ---------------------------------------------------------
    // Invert Gram matrix
    // ---------------------------------------------------------

    const Complex det =
          G[0][0] * G[1][1]
        - G[0][1] * G[1][0];

    if (std::abs(det) < 1.0e-12) {
        THROW(fatal_error,
              "Old spinor basis is linearly dependent");
    }

    Complex Ginv[2][2];

    Ginv[0][0] =  G[1][1] / det;
    Ginv[0][1] = -G[0][1] / det;
    Ginv[1][0] = -G[1][0] / det;
    Ginv[1][1] =  G[0][0] / det;

    // ---------------------------------------------------------
    // Calculate coefficients:
    //
    // C = rhs^T * G^(-1)
    //
    // new[i] = sum_j C[i][j] * old[j]
    // ---------------------------------------------------------

    std::vector<std::vector<Complex>> coeff(
        n, std::vector<Complex>(n, Complex(0.0, 0.0)));

    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k < n; ++k) {
                coeff[i][j] += rhs[k][i] * Ginv[k][j];
            }
        }
    }

    // ---------------------------------------------------------
    // Check reconstruction using all four components
    // ---------------------------------------------------------

    for (size_t i = 0; i < n; ++i) {

        double error2 = 0.0;
        double norm2 = 0.0;

        for (size_t mu = 0; mu < nc; ++mu) {

            Complex reconstructed(0.0, 0.0);

            for (size_t j = 0; j < n; ++j) {
                reconstructed +=
                    coeff[i][j] * old_basis[j][mu];
            }

            const Complex difference =
                reconstructed - (*this)[i][mu];

            error2 += std::norm(difference);
            norm2 += std::norm((*this)[i][mu]);

            if (pol_checks) {
                std::cout
                    << "BasisTrafo: state=" << i
                    << " component=" << mu
                    << " reconstructed=" << reconstructed
                    << " actual=" << (*this)[i][mu]
                    << " difference=" << difference
                    << std::endl;
            }
        }

        const double rel_error =
            std::sqrt(error2 / std::max(norm2, 1.0e-30));

        std::cout << "BasisTrafo relative reconstruction error, state "
                  << i << " = " << rel_error << std::endl;

        if (rel_error > 1.0e-8) {
            std::cerr
                << "WARNING: New spinor is not contained in old basis!"
                << std::endl;
        }
    }

    return coeff;
}*/

/*std::vector<std::vector<Complex>>
Polarization_Spinor_Basis::BasisTrafo(const Polarization_Spinor_Basis& old_basis, bool pol_checks) const {
std::cout << "\n========== BASIS TRAFO DEBUG ==========\n";

std::cout << "NEW BASIS:"
          << " anti=" << (*this)[0].IsAnti()
          << " out=" << (*this)[0].IsOut()
          << " hel0=" << (*this)[0].Hel()
          << " hel1=" << (*this)[1].Hel()
          << "\n";

std::cout << "OLD BASIS:"
          << " anti=" << old_basis[0].IsAnti()
          << " out=" << old_basis[0].IsOut()
          << " hel0=" << old_basis[0].Hel()
          << " hel1=" << old_basis[1].Hel()
          << "\n";

std::cout << "=======================================\n";
const size_t m_nhel = old_basis.size();
  if (size() != 2 || old_basis.size() != 2) {
    THROW(fatal_error, "BasisTrafo_Spinor expects two spinors in both bases")
  }
  for (size_t i = 0; i < m_nhel; ++i) {
        std::cout << "\nBasisTrafo comparison, i=" << i << std::endl;

    std::cout << "NEW: anti=" << (*this)[i].IsAnti()
              << " out=" << (*this)[i].IsOut()
              << " hel=" << (*this)[i].Hel()
              << " B=" << (*this)[i].B()
              << std::endl;

    std::cout << "OLD: anti=" << old_basis[i].IsAnti()
              << " out=" << old_basis[i].IsOut()
              << " hel=" << old_basis[i].Hel()
              << " B=" << old_basis[i].B()
              << std::endl;

        if ((*this)[i].IsAnti() != old_basis[i].IsAnti()) {
            THROW(fatal_error,
                  "BasisTrafo: particle/antiparticle mismatch");
        }

        if ((*this)[i].IsOut() != old_basis[i].IsOut()) {
            THROW(fatal_error,
                  "BasisTrafo: incoming/outgoing mismatch");
        }
    //}

  // ------------------------------------------------------------
// Check whether old and new basis belong to the same
// particle / antiparticle sector.
// ------------------------------------------------------------

const bool new_anti = (*this)[0].IsAnti();
const bool old_anti = old_basis[0].IsAnti();

if (new_anti != old_anti) {

    std::cerr
        << "BASIS TRAFO ERROR: particle/antiparticle mismatch"
        << "\nNEW anti=" << new_anti
        << "\nOLD anti=" << old_anti
        << std::endl;

    THROW(fatal_error,
          "BasisTrafo cannot mix particle and antiparticle spinors");

}
if ((*this)[0].IsAnti() != (*this)[1].IsAnti() ||
    old_basis[0].IsAnti() != old_basis[1].IsAnti()) {

    THROW(fatal_error,
          "Inconsistent particle/antiparticle states inside basis");
}
// end of debug---------------------------
  
  
  // erstelle arrays, um dinge besser zu speichern
  std::array<std::array<Complex,2>, 2> array_old_basis;
  std::array<std::array<Complex,2>, 2> array_old_basis_inv;
  std::array<std::array<Complex,2>, 2> array_new_basis;

  for (size_t i(0); i<m_nhel; i++){
    for (size_t j(0); j<m_nhel; j++){
      array_new_basis[i][j] = (*this)[i][j];
      array_old_basis[i][j] = old_basis[i][j];
    }
  }
  std::cout << "\n===== ADJOINT TEST =====\n";

for (size_t i = 0; i < 2; ++i) {

    auto bar_old = old_basis[i].Bar();

    std::cout << "\nState " << i << std::endl;

    for (size_t j = 0; j < 4; ++j) {

        std::cout << "NEW[" << j << "] = "
                  << (*this)[i][j]
                  << "   Bar(OLD)[" << j << "] = "
                  << bar_old[j]
                  << std::endl;
    }
}

std::cout << "=======================\n";
  //determinante
  Complex det = old_basis[0][0] * old_basis[1][1] - old_basis[1][0] * old_basis[0][1];
  //Complex det = old_basis[0][1] * old_basis[1][2] - old_basis[1][1] * old_basis[0][2];
  //if (abs(det.real()) < 1e-8 && abs(det.imag()) < 1e-8){
  if (std::abs(det) < 1e-8){
    std::cout << "determinante is" << det << std::endl;
    THROW(fatal_error, "matrix of polarisation vectors in old spin basis is not invertible")
  }

  //inverse
  array_old_basis_inv[0][0]=(Complex(1, 0) / det)*(old_basis[1][1]);
  array_old_basis_inv[0][1]=(Complex(1, 0) / det)*(-old_basis[0][1]);
  array_old_basis_inv[1][0]=(Complex(1, 0) / det)*(-old_basis[1][0]);
  array_old_basis_inv[1][1]=(Complex(1, 0) / det)*(old_basis[0][0]);

  // erstelle koeffizientenmatrix
  vector<vector<Complex>> coeff(m_nhel, vector<Complex>(m_nhel, Complex(0, 0)));

  // calculate basis transformation matrix: coeff = new_basis * (old_basis)^-1; each row contains the coeff for one
  // polarisation vector in new basis
  Complex tmp(0, 0);
  Complex test(0, 0);
  for (size_t i(0); i<m_nhel; i++){
    Complex zero_comp(0, 0), one_comp(0, 0), two_comp(0,0), three_comp(0,0);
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
      two_comp   += coeff[i][j] * old_basis[j][2];
      three_comp += coeff[i][j] * old_basis[j][3];
      //std::cout << "i=" << i << " j=" << j << " test=" << test << " det=" << det << std::endl;
      
    }
    pol_checks = true;

if (pol_checks) {

    double err_direct2 = 0.0;
    double err_gamma52 = 0.0;
    double norm2 = 0.0;

    for (size_t k = 0; k < 4; ++k) {

        Complex rec(0.0, 0.0);

        for (size_t j = 0; j < m_nhel; ++j) {
            rec += coeff[i][j] * old_basis[j][k];
        }

        const Complex ref = (*this)[i][k];

        // Direct reconstruction:
        // reconstructed = actual

        const double e_direct = std::abs(rec - ref);

        // Gamma5 hypothesis:
        // reconstructed = -gamma5 * actual
        //
        // -gamma5 = diag(+1,+1,-1,-1)

        const double sign = (k < 2 ? +1.0 : -1.0);

        const Complex gamma5_ref = sign * ref;

        const double e_gamma5 =std::abs(rec - gamma5_ref);

        err_direct2 += e_direct * e_direct;
        err_gamma52 += e_gamma5 * e_gamma5;

        norm2 += std::norm(ref);

        if (e_direct > 1e-8 * std::max(1.0, std::abs(ref))) {

            std::cout << "Polarization_Warning:"
                      << " spinor=" << i
                      << " component=" << k
                      << " reconstructed=" << rec
                      << " actual=" << ref
                      << std::endl;
        }
    }

    const double norm = std::max(1e-30, std::sqrt(norm2));
   }
  }
  return coeff;
}
*/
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

