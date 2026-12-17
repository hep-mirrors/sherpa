#include "SPINDLE++/Formation/Singlet_Former.H"
#include <functional>
#include <algorithm>
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include <tuple>
#include <vector>
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Emission_Polarisation.H"
#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/MathTools.H"
#include <cmath>
#include <string>

using namespace SPINDLE;
using namespace ATOOLS;
using namespace std;

Singlet_Former::Singlet_Former(list<Singlet *> * singlets,
			       Parton_Translator * translator) :
  p_singlets(singlets), p_translator(translator),
  m_spinsgiven(false), m_guesspol(true) {}

Singlet_Former::~Singlet_Former() {}

void Singlet_Former::Init() {
  m_guesspol = hadpars->Switch("gluon_pol_guess") &&
               hadpars->Switch("randomise_helicities");
}

bool Singlet_Former::operator()(Blob * blob) {
  m_colparts.clear();
  ExtractOutgoingCols(blob);
  const long parent = DecayingHadron(blob);
  Spindle_Analysis::Instance().SetSource(Spindle_Analysis::SourceOf(parent));
  if (parent==0) FillHeavyFractions();
  FillBlobPartons();
  m_spinsgiven = p_translator->SpinsGiven(m_colparts);
  return FormSinglets();
}

void Singlet_Former::ExtractOutgoingCols(Blob * blob) {
  Particle * part = NULL;
  for (unsigned int i=0;i<blob->NInP();i++) {
    part = blob->InParticle(i); 
    if ((part->Status()!=part_status::active  &&
	 part->Status()!=part_status::fragmented) ||
	(part->GetFlow(1)==0 && part->GetFlow(2)==0)) continue;
    m_colparts.push_back(part);
  }
}

/*!
  Four steps up suffice: a decay's partons come from a shower blob whose
  incoming partons the decay made.
*/
long Singlet_Former::DecayingHadron(Blob * blob) {
  for (unsigned int i=0;i<blob->NInP();i++) {
    Blob * up = blob->InParticle(i)->ProductionBlob();
    for (int depth=0;up!=NULL && depth<4;depth++) {
      if (up->Type()==btp::Hadron_Decay)
        return up->NInP()>0 ? long(up->InParticle(0)->Flav().Kfcode()) : 0;
      if (up->NInP()==0) break;
      up = up->InParticle(0)->ProductionBlob();
    }
  }
  return 0;
}

/*!
  Positions in Sherpa's mm, 1 mm = 1e12 fm; a parton without a finite
  production point is left out of the spread.
*/
void Singlet_Former::FillBlobPartons() const {
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  if (!ana.Active() || m_colparts.empty()) return;
  Vec4D P(0.,0.,0.,0.), X(0.,0.,0.,0.);
  int ng = 0, nx = 0;
  for (const Particle * p : m_colparts) {
    P += p->Momentum();
    if (p->Flav().IsGluon()) ng++;
    if (std::isfinite(p->XProd().Abs2())) { X += p->XProd(); nx++; }
  }
  if (nx>0) X = X/double(nx);
  ana.Fill("blob_mass",sqrt(Max(P.Abs2(),0.)));
  ana.Fill("blob_npartons",double(m_colparts.size()));
  ana.Fill("blob_ngluons",double(ng));
  Poincare rest(P);
  for (const Particle * p : m_colparts) {
    Vec4D q = p->Momentum();
    rest.Boost(q);
    ana.Fill("parton_estar",q[0]);
    ana.Fill("parton_log_tprod",p->tProd()>0. ? log10(p->tProd()) : -99.);
    if (!std::isfinite(p->XProd().Abs2())) continue;
    const double d = Vec3D(p->XProd()-X).Abs()*1.e12;
    ana.Fill("parton_log_spread",d>0. ? log10(d) : -99.);
  }
}

/*!
  For c and b the momentum fraction x = 2|p|/E of the coloured system's
  energy E: every one, the hardest and the second hardest of each flavour.
*/
void Singlet_Former::FillHeavyFractions() const {
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  if (!ana.Active()) return;
  double E = 0.;
  for (const Particle * p : m_colparts) E += p->Momentum()[0];
  if (E<=0.) return;
  ana.SetSystemEnergy(E);
  std::vector<double> x[2];
  for (const Particle * p : m_colparts) {
    const kf_code kf = p->Flav().Kfcode();
    if (kf==kf_c || kf==kf_b) x[kf==kf_b].push_back(2.*Vec3D(p->Momentum()).Abs()/E);
  }
  const char * q[2] = {"x_c_","x_b_"};
  for (int i=0;i<2;i++) {
    std::sort(x[i].begin(),x[i].end(),std::greater<double>());
    for (double xi : x[i]) ana.Fill(std::string(q[i])+"incl",xi);
    if (x[i].size()>0) ana.Fill(std::string(q[i])+"1st",x[i][0]);
    if (x[i].size()>1) ana.Fill(std::string(q[i])+"2nd",x[i][1]);
  }
}

bool Singlet_Former::FormSinglets() {
  while (!m_colparts.empty()) {
    if (!MakeAnother()) return false;
  }
  return true;
}

bool Singlet_Former::MakeAnother() {
  Singlet * singlet = new Singlet();
  Particle * part = FindStart();
  Append(singlet,part);
  unsigned int col1(part->GetFlow(1));
  const unsigned int col2(part->GetFlow(2));
  while (col2!=col1) {
    part = Next(col1);
    if (part==NULL) {
      msg_Error()<<METHOD<<": "
		 <<"could not close colour singlet "
		 <<"(open colour "<<col1<<").\n";
      delete singlet;
      return false;
    }
    col1 = part->GetFlow(1);
    Append(singlet,part);
  }
  if (singlet->size()<2) {
    msg_Error()<<METHOD<<": colour walk closed at once on flow "<<col1<<"; "
               <<"discarding the event.\n";
    delete singlet;
    return false;
  }
  if (!m_spinsgiven && m_guesspol) GuessGluonPolarisations(singlet);
  p_singlets->push_back(singlet);
  return true;
}

Particle * Singlet_Former::Next(const unsigned int & col) {
  for (list<Particle *>::iterator it=m_colparts.begin();
       it!=m_colparts.end();it++) {
    if ((*it)->GetFlow(2)!=col) continue;
    Particle * part = *it;
    m_colparts.erase(it);
    return part;
  }
  return NULL;
}

Particle * Singlet_Former::FindStart() {
  Particle * part = NULL;
  // Look for quark or anti-diquark
  for (list<Particle *>::iterator pliter=m_colparts.begin();
       pliter!=m_colparts.end();pliter++) {
    if ((*pliter)->GetFlow(1)!=0 && (*pliter)->GetFlow(2)==0) {
      part = (*pliter);
      m_colparts.erase(pliter);
      break;
    }
  }
  // no quark found - take a gluon
  if (part==NULL) {
    part = m_colparts.front();
    m_colparts.pop_front();
  }
  return part;
}

void Singlet_Former::Append(Singlet * singlet,Particle * part) {
  Proto_Particle * pp = (*p_translator)(part,m_spinsgiven);
  singlet->push_back(pp);
}

void Singlet_Former::GuessGluonPolarisations(Singlet * singlet) const {
  Vec4D P(0.,0.,0.,0.);
  for (Proto_Particle * p : *singlet) P += p->Momentum();
  //! every guess from the states as they were before any of them, then written
  std::vector<std::tuple<Proto_Particle *,double,Vec3D> > guessed;
  for (Singlet::iterator sit=singlet->begin();sit!=singlet->end();sit++) {
    if (!(*sit)->Flavour().IsGluon()) continue;
    Proto_Particle * best = LikelierEmitter(singlet,sit);
    double circ = 0.; Vec3D lpol;
    if (best!=NULL && GuessPolarisation(*sit,best,P,circ,lpol))
      guessed.push_back(std::make_tuple(*sit,circ,lpol));
  }
  for (const auto & g : guessed) {
    std::get<0>(g)->Spin().SetCircular(std::get<1>(g));
    std::get<0>(g)->Spin().SetLinearPol(std::get<2>(g));
  }
}

bool Singlet_Former::GuessPolarisation(const Proto_Particle * gluon,
                                       const Proto_Particle * emitter,
                                       const Vec4D & P,double & circ,
                                       Vec3D & lpol) const {
  const Vec4D pn = emitter->Momentum(), pg = gluon->Momentum();
  const double den = (pn+pg)*P;
  if (!(den>0.)) return false;
  const double z = (pn*P)/den;
  if (z<=0. || z>=1.) return false;
  return Emission_Polarisation::Estimate(emitter,pg,z,
                                         Splitting_Kinematics::PairKT2(pn,pg),
                                         sqr(emitter->CurrentMass()),
					 circ,lpol);
}

Proto_Particle * Singlet_Former::
LikelierEmitter(Singlet * singlet,Singlet::iterator sit) const {
  const bool ring = singlet->front()->Flavour().IsGluon() &&
                    singlet->back()->Flavour().IsGluon() && singlet->size()>2;
  Proto_Particle * nbs[2] = {NULL,NULL};
  Singlet::iterator nb(sit);
  if (sit!=singlet->begin()) { nb--; nbs[0] = *nb; }
  else if (ring) nbs[0] = singlet->back();
  nb = sit; nb++;
  if (nb!=singlet->end()) nbs[1] = *nb;
  else if (ring) nbs[1] = singlet->front();
  Proto_Particle * best = NULL;
  double tbest = -1.;
  for (Proto_Particle * n : nbs) {
    if (n==NULL || n==*sit) continue;
    const double t = (*sit)->Momentum()*n->Momentum();
    if (best==NULL || t<tbest) { best = n; tbest = t; }
  }
  return best;
}

