#include "SPINDLE++/Formation/Recoil_Donors.H"
#include "SPINDLE++/Formation/Parton_Translator.H"
#include "ATOOLS/Phys/Blob.H"
#include "ATOOLS/Phys/Particle.H"
#include "ATOOLS/Math/MathTools.H"
#include <cmath>

using namespace SPINDLE;
using namespace ATOOLS;

Recoil_Donors::~Recoil_Donors() { Reset(); }

void Recoil_Donors::Reset() {
  for (Proto_Particle * p : m_donors) delete p;
  m_donors.clear();
  m_pairs.clear();
  m_committed.clear();
}

std::set<Blob *> Recoil_Donors::DecayBlobs(Blob * blob) {
  std::set<Blob *> out;
  for (unsigned int i=0;i<blob->NInP();i++) {
    Blob * up = blob->InParticle(i)->ProductionBlob();
    for (int depth=0;up!=NULL && depth<4;depth++) {
      if (up->Type()==btp::Hadron_Decay) { out.insert(up); break; }
      if (up->NInP()==0) break;
      up = up->InParticle(0)->ProductionBlob();
    }
  }
  return out;
}

bool Recoil_Donors::Eligible(const Particle * p) {
  return p->GetFlow(1)==0 && p->GetFlow(2)==0 &&
         p->Status()==part_status::active && p->DecayBlob()==NULL;
}

void Recoil_Donors::Collect(Blob * blob) {
  Reset();
  for (Blob * dec : DecayBlobs(blob))
    for (Particle * part : dec->GetOutParticles()) {
      if (!Eligible(part)) continue;
      Proto_Particle * pp = new Proto_Particle(part->Flav(),part->Momentum());
      pp->SetCurrentMass(std::sqrt(Max(part->Momentum().Abs2(),0.)));
      pp->SetPosition(part->XProd()/MM_PER_INVGEV);
      m_donors.push_back(pp);
      m_pairs.push_back(std::make_pair(part,pp));
    }
}

size_t Recoil_Donors::Commit(Blob * blob) {
  m_committed.clear();
  for (const auto & pr : m_pairs) {
    Particle * orig = pr.first;
    const Vec4D & pnew = pr.second->Momentum();
    const Vec4D d = pnew-orig->Momentum();
    if (dabs(d[0])+dabs(d[1])+dabs(d[2])+dabs(d[3])<=
        1.e-12*Max(1.,orig->Momentum()[0])) continue;
    //! the copy is made before the original enters the blob, so it does
    //! not inherit the blob as its decay blob
    Particle * copy = new Particle(*orig);
    copy->SetNumber();
    copy->SetMomentum(pnew);
    blob->AddToOutParticles(copy);
    blob->AddToInParticles(orig);
    orig->SetStatus(part_status::decayed);
    m_committed.push_back(orig);
  }
  return m_committed.size();
}

void Recoil_Donors::Uncommit(Blob * blob) {
  for (Particle * orig : m_committed) {
    blob->RemoveInParticle(orig,true);
    orig->SetStatus(part_status::active);
  }
  m_committed.clear();
}
