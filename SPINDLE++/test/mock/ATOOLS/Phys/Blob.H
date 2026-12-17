#ifndef MOCK_BLOB_H
#define MOCK_BLOB_H
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Phys/Particle.H"
#include <iostream>
#include <string>
#include <vector>
namespace ATOOLS {
  namespace blob_status { enum code { needs_hadronization=1,
                                      needs_hadrondecays=2 }; }
  namespace btp { enum code { Fragmentation=1, Hadron_Decay=2 }; }
  /*!
    Enough Blob for Main/Spindle.C to typecheck.  It was the only production
    source nothing could compile -- three defects in it were found by a Sherpa
    build and nothing else, including a member-name collision that a compiler
    would have caught in a second.

    Behaviour is deliberately trivial: this exists so the file is parsed and
    its calls are checked against these signatures, not so an event can be run
    through it.  A mock that answered these questions differently from Sherpa
    would be worse than none, so every method here either stores what it was
    given or does nothing visible.
  */
  class Blob {
    std::vector<Particle*> m_in, m_out;
    int m_status=0, m_type=0; std::string m_spec;
  public:
    //! as in Sherpa: the blob becomes the incoming particle's decay blob
    void AddToInParticles(Particle*p){m_in.push_back(p); p->SetDecayBlob(this);}
    //! as in Sherpa: setit unsets the particle's decay blob
    Particle * RemoveInParticle(Particle*p,bool setit=true){
      for (size_t i=0;i<m_in.size();i++) if (m_in[i]==p) {
        m_in.erase(m_in.begin()+i); if (setit) p->SetDecayBlob(nullptr); return p; }
      return nullptr; }
    unsigned int NInP() const {return m_in.size();}
    Particle * InParticle(unsigned int i) const {return m_in[i];}
    //! as in Sherpa: the blob becomes the outgoing particle's production blob
    void AddToOutParticles(Particle*p){m_out.push_back(p); p->SetProductionBlob(this);}
    unsigned int NOutP() const {return m_out.size();}
    const std::vector<Particle*> & GetOutParticles() const {return m_out;}
    void DeleteOutParticles(int=1){ for(Particle*p:m_out) delete p; m_out.clear(); }
    bool Has(int s) const {return (m_status&s)!=0;}
    void SetStatus(int s){m_status|=s;}
    void UnsetStatus(int s){m_status&=~s;}
    void SetType(int t){m_type=t;}
    btp::code Type() const {return btp::code(m_type);}
    void SetTypeSpec(const std::string&s){m_spec=s;}
    void SetId(){}
    int  Id() const { return 0; }
    Vec4D CheckMomentumConservation() const {
      Vec4D d(0.,0.,0.,0.);
      for (Particle*p:m_in)  d += p->Momentum();
      for (Particle*p:m_out) d -= p->Momentum();
      return d;
    }
  };
  //! Spindle prints a whole blob into msg_Tracking on a retry
  inline std::ostream & operator<<(std::ostream & s,const Blob &) { return s; }
}
#endif
