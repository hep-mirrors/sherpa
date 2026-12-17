#ifndef SPINDLE_Formation_Recoil_Donors_H
#define SPINDLE_Formation_Recoil_Donors_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include <list>
#include <set>
#include <utility>
#include <vector>

namespace ATOOLS {
  class Blob;
  class Particle;
}

namespace SPINDLE {
  /*!
    The colourless products of the hadron decay that made the blob's
    partons, offered as recoil partners to the singlet rescue and to the
    single-hadron recoil when the blob's own particles cannot pay.

    A donor is an outgoing particle of that decay that is colourless, active
    and not yet decayed.  Each is copied into a Proto_Particle the stages may
    move.  On success, every donor whose momentum changed enters the blob:
    the original as an incoming particle, decayed, and a copy with the new
    momentum as an outgoing one, so that both the decay's blob and the
    fragmentation blob keep their four-momentum balance.
  */
  class Recoil_Donors {
  private:
    std::list<Proto_Particle *>                        m_donors;
    std::vector<std::pair<ATOOLS::Particle *,Proto_Particle *> > m_pairs;
    std::vector<ATOOLS::Particle *>                    m_committed;

    /*!
      The hadron-decay blobs upstream of the blob's incoming partons, found
      as Singlet_Former::DecayingHadron finds the decaying hadron.
    */
    static std::set<ATOOLS::Blob *> DecayBlobs(ATOOLS::Blob * blob);

    /*!
      Whether an outgoing particle of the decay can take recoil: colourless,
      active, and not yet the incoming particle of any blob.
    */
    static bool Eligible(const ATOOLS::Particle * p);
  public:
    Recoil_Donors() = default;
    ~Recoil_Donors();

    /*!
      Replaces the donors by copies of the eligible products of every hadron
      decay upstream of the blob; none for a blob that no decay made.
    */
    void Collect(ATOOLS::Blob * blob);

    /*!
      The donors, for the stages to move.  The list stays owned here.
    */
    std::list<Proto_Particle *> * Donors() { return &m_donors; }

    /*!
      Puts every donor whose momentum changed into the blob, as described
      above.  Returns the number of donors that entered.
    */
    size_t Commit(ATOOLS::Blob * blob);

    /*!
      Undoes Commit: the originals leave the blob's incoming particles and
      are active again.  The copies are outgoing particles of the blob and
      go with them when the caller deletes those.
    */
    void Uncommit(ATOOLS::Blob * blob);

    /*!
      Deletes the copies and forgets the originals.
    */
    void Reset();
  };
}
#endif
