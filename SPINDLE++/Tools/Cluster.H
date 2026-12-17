#ifndef SPINDLE_Tools_Cluster_H
#define SPINDLE_Tools_Cluster_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include "SPINDLE++/Tools/Angular_Momentum.H"
#include "ATOOLS/Math/Vector.H"
#include <complex>
#include <list>   // Cluster_List below
#include <vector>

namespace SPINDLE {
  /*!
    Cluster mainly acts as container for the combination of
    two Proto_Particles into one colour-neutral cluster, carrying
    information about its overall momentum, angular momentum,
    and related quantum numbers.
  */
  class Cluster {
  private:
    std::pair<Proto_Particle *,Proto_Particle *> m_parts;
    ATOOLS::Vec4D    m_momentum;
    Angular_Momentum m_angmom;   
    size_t m_l;                  
    int    m_m;                  
    int    m_S2, m_MS2, m_J2;  //!< 2S, 2MS, 2J (doubled: half-integers exact)
    int    m_P, m_C;           //!< parity, C-parity (0 = undefined)
    //! the J-state on the packet's triad: a_M for 2M = 2J - 2i, normalised;
    //! empty for the eigenstate |J, M = m + M_S>
    std::vector<std::complex<double> > m_amps;
    /*!
      How many decays into a hadron and a cluster deep the cluster is:
      - 0   primary   -- made in formation, from the shower partons and the
                         gluon splittings.
      - n   secondary -- the C' of n successive such decays.
    */
    int m_generation;
  public:
    Cluster(std::pair<Proto_Particle *,Proto_Particle *> parts);
    Cluster(Proto_Particle * part1,Proto_Particle * part2);
    ~Cluster();
    void Clear();
    ATOOLS:: Vec4D   & Momentum()        { return m_momentum; } 
    Angular_Momentum & AngularMomentum() { return m_angmom; }
    size_t L()          const { return m_l; }
    int    M()          const { return m_m; }
    int    TwoS()       const { return m_S2; }
    int    TwoMS()      const { return m_MS2; }
    int    TwoJ()       const { return m_J2; }
    int    P()          const { return m_P; }
    int    C()          const { return m_C; }
    int    Generation() const { return m_generation; }
    bool   IsPrimary()  const { return m_generation==0; }

    void   SetSpin(const int & S2,const int & MS2,const int & J2) {
      m_S2 = S2; m_MS2 = MS2; m_J2 = J2;
    }
    void   SetMomentum(const ATOOLS::Vec4D & mom) { m_momentum = mom; } 
    void   SetLM(const size_t & l,const int & m)  { m_l = l; m_m = m; }
    void   SetPC(const int & P,const int & C)     { m_P = P; m_C = C; }
    void   SetAmplitudes(const std::vector<std::complex<double> > & a) {
      m_amps = a;
    }
    const std::vector<std::complex<double> > & Amplitudes() const {
      return m_amps;
    }
    void   SetGeneration(const int & g)           { m_generation = g; }

    //! where the cluster sits: the mean of its constituents' positions
    ATOOLS::Vec4D Vertex() const {
      return Proto_Particle::MeanPosition({m_parts.first,m_parts.second});
    }
    Proto_Particle * operator[](size_t pos) {
      if (pos==0) return m_parts.first;
      if (pos==1) return m_parts.second;
      return NULL;
    }

    /*!
      A hadron the cluster makes, placed at its vertex and continuing the
      line of constituent from: 0 or 1, 2 for both (it carries content of
      each), -1 for none (a photon).
    */
    Proto_Particle * AtVertex(Proto_Particle * h,const int & from);

    /*!
      Frees the list, its clusters and their constituents, which the
      clusters own.
    */
    static void DeleteAll(std::list<Cluster *> & clusters);

    friend std::ostream & operator<<(std::ostream &,const Cluster &);
  };

  typedef std::list<Cluster *>         Cluster_List;
  typedef Cluster_List::iterator       Cluster_Iterator;
  typedef Cluster_List::const_iterator Cluster_Const_Iterator;

  std::ostream & operator<<(std::ostream & s, const Cluster_List & pl);
}
#endif
