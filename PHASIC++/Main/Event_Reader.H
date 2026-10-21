#ifndef PHASIC__Main__Event_Reader_H
#define PHASIC__Main__Event_Reader_H

#include "ATOOLS/Phys/Cluster_Amplitude.H"
#include "ATOOLS/Phys/NLO_Subevt.H"
#include "ATOOLS/Org/Getter_Function.H"

#include <vector>
#include <string>
#include <limits>

namespace PHASIC {

  struct Event_Reader_Key {
    std::vector<std::string> m_files;
    // Process metadata propagated from Process_Base so readers can derive
    // backend-specific identifiers (e.g. Pepper's process spec) when the
    // user does not pass them explicitly via `Event_Files: <type>[<args>]`,
    // or, equivalently, `Event_Source: <type>[<args>]`.
    std::vector<long int> m_flavours;
    std::size_t m_nin {0};
    // Resolved, multiplicity-specific `Max_N_Quarks` of the process, i.e.
    // the upper limit on the total number of quarks it may contain,
    // counting the initial and the final state alike. Readers that steer a
    // backend generating its own flavour channels (e.g. Pepper) have to
    // forward this, or the backend would include channels that Sherpa
    // itself excludes. A value of at least nin + nout means "no limit".
    std::size_t m_nmaxq {std::numeric_limits<std::size_t>::max()};
  };// end of struct Event_Reader_Key

  class Event_Reader {
  protected:

    ATOOLS::Cluster_Amplitude *p_ampl;
    ATOOLS::NLO_subevt        *p_sub;

    std::vector<std::string> m_files;
    std::vector<long int> m_flavours;
    std::size_t m_nin;
    std::size_t m_nmaxq;

    double m_totalxs, m_unitwgt;
    int    m_compute;

    // Name of the phase-space generator that produced the events read in,
    // e.g. to keep track of it when the events are written out again. Empty
    // if it is unknown.
    std::string m_psgen;

    // Whether m_unitwgt is the maximum weight of the events read in, as is
    // needed to unweight them.
    bool m_hasmaxwgt {true};

    // The ratio of the weight the events read in were unweighted to and the
    // actual weight of the last one, which Phase_Space_Handler::Differential
    // treats like the enhance weight of the events Sherpa generates itself.
    // It differs from 1 if the events were unweighted with respect to an
    // enhanced weight, e.g. using an enhance function, but also for
    // overweight events. Either way, the event keeps its weight, and it is
    // neither rejected nor split into several events when unweighting again.
    double m_enhancewgt {1.0};

  public:

    typedef ATOOLS::Getter_Function
    <Event_Reader,Event_Reader_Key> Getter_Function;

  public:

    inline Event_Reader(const Event_Reader_Key &key):
      m_files(key.m_files), m_flavours(key.m_flavours), m_nin(key.m_nin),
      m_nmaxq(key.m_nmaxq),
      m_compute(1), p_ampl(NULL), p_sub(NULL) {}
    virtual ~Event_Reader() = default;

    virtual void PrintStatistics(std::ostream&) {};

    // Hook for readers that need a one-shot warm-up phase before the
    // first event can be read. Called by Sherpa's cross-section
    // calculation step (i.e. Matrix_Element_Handler::CalculateTotalXSecs)
    // in place of running its own integration. Readers are expected to
    // make this idempotent so that recursive calls from composite
    // processes (e.g. MC@NLO) only trigger the underlying warm-up once.
    virtual void WarmUp() {}

    // Optional teardown hook. Sherpa calls this during shutdown before so
    // readers that own background workers or library resources (e.g. Pepper)
    // can drain in-flight work and release them while their backing libraries
    // (e.g. MPI, Kokkos) are still alive. Must be idempotent: composite
    // processes (e.g. MC@NLO) may forward the call from several places.
    virtual void Finalize() {}

    virtual ATOOLS::Cluster_Amplitude *ReadEvent() = 0;
    virtual void StepBackward() = 0;

    inline double TotalXS() const { return m_totalxs; }
    inline double UnitWeight() const { return m_unitwgt; }
    inline const std::string &PhaseSpaceGenerator() const { return m_psgen; }
    inline bool HasMaxWeight() const { return m_hasmaxwgt; }
    inline double EnhanceWeight() const { return m_enhancewgt; }

    inline int Compute() const { return m_compute; }

    inline void SetAmpl(ATOOLS::Cluster_Amplitude *ampl) { p_ampl=ampl; }

    inline ATOOLS::NLO_subevt *SubEvt() const { return p_sub; }

  };// end of class Event_Reader
  
}// end of namespace PHASIC

#endif
