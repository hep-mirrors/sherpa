#ifndef SPINDLE_Tools_Split_Tools_H
#define SPINDLE_Tools_Split_Tools_H

#include "SPINDLE++/Tools/Cluster_Emission.H"

namespace SPINDLE {
  /*!
    The gluon-splitting tools of formation: the pair kernel, one splitter,
    and the cluster emission built on it.  None of them keeps state between
    calls, so one set serves the whole module; Spindle owns it.
  */
  class Split_Tools {
  private:
    Gluon_Splitting_Function m_kernel;
    Gluon_Splitter    m_splitter;
    Cluster_Emission  m_cluster;
  public:
    /*!
      Initialises the kernel and the splitter, and hands the splitter to
      the cluster emission.
    */
    void Init(Formation_Time * formation);

    const Cluster_Emission & Cluster() const { return m_cluster; }
  };
}
#endif
