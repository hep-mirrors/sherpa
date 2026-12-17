#ifndef SPINDLE_Main_Spindle_H
#define SPINDLE_Main_Spindle_H

#include "SPINDLE++/Formation/Singlet_Former.H"
#include "SPINDLE++/Formation/Singlet_Mass_Shifter.H"
#include "SPINDLE++/Formation/Gluon_Decayer.H"
#include "SPINDLE++/Formation/Recoil_Donors.H"
#include "SPINDLE++/Decays/Cluster_Decays.H"
#include "ATOOLS/Phys/Blob_List.H"
#include "ATOOLS/Phys/Fragmentation_Base.H"
#include "ATOOLS/Org/Return_Value.H"
#include <list>
#include <string>

namespace SPINDLE {
  /*!
    The hadronisation: the blob's coloured partons to colour singlets, the
    singlets onto their mass shells, the singlets to clusters, the clusters'
    decays to hadrons, and the hadrons back into the blob.
  */
  class Spindle : public ATOOLS::Fragmentation_Base {
  private:
    std::list<Singlet *>        m_singlet_list;
    std::list<Cluster *>        m_cluster_list;
    std::list<Proto_Particle *> m_hadron_list;
    //! one formation time and one hadron table for the whole chain
    Formation_Time         m_formation;
    Multiplet_Table        m_multiplets;
    Parton_Translator      m_translator;
    Singlet_Former         m_sformer;
    Singlet_Mass_Shifter   m_massshifter;
    //! the gluon-splitting tools of formation
    Split_Tools          m_tools;
    Gluon_Decayer          m_gluondecayer;
    Cluster_Decays         m_clusterdecays;
    //! the products of the hadron decay that made the blob, as recoil partners
    Recoil_Donors          m_recoil;
    //! attempts per blob before the event is replaced
    int                    m_maxretries;

    void InitStages();
    ATOOLS::Return_Value::code Hadronize(ATOOLS::Blob * blob);
    int  RunStages(ATOOLS::Blob * blob);
    void FillOutgoingParticles(ATOOLS::Blob * blob);
    bool CheckOutput(ATOOLS::Blob * blob);
    void Reset();
  public:
    Spindle(std::string shower);
    ~Spindle();
    ATOOLS::Return_Value::code Hadronize(ATOOLS::Blob_List *);
  };
}
#endif
