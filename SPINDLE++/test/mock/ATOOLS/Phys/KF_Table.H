#ifndef MOCK_KF_TABLE_H
#define MOCK_KF_TABLE_H
#include "ATOOLS/Phys/Flavour.H"
#include <map>
namespace ATOOLS {
  // a representative slice of Hadron_Init.C covering every requested multiplet
  struct KF_Info { double mass, width; };
  typedef std::map<long,KF_Info> KF_Table;
  /*!
    The name production iterates the table under.  Multiplet_Constructor walks
    every kf code with

        for (KFCode_ParticleInfo_Map::const_iterator kfit(s_kftable.begin()); ...)

    so the alias has to exist here or that file cannot be syntax-checked -- and
    it is the file where a mistake silently deletes a multiplet.
  */
  typedef KF_Table KFCode_ParticleInfo_Map;
  extern KF_Table s_kftable;
  inline double Flavour::HadMass() const {
    KF_Table::const_iterator it(s_kftable.find(long(m_kf)));
    return (it==s_kftable.end()) ? 0. : it->second.mass;
  }
  inline double Flavour::Width() const {
    KF_Table::const_iterator it(s_kftable.find(long(m_kf)));
    return (it==s_kftable.end()) ? 0. : it->second.width;
  }
}
#endif
