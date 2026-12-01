#ifndef TESTS_UNIT_PHASIC_TEST_UTILS_H
#define TESTS_UNIT_PHASIC_TEST_UTILS_H

// The part of master's PHASIC unit-test helpers the tests on rel-3-0-x use.

#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Phys/KF_Table.H"

namespace PHASIC_Test {

// Seed the globals a bare sherpa_tests run leaves uninitialised. The settings
// singleton cannot be seeded from a string on rel-3-0-x, so nothing that reads
// or registers settings, such as AddParticle, can run in these tests.
inline void SeedGlobals()
{
  if (!ATOOLS::msg) ATOOLS::msg = new ATOOLS::Message();
}

// Temporarily replace one KF-table entry and restore the previous entry (or
// its absence) on destruction. Unlike AddParticle, this neither throws on nor
// alters an entry other tests share.
class ScopedParticle {
  ATOOLS::Particle_Info m_info;
  ATOOLS::Particle_Info* p_previous;
public:
  explicit ScopedParticle(kf_code kf)
  {
    const auto it = ATOOLS::s_kftable.find(kf);
    p_previous = it == ATOOLS::s_kftable.end() ? nullptr : it->second;
    m_info.m_kfc = kf;
    ATOOLS::s_kftable[kf] = &m_info;
  }
  ~ScopedParticle()
  {
    if (p_previous) ATOOLS::s_kftable[m_info.m_kfc] = p_previous;
    else ATOOLS::s_kftable.erase(m_info.m_kfc);
  }
  ScopedParticle(const ScopedParticle&) = delete;
  ScopedParticle& operator=(const ScopedParticle&) = delete;
};

}

#endif
