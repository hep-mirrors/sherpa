#ifndef MOCK_ATOOLS_Org_Scoped_Settings_H
#define MOCK_ATOOLS_Org_Scoped_Settings_H
/*!
  Scoped_Settings lives in its own header in ATOOLS, and Settings.H only
  forward-declares it.  Keeping that split here is what lets a source which
  forgets this include fail in the same way it fails in Sherpa.
*/
#include <string>
#include "ATOOLS/Org/Settings.H"
namespace ATOOLS {
  class Scoped_Settings {
    double m_d; int m_i; bool m_b; std::string m_s;
  public:
    Scoped_Settings() : m_d(0.), m_i(0), m_b(false) {}
    Scoped_Settings & operator[](const std::string &) { return *this; }
    Scoped_Settings & SetDefault(const double & v)
    { m_d = v; m_i = int(v); m_b = (v>0.); return *this; }
    Scoped_Settings & SetDefault(const int & v)
    { m_i = v; m_d = double(v); m_b = (v!=0); return *this; }
    Scoped_Settings & SetDefault(const bool & v)
    { m_b = v; m_i = v?1:0; m_d = m_i; return *this; }
    Scoped_Settings & SetDefault(const std::string & v)
    { m_s = v; return *this; }
    //! returns the default, always: see the file comment
    template <class T> T Get() const;
  };

  template <> inline double      Scoped_Settings::Get<double>() const { return m_d; }
  template <> inline int         Scoped_Settings::Get<int>()    const { return m_i; }
  template <> inline bool        Scoped_Settings::Get<bool>()   const { return m_b; }
  template <> inline std::string Scoped_Settings::Get<std::string>() const { return m_s; }

  inline Scoped_Settings & Settings::GetMainSettings()
  { static Scoped_Settings s; return s; }
}
#endif
