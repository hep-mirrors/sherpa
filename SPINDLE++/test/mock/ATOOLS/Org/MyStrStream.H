#ifndef MOCK_MYSTRSTREAM_H
#define MOCK_MYSTRSTREAM_H
#include <sstream>
#include <string>
namespace ATOOLS {
  template <class T> std::string ToString(const T & v) {
    std::ostringstream s; s<<v; return s.str();
  }
}
#endif
