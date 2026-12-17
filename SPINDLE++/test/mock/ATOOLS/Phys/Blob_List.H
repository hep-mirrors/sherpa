#ifndef STUB_BLOB_LIST_H
#define STUB_BLOB_LIST_H
#include "ATOOLS/Phys/Blob.H"
#include <iostream>
#include <list>
namespace ATOOLS {
  class Blob_List : public std::list<Blob*> {
  public:
    void ColorConservation(){}
  };
  //! Spindle prints the list on a retry
  inline std::ostream & operator<<(std::ostream & s,const Blob_List &) { return s; }
}
#endif
