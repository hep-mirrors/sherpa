#ifndef STUB_FRAGBASE_H
#define STUB_FRAGBASE_H
#include "ATOOLS/Phys/Blob_List.H"
#include <string>
namespace ATOOLS {
  class Fragmentation_Base {
  protected:
    bool m_shrink;
  public:
    Fragmentation_Base() : m_shrink(false) {}
    virtual ~Fragmentation_Base() {}
    void ReadMassParameters() {}
    void Shrink(Blob_List *) {}
  };
}
#define DEFINE_FRAGMENTATION_GETTER(A,B)
#endif
