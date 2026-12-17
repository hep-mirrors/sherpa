#ifndef STUB_RETVAL_H
#define STUB_RETVAL_H
#include <string>
#include <iostream>
namespace ATOOLS {
  class Return_Value {
  public:
    enum code { Nothing, Success, Retry_Event, New_Event };
    static void IncCall(const std::string &) {}
  };
  inline std::ostream & operator<<(std::ostream & s,const Return_Value::code &){return s;}
}
#endif
