#ifndef MOCK_EXCEPTION_H
#define MOCK_EXCEPTION_H
#include <stdexcept>
#include <string>
#include <cstdlib>
#include <iostream>
namespace ATOOLS { enum ex_type { fatal_error, normal_exit, critical_error }; }
#define THROW(type,msg) do { std::cerr<<"["<<#type<<"] "<<msg<<std::endl; \
                             if (ATOOLS::type==ATOOLS::normal_exit) std::exit(0); \
                             else throw std::runtime_error(msg); } while(0)
#endif
