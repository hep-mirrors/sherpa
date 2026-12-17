#ifndef MOCK_MESSAGE_H
#define MOCK_MESSAGE_H
#include <iostream>
#define msg_Error() std::cerr
#define msg_Out()   std::cout
#define msg_Debugging() std::cout
#define msg_IODebugging() std::cout
#define msg_Tracking() std::cout
/*!
  The `msg` singleton, for the one production use outside the msg_* macros:
  AdjustMomenta guards a dump with msg->LevelIsDebugging().  Always false here
  -- a syntax check needs no verbosity levels, and a linked harness would
  simply never take that branch.
*/
namespace ATOOLS {
  class Message_Mock { public: bool LevelIsDebugging() const { return false; } };
  inline Message_Mock * MsgSingleton() { static Message_Mock m; return &m; }
}
#define msg (ATOOLS::MsgSingleton())
#endif
#ifndef METHOD
#define METHOD __PRETTY_FUNCTION__
#endif
#define msg_Info() std::cout
