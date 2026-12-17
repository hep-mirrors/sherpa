#include "SPINDLE++/Tools/Split_Tools.H"

using namespace SPINDLE;

void Split_Tools::Init(Formation_Time * formation) {
  m_kernel.Init();
  m_splitter.Init(m_kernel,*formation);
  m_cluster.Init(m_splitter);
}
