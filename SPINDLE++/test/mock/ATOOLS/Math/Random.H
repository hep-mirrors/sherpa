#ifndef MOCK_RANDOM_H
#define MOCK_RANDOM_H
#include <random>
namespace ATOOLS {
  class Random {
    std::mt19937_64 m_e; std::uniform_real_distribution<double> m_u;
    std::normal_distribution<double> m_g;
  public:
    Random(unsigned s=12345):m_e(s),m_u(0.,1.),m_g(0.,1.){}
    double Get(){return m_u(m_e);}
    double GetGaussian(){return m_g(m_e);}
    void SetSeed(unsigned s){m_e.seed(s);}
  };
  extern Random * ran;
}
#endif
