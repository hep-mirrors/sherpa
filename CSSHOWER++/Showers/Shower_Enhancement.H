#ifndef CSSHOWER_Showers_Shower_Enhancement_H
#define CSSHOWER_Showers_Shower_Enhancement_H

#include "ATOOLS/Math/Algebra_Interpreter.H"

#include <array>
#include <string>

namespace CSSHOWER {

  // VAR{expression}[|minimum|maximum], evaluated on a shower trial.
  class Shower_Enhancement: public ATOOLS::Tag_Replacer {
    ATOOLS::Algebra_Interpreter m_calc;
    static constexpr std::array variables{"z", "y", "x", "t", "Q2"};
    std::array<double, variables.size()> m_values;
    double m_min, m_max;
    bool m_hasbound;

  public:

    explicit Shower_Enhancement(const std::string& expression);
    // The interpreter retains this object as its tag replacer.
    Shower_Enhancement(const Shower_Enhancement&) = delete;
    Shower_Enhancement& operator=(const Shower_Enhancement&) = delete;

    double Evaluate(double z, double y, double x, double t, double Q2);
    bool HasBound() const { return m_hasbound; }
    double Bound() const { return m_max; }
    std::string ReplaceTags(std::string& expression) const override;
    ATOOLS::Term* ReplaceTags(ATOOLS::Term* term) const override;
    void AssignId(ATOOLS::Term* term) override;
  };
} // namespace CSSHOWER
#endif
