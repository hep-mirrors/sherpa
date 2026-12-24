#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "CSSHOWER++/Showers/Shower_Enhancement.H"

#include <algorithm>
#include <limits>
#include <sstream>

using namespace CSSHOWER;
using namespace ATOOLS;

Shower_Enhancement::Shower_Enhancement(const std::string& expression)
    : m_values{.5, .5, .5, 1., 1.},
      m_min(std::numeric_limits<double>::lowest()),
      m_max(std::numeric_limits<double>::max()), m_hasbound(false)
{
  // Split only after VAR{...}, so logical OR inside the expression is retained.
  const size_t close = expression.rfind('}');
  std::string formula;
  if (expression == "1")
    formula = "1";
  else {
    if (expression.find("VAR{") != 0 || close == std::string::npos)
      THROW(fatal_error, "SHOWER: ENHANCE_FUNCTION requires "
                         "VAR{expression}[|minimum|maximum]");
    formula = expression.substr(4, close - 4);
    if (formula.find_first_not_of(" \t\n\r\f\v") == std::string::npos)
      THROW(fatal_error,
            "SHOWER: ENHANCE_FUNCTION requires a nonempty expression");
    if (close + 1 < expression.size()) {
      std::istringstream range(expression.substr(close + 1));
      char first, second;
      if (!(range >> first >> m_min >> second >> m_max) || first != '|' ||
          second != '|' || !(range >> std::ws).eof())
        THROW(fatal_error,
              "SHOWER: ENHANCE_FUNCTION requires |minimum|maximum");
      m_hasbound = true;
      if (IsBad(m_min) || IsBad(m_max) || m_min > m_max || m_min <= 0.)
        THROW(fatal_error, "Invalid SHOWER: ENHANCE_FUNCTION range: require 0 "
                           "< minimum <= maximum");
    }
  }
  m_calc.SetTagReplacer(this);
  m_calc.AddTag("M_PI", ToString(M_PI, 17));
  m_calc.AddTag("M_E", ToString(exp(1.), 17));
  for (const auto variable : variables)
    m_calc.AddTag(variable, "0.5");
  m_calc.Interprete(formula);
  if (m_calc.Calculate()->Type() != 'D')
    THROW(fatal_error,
          "SHOWER: ENHANCE_FUNCTION must evaluate to a real scalar");
}

std::string Shower_Enhancement::ReplaceTags(std::string& expression) const
{
  return m_calc.ReplaceTags(expression);
}

void Shower_Enhancement::AssignId(Term* term)
{
  for (size_t i = 0; i < variables.size(); ++i)
    if (term->Tag() == variables[i]) {
      term->SetId(i);
      return;
    }
  if (term->Tag() == "M_PI" || term->Tag() == "M_E") {
    term->SetId(variables.size());
    return;
  }
  THROW(fatal_error,
        "Unknown SHOWER: ENHANCE_FUNCTION variable: " + term->Tag());
}

Term* Shower_Enhancement::ReplaceTags(Term* term) const
{
  if (term->Id() < m_values.size()) term->Set(m_values[term->Id()]);
  return term;
}

double Shower_Enhancement::Evaluate(double z, double y, double x, double t,
                                    double Q2)
{
  m_values = {z, y, x, t, Q2};
  const Term* result = m_calc.Calculate();
  if (result->Type() != 'D')
    THROW(fatal_error,
          "SHOWER: ENHANCE_FUNCTION must evaluate to a real scalar");
  const double value = result->Get<double>();
  if (IsBad(value))
    THROW(fatal_error, "Non-finite SHOWER: ENHANCE_FUNCTION value");
  return std::clamp(value, m_min, m_max);
}
