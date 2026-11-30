#ifndef ATOOLS_Math_Lookup_Tables_H
#define ATOOLS_Math_Lookup_Tables_H

#include <cstddef>
#include <fstream>
#include <iosfwd>
#include <memory> // For std::unique_ptr
#include <vector>

namespace ATOOLS {
  struct axis_mode {
    enum code { linear = 1, log = 2 };
  };

  class axis {
  public:

    size_t m_nbins;
    double m_xmin, m_xmax, m_xstep;
    axis_mode::code m_mode;
    axis(size_t nbins, double xmin, double xmax,
         axis_mode::code mode = axis_mode::linear);
    axis(const axis& old) = default;
    ~axis() = default;
    double x(size_t bin) const;
    size_t bin(double x) const;
    // Fractional position of x inside the given bin: 0 at the bin's lower
    // node, 1 at its upper one. Measured in the axis' own metric, i.e. in
    // log(x) for a log axis, so that interpolation matches the node spacing.
    // Returns 0 for any x on a single-bin or zero-width axis, which is flat:
    // only node 0 is ever filled, so the caller must not scale it.
    double weight(size_t bin, double x) const;
    // Coordinate at a fractional position inside a bin, measured in the axis'
    // own metric. This is the inverse of weight() for non-flat axes. A bin at
    // or beyond the upper edge snaps to x_max, matching x(size_t).
    double coordinate(size_t bin, double weight) const;
  };

  class OneDim_Table {
  private:
    axis m_x;
    std::vector<double> m_values;
  public:
    explicit OneDim_Table(const axis& xbins);
    void Fill(size_t xbin, double value);
    void Rescale(double factor);
    double operator()(double x) const;
    double Inverse(double value) const;
    double Integral() const;
    std::unique_ptr<OneDim_Table> Cumulative(double expo,
                                             double& integral) const;
    void OutputToCSV(std::ofstream& outfile) const;

    // Text (de)serialisation of axis + values, for caching (see Lookup_Tables.C).
    void Write(std::ostream& os) const;
    static std::unique_ptr<OneDim_Table> Read(std::istream& is);

    inline double Value(size_t xbin) const { return m_values[xbin]; }
    inline size_t NBins() const { return m_x.m_nbins; }
    inline const axis& GetAxis() const { return m_x; }
  };

  class OneDim_Flexible_Table {
  private:
    size_t              m_nbins;
    double              m_xmin, m_xmax, m_ymin, m_ymax;
    std::vector<double> m_x, m_y;
    bool                m_loglog;
  public:
    explicit OneDim_Flexible_Table(const std::string & path, bool loglog=false);
    double operator()(double x) const;
    void NormalizeByBinWidth();
    inline const std::vector<double> * GetX() const { return &m_x; }
    inline const std::vector<double> * GetY() const { return &m_y; }
    inline const size_t               NBins() const { return m_nbins; }
  };
    
  class TwoDim_Table {
  private:

    axis m_x, m_y;
    std::vector<double> m_values;

    inline size_t Index(size_t xbin, size_t ybin) const
    {
      return xbin * (m_y.m_nbins + 1) + ybin;
    }

  public:

    TwoDim_Table(const axis& xbins, const axis& ybins);
    void Fill(size_t xbin, size_t ybin, double value);
    double operator()(double x, double y) const;
    double Integral(size_t naxis, size_t bin) const;
    std::unique_ptr<OneDim_Table>
    Cumulative(double expo, size_t naxis, size_t bin, double& integral) const;
    // Invert a table that is monotonic in its 2nd axis (a per-x CDF in y):
    // returns a table I(x, v) = y such that (*this)(x, y) = v, sampled on
    // nbins linearly-spaced v values spanning the global value range.
    std::unique_ptr<TwoDim_Table> Invert(size_t axislabel, size_t nbins) const;
    // Invert a table that is monotonically increasing in its 2nd axis on the
    // fly: returns y such that (*this)(x, y) = value. Each x node is inverted
    // like OneDim_Table::Inverse, x is clamped to its axis range and the
    // results of the two neighbouring x nodes are interpolated.
    double Inverse(double x, double value) const;
    void OutputToCSV(std::ofstream& outfile) const;

    // Text (de)serialisation of axes + values, for caching (see Lookup_Tables.C).
    void Write(std::ostream& os) const;
    static std::unique_ptr<TwoDim_Table> Read(std::istream& is);

    double Value(size_t xbin, size_t ybin) const
    {
      return m_values[Index(xbin, ybin)];
    }
    inline const axis& GetAxis(size_t dim) const
    {
      return dim == 0 ? m_x : m_y;
    }
  };

  class ThreeDim_Table {
  private:

    axis m_x, m_y, m_z;
    std::vector<double> m_values;

    inline size_t Index(size_t xbin, size_t ybin, size_t zbin) const
    {
      return (xbin * (m_y.m_nbins + 1) + ybin) * (m_z.m_nbins + 1) + zbin;
    }

  public:

    ThreeDim_Table(const axis& xbins, const axis& ybins, const axis& zbins);
    void Fill(size_t xbin, size_t ybin, size_t zbin, double value);
    double operator()(double x, double y, double z) const;
    double Value(size_t xbin, size_t ybin, size_t zbin) const
    {
      return m_values[Index(xbin, ybin, zbin)];
    }
    void OutputToCSV(std::ofstream& outfile) const;
  };
} // namespace ATOOLS
#endif
