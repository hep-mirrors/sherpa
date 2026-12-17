#ifndef ATOOLS_Math_Histogram_H
#define ATOOLS_Math_Histogram_H
// Mock of ATOOLS::Histogram: the subset Spindle_Analysis uses, with the same
// signatures and the same .dat output format, so the analysis code compiles and
// writes identical files inside and outside Sherpa.
#include <string>
#include <vector>
#include <cstdio>
#include <cmath>

namespace ATOOLS {
  class Histogram {
  private:
    int    m_type, m_nbin;
    double m_lower, m_upper, m_binsize, m_fills;
    bool   m_log;
    double m_llo, m_lhi;
    std::vector<double> m_y;                 // [0] under, [nbin-1] over
    std::string m_name;
  public:
    Histogram(int type,double xmin,double xmax,int nbins,
              const std::string & name="") :
      m_type(type), m_nbin(nbins+2), m_lower(xmin), m_upper(xmax),
      m_fills(0.), m_y(nbins+2,0.), m_name(name) {
      /*!
        type = logarithmic*10 + (depth-1), so type >= 10 means log binning --
        the same encoding the real ATOOLS::Histogram uses.  Getting this wrong
        silently is worse than not having the mock: a t distribution declared
        logarithmic and binned linearly puts 90% of its entries in the first bin
        and looks like a spectrum that collapses at threshold.
      */
      m_log = (type>=10);
      if (m_log) {
        m_llo = std::log(xmin); m_lhi = std::log(xmax);
        m_binsize = (m_lhi-m_llo)/double(nbins);
      }
      else m_binsize = (xmax-xmin)/double(nbins);
    }
    void Insert(double x) { Insert(x,1.,1.); }
    void Insert(double x,double weight,double n=1.0) {
      m_fills += n;
      int i;
      if (m_log) i = (x>0.) ? int((std::log(x)-m_llo)/m_binsize)+1 : 0;
      else       i = int((x-m_lower)/m_binsize)+1;
      if (x<m_lower) i = 0;
      if (x>=m_upper) i = m_nbin-1;
      if (i<0) i = 0;
      if (i>=m_nbin) i = m_nbin-1;
      m_y[i] += weight;
    }
    void Scale(double f) { for (size_t i=0;i<m_y.size();i++) m_y[i] *= f; }
    void Finalize() {
      double s(0.);
      for (int i=1;i<m_nbin-1;i++) s += m_y[i];
      if (s<=0.) return;
      for (int i=1;i<m_nbin-1;i++) {
        double w(m_log?(std::exp(m_llo+double(i)*m_binsize)-
                        std::exp(m_llo+double(i-1)*m_binsize)):m_binsize);
        m_y[i] /= s*w;
      }
    }
    void Output(const std::string & name) const {
      FILE * f(fopen(name.c_str(),"w"));
      if (!f) return;
      fprintf(f,"# %s   %d bins in [%g,%g], %g fills\n",
              m_name.c_str(),m_nbin-2,m_lower,m_upper,m_fills);
      for (int i=1;i<m_nbin-1;i++) {
        double lo(m_log?std::exp(m_llo+double(i-1)*m_binsize)
                       :m_lower+double(i-1)*m_binsize);
        double hi(m_log?std::exp(m_llo+double(i)*m_binsize)
                       :m_lower+double(i)*m_binsize);
        fprintf(f,"%12.6f %12.6f %14.6e\n",lo,hi,m_y[i]);
      }
      fclose(f);
    }
    double Fills() const { return m_fills; }
    int    Nbin()  const { return m_nbin-2; }
    double Value(int i) const { return m_y[i]; }
    double Xmin()  const { return m_lower; }
    double BinSize() const { return m_binsize; }
    const std::string & Name() const { return m_name; }
  };
}
#endif
