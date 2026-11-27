#ifndef YFS_Main_YFS_Generation_Probe_H
#define YFS_Main_YFS_Generation_Probe_H

#include "ATOOLS/Math/Vector.H"
#include <string>
#include <vector>

namespace YFS {

  /*
    YFS: GENERATION_PROBE collinear_isr - counts every phase-space point through
    the YFS generation chain, binned in v = 1 - s'/s and in the direction of the
    total initial-state photon momentum in the beam centre-of-mass frame (along
    the lighter beam, along the heavier beam, or wide). Each stage records the
    point if it gets that far; the last two also sum the weights. Written per
    process at exit to genprobe_<pid>.txt in the run directory. Diagnostic only, default none.
  */
  class Generation_Probe {
  public:
    enum class Stage { sampled = 0, make_yfs, isr_done, fsr_done, ps_weight, yfs_weight, n_stages };
    enum class Direction { unknown = 0, along_light, along_heavy, wide, n_directions };

    static Generation_Probe &Get();
    bool On() const { return m_on; }

    void StartPoint(int isr_channel, const std::string &channel_name, double v_sampled);
    void SetKinematics(double v, const ATOOLS::Vec4D &beam_a, const ATOOLS::Vec4D &beam_b,
                       const ATOOLS::Vec4D &photon_sum);
    void Record(Stage stage);
    void RecordPSWeight(double weight);
    void RecordYFSWeight(double yfs_weight, double born);
    //! keep the phase-space point of this weight; dump it at once if the weight is not finite
    void RecordPoint(const ATOOLS::Vec4D *moms, size_t n, double ps_weight);

    ~Generation_Probe();

  private:
    Generation_Probe();
    size_t Bin() const;

    static const size_t s_nvbins = 20;
    bool m_on;
    int m_channel;
    double m_v, m_psweight;
    Direction m_direction;
    std::vector<std::string> m_channel_names;
    // [stage][direction][vbin] counts, and weight sums at the weight stages
    std::vector<std::vector<std::vector<double>>> m_count, m_sumw;
    std::vector<std::vector<double>> m_channel_count, m_channel_sumw;
    // the largest event weights with their point: weight, v, direction, channel, ps, yfs, born
    struct Heavy { double w, v; int direction, channel; double ps, yfs, born; };
    std::vector<Heavy> m_heaviest;
    // point dumps (NaN phase-space weight, or Born above s_born_dump): lab and beam-CM invariants
    static constexpr double s_born_dump = 1e15;
    static const size_t s_max_dumps = 40;
    std::vector<ATOOLS::Vec4D> m_lastmoms;
    size_t m_ndumps = 0;
    void DumpPoint(const std::string &reason, double ps_weight, double born);
  };

}

#endif
