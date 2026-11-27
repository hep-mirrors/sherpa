#ifndef PHASIC_Channels_ISR_Channels_H
#define PHASIC_Channels_ISR_Channels_H

#include "PDF/Main/ISR_Handler.H"
#include "PHASIC++/Channels/Multi_Channel.H"
#include "YFS/Main/YFS_Handler.H"

namespace PHASIC {
  class Phase_Space_Handler;
  class ISR_Channels: public Multi_Channel {
  public:
    // What the channels sample: the PDF (or beam-less) s' and y, or the s'
    // that YFS radiates down to. In electron-ion running both exist side by
    // side, the YFS set on its own key "YFS".
    enum class role { pdf, yfs };
  private:
    Phase_Space_Handler * p_psh;
    std::string           m_keyid;
    PDF::ISR_Handler    * p_isrhandler;
    YFS::YFS_Handler    * p_yfshandler;
    role                  m_role;
    PDF::isrmode::code    m_isrmode;
    PDF::isrtype::code    m_isrtype[2];
    channelinfos          m_isrparams;
    std::set<double>      m_yexponents, m_spexponents;

    bool MakeChannels();
    void CheckForStructuresFromME();
    //! YFS ISR with a 2 -> 1 Born whose particle has a width
    bool YFSSingleResonance() const;
    bool CreateChannels();
    void AddSimplePole(const size_t & chno,const size_t & mode);
    void AddResonance(const size_t & chno,const size_t & mode);
    void AddThreshold(const size_t & chno,const size_t & mode);
    void AddLeadingLog(const size_t & chno,const size_t & mode);    
  public:
    ISR_Channels(Phase_Space_Handler *const psh,const std::string &name,
                 const role r);
    inline ~ISR_Channels() {}
    inline bool Initialize()          { return MakeChannels(); }
    inline channelinfos &Parameters() { return m_isrparams;  } 
  };// end of class ISR_Channels

}//end of namespace PHASIC

#endif
