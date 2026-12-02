#ifndef YFS_Main_Underlying_Born_H
#define YFS_Main_Underlying_Born_H

#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Phys/Flavour.H"

#include <functional>

namespace YFS {

  /*!
    ISR only, for a hard process with QCD partons beyond one quark pair
    (multi-jet merging, MC@NLO): the QED weight, ACRAIC and its streams
    included, is computed on the underlying 2 -> 2 Born, with that process's
    providers and Comix processes and the momenta projected onto it
    (YFS_Handler::GenerateWeightOnUnderlyingBorn). Every QED factor is a ratio
    to the Born, so it then multiplies the event's matrix element. Photons
    couple only to the leptons, so the correlation dropped is the hard photon
    with the hard parton beyond the collinear and soft limits.
  */
  struct Underlying_Born {
    //! the 2 -> 2 process; for a container (e.g. 93 93) the channel's
    //! underlying Born is the event's quark pair (ChannelFlavours)
    ATOOLS::Flavour_Vector m_flavs;
    std::function<void()> m_activate, m_restore; //!< its providers, then the event's
    //! its Born at the momenta, for the underlying channel's flavours, as SetBorn
    std::function<double(const ATOOLS::Vec4D_Vector&,
                         const ATOOLS::Flavour_Vector&)> m_born;
    //! the underlying Born flavours of an event of the channel fl
    ATOOLS::Flavour_Vector ChannelFlavours(const ATOOLS::Flavour_Vector &fl) const
    {
      bool container(false);
      for (size_t i(2); i < m_flavs.size(); ++i)
        if (m_flavs[i].Size() > 1) container = true;
      if (!container) return m_flavs;
      ATOOLS::Flavour_Vector born(fl.begin(), fl.begin() + 2);
      for (size_t i(2); i < fl.size(); ++i)
        if (!fl[i].IsGluon()) born.push_back(fl[i]);
      return born;
    }
  };

}

#endif
