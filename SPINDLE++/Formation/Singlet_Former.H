#ifndef SPINDLE_Formations_Singlet_Former_H
#define SPINDLE_Formations_Singlet_Former_H

#include "SPINDLE++/Formation/Parton_Translator.H"
#include "SPINDLE++/Tools/Singlet_Tools.H"
#include "ATOOLS/Phys/Blob.H"
#include <list>

namespace SPINDLE {
  /*!
    ATOOLS::Particle -> Proto_Particle, grouped into colour singlets.
    This is the place where information crosses from the shower partons into
    SPINDLE's proto_particles: position, spin, and current mass, all set
    through the Parton_Translator.
  */
  class Singlet_Former {
  private:
    std::list<Singlet *>        * p_singlets;
    std::list<ATOOLS::Particle *> m_colparts;
    Parton_Translator           * p_translator;
    //! the blob hands over all spins; gluon_pol_guess and randomise_helicities
    bool m_spinsgiven, m_guesspol;

    /*!
      Filter relevant - i.e. coloured - particles and put a copy of them
      into the "active" list of coloured particles.
    */
    void ExtractOutgoingCols(ATOOLS::Blob * blob);
    /*!
      While there are particles left in the active list, singlets must be
      constructed, recursively along the following lines:
      - Take the first particle of the "active" list, make a new singlet, 
        put this particle into it, and remove it from the "active" list.
      - Look for colour connected partners - col2 will link up with col1.
        Move the colour-connected from the "active" list into the singlet.
      - The process stops when the ring is closed
    */
    bool FormSinglets();

    /*!
      The c and b momentum fractions the shower hands over, for the analysis.
    */
    void FillHeavyFractions() const;

    /*!
      The blob's mass, its partons and gluons, and for each parton its
      energy in the blob's rest frame, its production scale and its
      production point's distance from the blob's mean one.
    */
    void FillBlobPartons() const;

    /*!
      One singlet, by walking the colour line from a start until it closes.  
      An open line, or a walk that closes at once on a flow-singlet gluon
      fails the event.
    */
    bool MakeAnother();
    /*!
      Looking for the start of a new singlet:
      - first choice is a quark or anti-diquark: colour, but no anti-colour
      - if none triplet exists, pick the first octet (i.e. gluon)
    */
    ATOOLS::Particle * FindStart();
    /*!
      The parton whose anticolour continues colour line col, taken
      off the list.
    */
    ATOOLS::Particle * Next(const unsigned int & col);
    /*!
      Translate one parton into a Proto_Particle and append it to the singlet.
      Add all flags obtainable from the parton shower.
    */
    void Append(Singlet * singlet,ATOOLS::Particle * part);
    /*!
      The polarisation of each shower gluon, guessed from the parton it was
      most likely emitted by, and replacing its random one.  The shower's
      branchings are not seen, but a gluon's colour neighbours in the singlet
      are its candidate emitters, and of the two the one with the smaller
      p_g.p_n -- the more collinear, later branching -- is taken.  Its
      fraction is z = p_n.P/((p_n+p_g).P), P the singlet's momentum, the
      pair's relative kT and the emission plane are those of the two
      momenta, and Emission_Polarisation::Estimate gives the gluon the state
      that emission leaves: circular from the emitter's helicity, linear in
      the plane.  Every gluon is guessed from the states as they were
      before the guess, so the result does not depend on the order; a gluon
      the estimate has nothing for keeps its random state.
    */
    void GuessGluonPolarisations(Singlet * singlet) const;
    /*!
      Select the gluon's colour neighbours with the smaller p_g.p_n
    */
    Proto_Particle * LikelierEmitter(Singlet * singlet,
				     Singlet::iterator sit) const;
    /*!
      "Guesstimating" a gluon polarisation from the state of its emitter: the
      circular degree and linear polarisation the emission would leave; false
      if there is none, and the random polarisation stays
    */
    bool GuessPolarisation(const Proto_Particle * gluon,
                           const Proto_Particle * emitter,
                           const ATOOLS::Vec4D & P,double & circ,
                           ATOOLS::Vec3D & lpol) const;

  public:
    /*!
      The code of the hadron whose decay the blob's partons come from,
      followed up the production blobs through the shower; 0 if none.
    */
    static long DecayingHadron(ATOOLS::Blob * blob);

    Singlet_Former(std::list<Singlet *> * singlets,
		   Parton_Translator * translator);
    ~Singlet_Former();
    void Init();
    /*!
      We construct colour singlets, i.e. closed colour structures, from all
      coloured active particles entering the blob - these incoming partons
      originate from either shower, beam remnants or hadron decays.
    */
    bool operator()(ATOOLS::Blob * blob);
  };
}

#endif
