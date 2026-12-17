#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Phys/KF_Table.H"
#include "ATOOLS/Org/Message.H"
#include <algorithm>
#include <cstdlib>

using namespace SPINDLE;
using namespace ATOOLS;

Multiplet_Table::Multiplet_Table() {}

/*!
  Decompose a PDG code and decide whether it belongs to one of the requested
  multiplets.  The trailing digit is 2J+1 throughout; what distinguishes the
  families is the leading modifier, which encodes the radial and orbital
  excitation.

  kf = iso*9e6 + exr*1e5 + exl*1e4 + fl3*1e3 + fl2*1e2 + fl1*10 + spin2

  spin2 is 2J+1, so a meson's J is (spin2-1)/2 and a baryon's 2J is spin2-1.
  fl3 != 0 marks a baryon.  Returns "" only for spin2 = 0, which is not a
  hadron -- every real hadron gets a name.
*/

std::string Multiplet_Table::MultipletNameOf(const long & kf) {
  long k = labs(kf);
  int iso = int(k/9000000);   k -= long(iso)*9000000;
  int exr = int(k/100000);    k -= long(exr)*100000;
  int exl = int(k/10000);     k -= long(exl)*10000;
  //! f_0(980)'s 1 counts the nonet's second isoscalar, it is not an L
  if (IsSecondScalar(kf)) exl = 0;
  int fl3 = int(k/1000);      k -= long(fl3)*1000;
  int fl2 = int(k/100);       k -= long(fl2)*100;
  int fl1 = int(k/10);        k -= long(fl1)*10;
  int spin2 = int(k);   // = not (), which is the most vexing parse
  if (spin2<=0) return std::string("");
  std::string n = fl3==0 ? "M_" : "B_";
  if (iso!=0) n += std::string("I")+std::to_string(iso)+"_";
  n += std::string("R")+std::to_string(exr);
  if (fl3!=0)
    return n+"_L"+std::to_string(exl)+"_2J"+std::to_string(spin2-1);
  //! the PDG's 9-codes number states, they do not follow the L table
  if (iso!=0)
    return n+"_L"+std::to_string(exl)+"_J"+std::to_string((spin2-1)/2);
  int L = 0, twoS = 0, P = 0;
  if (!MesonLS(exl,spin2-1,iso!=0,L,twoS,P))
    return n+"_N"+std::to_string(exl)+"_J"+std::to_string((spin2-1)/2);
  return n+"_L"+std::to_string(L)+"_S"+std::to_string(twoS/2)+
         "_J"+std::to_string((spin2-1)/2);
}

/*!
  The PDG's table of meson codes by n_L and J (Monte Carlo particle
  numbering scheme, the L = J - 1, J, J + 1 columns), up to J = 3.
*/
bool Multiplet_Table::MesonLS(const int & nL,const int & twoJ,const bool & iso,
                              int & L,int & twoS,int & P) {
  if (iso) {
    if (twoJ!=0 || nL!=0) return false;
    L = 1; twoS = 2; P = 1;
    return true;
  }
  static const int rows[11][5] = {{0,0,0,0,-1},{0,2,0,2,-1},{0,4,1,2,1},
                                  {0,6,2,2,-1},{1,0,1,2,1},{1,2,1,0,1},
                                  {2,2,1,2,1},{3,2,2,2,-1},{1,4,2,0,-1},
                                  {2,4,2,2,-1},{3,4,3,2,1}};
  for (const auto & r : rows) {
    if (r[0]!=nL || r[1]!=twoJ) continue;
    L = r[2]; twoS = r[3]; P = r[4];
    return true;
  }
  return false;
}

const std::vector<long> & Multiplet_Table::Anchors() {
  static const std::vector<long> anchors = {111L,113L,115L,117L,9000111L,10111L,
                                            10113L,20113L,2112L,1114L,102112L,
                                            202112L};
  return anchors;
}

/*!
  The light scalar nonet in the PDG's numbering: a_0(980) 9000111, K_0*
  9000311 and 9000321, f_0(500) 9000221, and f_0(980) 9010221.
*/
bool Multiplet_Table::IsSecondScalar(const long & kf) {
  return labs(kf)==9010221;
}

bool Multiplet_Table::Classify(const Flavour & fl,Hadron_Entry & entry) const {
  long kf = labs(long(fl.Kfcode()));
  if (kf<=0) return false;
  entry.multiname = MultipletNameOf(kf);
  //! the iso digit is stripped before decoding and passed on as a flag
  long iso = kf/9000000;
  kf -= iso*9000000;
  int twoJp1 = int(kf%10);
  if (twoJp1<1) return false;
  // PDG: kf =  modifier*1000             + n_q1*100 + n_q2*10 + (2J+1) for a meson
  //      kf = modifier*10000 + n_q1*1000 + n_q2*100 + n_q3*10 + (2J+1) for a baryon
  // A baryon therefore has all three quark digits non-zero.
  bool baryon = ((kf/1000)%10)!=0 && ((kf/100)%10)!=0 && ((kf/10)%10)!=0;
  entry.flav = fl; entry.mass = fl.HadMass(); entry.twoJ = twoJp1-1;
  entry.C = 0; entry.q3 = 0; entry.baryon = baryon;

  // the baryon branch is its own method, which keeps Classify short
  if (baryon) return ClassifyBaryon(fl,kf,entry);
  return ClassifyMeson(kf,iso!=0,entry);
}

/*!
  Multiplet membership by anchor hadron.
  A multiplet is in if some anchor kf claims its name and carries a non-zero
  weight. An unclaimed multiplet is counted and named at the end of Init, because
  "this hadron exists and no anchor asked for it" is potentially important
  information.
*/
bool Multiplet_Table::Wanted(const Hadron_Entry & e) const {
  if (!hadpars->IsAnchored(e.multiname)) {
    m_unanchored.insert(e.multiname);
    return false;
  }
  return hadpars->MultipletWeight(e.multiname)>0.;
}

void Multiplet_Table::Init() {
  m_entries.clear();
  for (KF_Table::const_iterator kit=s_kftable.begin();kit!=s_kftable.end();kit++) {
    const Flavour fl = kit->first;
    if (!fl.IsHadron() || fl.IsDiQuark()) continue;
    Hadron_Entry e;
    if (!Classify(fl,e) || e.mass<=0. || !Wanted(e)) continue;
    m_entries.push_back(e);
  }
  std::sort(m_entries.begin(),m_entries.end(),
            [](const Hadron_Entry & a,const Hadron_Entry & b) { return a.mass<b.mass; });
  msg_Info()<<"SPINDLE Multiplet_Table: "<<m_entries.size()
            <<" hadrons in the requested multiplets.\n";
  for (const std::string & n : m_unanchored)
    if (!n.empty()) msg_Info()<<"   multiplet "<<n<<" has no anchor; not built.\n";
  CheckAnchors();
}

/*!
  An anchor with a nonzero weight whose multiplet came out empty is a weight
  that switches on nothing; an anchor at weight 0 is off on purpose.  An
  anchor missing from the particle table is reported as such; one that is
  there and still builds nothing is a classification error, kept for the
  tests (BadAnchors).
*/
void Multiplet_Table::CheckAnchors() const {
  std::set<std::string> seen;
  m_badanchors.clear();
  for (const Hadron_Entry & e : m_entries) seen.insert(e.multiname);
  for (long a : Anchors()) {
    const std::string n = MultipletNameOf(a);
    if (hadpars->MultipletWeight(n)<=0. || seen.find(n)!=seen.end()) continue;
    if (s_kftable.find(a)==s_kftable.end()) {
      msg_Info()<<"SPINDLE Multiplet_Table: anchor "<<a<<" -> "<<n
                <<" is not in the run's particle table; the multiplet is empty.\n";
      continue;
    }
    m_badanchors.insert(a);
    msg_Error()<<METHOD<<": anchor "<<a<<" -> "<<n<<" is in the particle table"
               <<" but its multiplet came out empty: it cannot be classified.\n";
  }
}

//! see the header: by-flavour lookup so twoJ can be read outside the decayer
/*!
  The antiparticle resolves to its own entry.

  The table stores one entry per hadron, not per hadron and antihadron, so an
  exact match returns NULL for every antibaryon and every charged antimeson --
  and a caller that then skipped the pair would silently lose half the
  channels.  Cluster_To_Hadrons::Entry_Of folds the bar the same way, so the
  two cannot answer differently.
*/
const Hadron_Entry * Multiplet_Table::Entry(const Flavour & h) const {
  for (size_t i=0;i<m_entries.size();i++)
    if (m_entries[i].flav==h) return &m_entries[i];
  for (size_t i=0;i<m_entries.size();i++)
    if (m_entries[i].flav==h.Bar()) return &m_entries[i];
  return NULL;
}

/*!
  The parity condition and the triangle, nothing else.
*/
std::vector<std::pair<int,int> >
Multiplet_Table::AllowedLS(const int & twoJ,const int & P,
                           const Hadron_Entry & h1,const Hadron_Entry & h2,
                           const int & P1,const int & P2) {
  std::vector<std::pair<int,int> > out;
  int par = P*P1*P2;
  int s1 = h1.twoJ, s2 = h2.twoJ;
  for (int S2=abs(s1-s2);S2<=s1+s2;S2+=2) {
    for (int L=0;L<=(twoJ+S2)/2+1;L++) {
      if (((L%2)?-1:1)!=par) continue;
      if (2*L+S2<twoJ || abs(2*L-S2)>twoJ) continue;
      out.push_back(std::make_pair(L,S2));
    }
  }
  return out;
}

/*!
  The baryon half of Classify. See the header.
*/
bool Multiplet_Table::ClassifyBaryon(const Flavour & fl,const long & kf,
                                     Hadron_Entry & entry) const {
  entry.q1 = int((kf/1000)%10);
  entry.q2 = int((kf/100)%10);
  entry.q3 = int((kf/10)%10);
  if (entry.twoJ!=1 && entry.twoJ!=3) return false;
  /*!
    Parity is not a case list either.  A baryon's intrinsic parity is
    (-1)^L, so it follows from n_L being even or odd and needs no table.

    S is the one thing the digits do not determine: a baryon has S = 1/2 or
    3/2, and both can couple to the same J for L > 0.  The smallest S
    consistent with |L-S| <= J <= L+S is taken, and a J no S can reach is
    refused loudly rather than silently mis-assigned.
  */
  int exr = int(kf/100000), exl = int((kf/10000)%10);
  entry.L    = exl;
  entry.P    = (exl%2) ? -1 : +1;
  entry.twoS = -1;
  for (int twoS=1;twoS<=3;twoS+=2) {
    if (abs(2*exl-twoS)<=entry.twoJ && entry.twoJ<=2*exl+twoS)
      { entry.twoS = twoS; break; }
  }
  if (entry.twoS<0) {
    msg_Error()<<METHOD<<": baryon "<<fl<<" (kf "<<kf<<") has L = "<<exl
               <<" and 2J = "<<entry.twoJ<<", which no S = 1/2 or 3/2 can\n"
               <<"   reach.  Not classified.  Either the code is not a "
               <<"baryon or this table needs a case it does not have.\n";
    return false;
  }
  (void)exr;   // radial excitation: carried by the multiplet name, not here
  return true;
}

/*!
  L, 2S and P from the n_L digit and 2J (MesonLS); the radial digit n_r
  does not enter.  C for self-conjugate mesons only.
*/
bool Multiplet_Table::ClassifyMeson(const long & kf,const bool & iso,
                                    Hadron_Entry & entry) const {
  entry.q1 = int((kf/100)%10);
  entry.q2 = int((kf/10)%10);
  if (entry.q1==0 || entry.q2==0) return false;
  //! the iso flag (9000xxx) marks the 0++ scalars, whatever digits follow it
  const int nL = IsSecondScalar(kf+(iso ? 9000000 : 0)) ? 0 : int((kf/10000)%10);
  if (!MesonLS(nL,entry.twoJ,iso,entry.L,entry.twoS,entry.P)) return false;
  if (entry.q1==entry.q2) entry.C = (((entry.L+entry.twoS/2)%2) ? -1 : 1);
  return true;
}
