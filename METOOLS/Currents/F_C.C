#include "METOOLS/Explicit/Current.H"
#include "METOOLS/Currents/C_Spinor.H"
/*!
  @file F_C.C
  @brief Implements the class CF.
*/

namespace METOOLS {

  template <typename SType>
  class CF: public Current,
	    public Current_Contractor<SType> {
  public:

    typedef std::complex<SType>   SComplex;
    typedef std::vector<SComplex> SComplex_Vector;

    typedef CSpinor<SType> CSpinorType;
    typedef std::vector<CSpinorType*> CSpinorType_Vector;

  protected:

    /// @name (Squared) mass of the propagator
    /// @{
    SComplex m_cmass2, m_cmass;
    /// @}

    /// @brief returns the label for the graph output
    std::string CLabel() const;

  public:

    /// @brief constructor using Current_Key key
    CF(const Current_Key &key);

      /// @brief constructs current
    void ConstructJ(const ATOOLS::Vec4D &p,const int ch,
		    const int cr,const int ca,const int mode);

    /// @brief sets the gauge vector
    void SetGauge(const ATOOLS::Vec4D &k);

    /// @brief adds the propagator to the current
    void AddPropagator();

    /// @brief contracts a current
    void SContract
    (const Current &c,const Int_Vector &pols,
     SComplex_Vector &ress,const size_t &offset) const;

    /// @brief formats the current into a string
    std::string Format(const CObject *c) const;

    /// @brief returns the current type
    char Type() const;

  };// end of class CF
  /*!
    @class CF
    @brief This class represents a fermion current.

    @fn std::string CF::CLabel() const
    This function creates a Latex representation of the current
    for the graph output.

    @fn void CF::ConstructJ(const ATOOLS::Vec4D &p,const int ch,
        const int cr,const int ca,const int mode)
    This function constructs this current from the current's
    @param p momentum
    @param ch helicity index
    @param cr colour index
    @param ca anticolour index
    @param mode build mode for Majoranas

    @fn void CF::SetGauge(const ATOOLS::Vec4D &k)
    This function sets the gauge vector.
    @param k the gauge vector

    @fn void CF::AddPropagator()
    This function adds a propagator to the current.

    @fn void CF::SContract(const Current &c,const Int_Vector &pols,
        SComplex_Vector &ress,const size_t &offset) const
    This function contracts the current with
    @param c the Current
    @param pols vector of polarisation indices (not used)
    @param ress will be filled with result of contraction
    @param offset offset=(0,1,2) for subtraction currents

    @fn std::string CF::Format(const CObject *c) const
    This function formats the passed CObject into a string.
    @param c CObject to be formatted

    @fn char CF::Type() const;
    This function returns the type of this current, 'F'.
  */

}// end of namespace METOOLS

#include "METOOLS/Explicit/Vertex.H"
#include "METOOLS/Explicit/Color_Calculator.H"
#include "METOOLS/Explicit/Dipole_Kinematics.H"
#include "METOOLS/Explicit/Dipole_Color.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/STL_Tools.H"
#include "ATOOLS/Org/MyStrStream.H"

#define M_I SComplex(0.0,1.0)

using namespace METOOLS;
using namespace ATOOLS;

template <typename SType>
CF<SType>::CF(const Current_Key &key): 
  Current(key),
  m_cmass2(Complex(sqr(this->m_mass),-this->m_mass*this->m_width)), 
  m_cmass(sqrt(m_cmass2))
{
  if (key.m_n==1 && key.p_model->ScalarNumber("WidthScheme")!=1) 
    m_cmass=sqrt(m_cmass2=Complex(sqr(this->m_mass),0.0));
}

template <typename SType>
void CF<SType>::ConstructJ(const ATOOLS::Vec4D &p,const int ch,
			   const int cr,const int ca,const int mode)
{
  this->m_p=p;
  this->ResetJ();
  bool anti(this->m_fl.IsAnti());
  if (this->m_fl.Majorana()) anti=(mode&1)?this->m_dir<0:this->m_dir>0;
  if (ch>=0) {
    CSpinorType j(anti^(this->m_dir>0)?
		  CSpinorType(this->m_fl.Majorana()?-2:-1,-this->m_dir,
			      this->m_fl.Majorana()?(mode?1:-1):1,
			      p,cr,ca,0,0,sqr(this->m_mass),
			      this->m_fl.MassSign()):
		  CSpinorType(this->m_fl.Majorana()?2:1,this->m_dir,
			      this->m_fl.Majorana()?(mode?-1:1):1,
			      p,cr,ca,0,0,sqr(this->m_mass),
			      this->m_fl.MassSign()));
    j.SetH(anti^(this->m_dir>0)?1:0);
#ifdef DEBUG__BG
    msg_Debugging()<<METHOD<<"(): "<<(this->m_dir>0?'I':'O')<<"+ "<<this->m_id
		   <<" "<<j<<" "<<(this->m_dir>0?this->m_fl.Bar():this->m_fl)
		   <<", m = "<<m_cmass<<" ("<<p.Mass()<<")\n";
#endif
    CSpinorType *c(CSpinorType::New(j));
    AddJ(c);
    if (p_sub) static_cast<Dipole_Color*>
      (p_sub->In().front()->Color().front())->AddJJK(c);
  }
  if (ch<=0) {
    CSpinorType j(anti^(this->m_dir>0)?
		  CSpinorType(this->m_fl.Majorana()?-2:-1,-this->m_dir,
			      this->m_fl.Majorana()?(mode?-1:1):-1,
			      p,cr,ca,0,0,sqr(this->m_mass),
			      this->m_fl.MassSign()):
		  CSpinorType(this->m_fl.Majorana()?2:1,this->m_dir,
			      this->m_fl.Majorana()?(mode?1:-1):-1,
			      p,cr,ca,0,0,sqr(this->m_mass),
		              this->m_fl.MassSign()));
    j.SetH(anti^(this->m_dir>0)?0:1);
#ifdef DEBUG__BG
    msg_Debugging()<<METHOD<<"(): "<<(this->m_dir>0?'I':'O')<<"- "<<this->m_id
		   <<" "<<j<<" "<<(this->m_dir>0?this->m_fl.Bar():this->m_fl)
		   <<", m = "<<m_cmass<<" ("<<p.Mass()<<")\n";
#endif
    CSpinorType *c(CSpinorType::New(j));
    AddJ(c);
    if (p_sub) static_cast<Dipole_Color*>
      (p_sub->In().front()->Color().front())->AddJJK(c);
  }
#ifdef DEBUG__BG
  if (p_sub) Print();
#endif
}

template <typename SType>
void CF<SType>::SetGauge(const ATOOLS::Vec4D &k)
{
}

template <typename SType>
void CF<SType>::AddPropagator()
{
  const CSpinorType hs;
  // add propagator for off-shell leg
  SComplex prop(M_I/(SType(this->m_p.Abs2())-m_cmass2));
  if (this->m_osd) prop=SComplex(M_I);
  SComplex pp(Spinor<SType>::PPlus(this->m_p));
  SComplex pm(Spinor<SType>::PMinus(this->m_p));
  SComplex pt(Spinor<SType>::PT(this->m_p));
  SComplex ptc(Spinor<SType>::PTC(this->m_p));
#ifdef DEBUG__BG
  msg_Debugging()<<"propagator: "<<prop
		 <<" <- p^2 = "<<this->m_p.Abs2()<<", m = "<<m_cmass<<"\n";
  msg_Debugging()<<"pp = "<<pp<<", pm = "<<pm<<", pt = "<<pt<<"\n";
#endif
  for (size_t i(0);i<m_j.size();++i) {
  CSpinorType_Vector *j(m_j[i].template Get<CSpinorType>());
  for (typename CSpinorType_Vector::iterator 
	 jit(j->begin());jit!=j->end();++jit) {
    CSpinorType j((*jit)->R(),(*jit)->B(),(**jit)(0),(**jit)(1),
		  (*jit)->H(),(*jit)->S(),
		  ((*jit)->On()&1)<<1|((*jit)->On()&2)>>1);
    if ((*jit)->B()>0) {// S(-p)
      j[0]=-pm*(**jit)[2]+ptc*(**jit)[3];
      j[1]=pt*(**jit)[2]-pp*(**jit)[3];
      j[2]=-pp*(**jit)[0]-ptc*(**jit)[1];
      j[3]=-pt*(**jit)[0]-pm*(**jit)[1];
    }
    else {// S(p)
      j[0]=(**jit)[2]*pp+(**jit)[3]*pt;
      j[1]=(**jit)[2]*ptc+(**jit)[3]*pm;
      j[2]=(**jit)[0]*pm-(**jit)[1]*pt;
      j[3]=-(**jit)[0]*ptc+(**jit)[1]*pp;
    }
    if (m_fl.MassSign()>=0)
      **jit=(this->m_msv?j+**jit*m_cmass:j)*prop;
    else **jit=(this->m_msv?j-**jit*m_cmass:j)*prop;
  }
  }
}

template <typename SType> void CF<SType>::SContract
    (const Current &c,const Int_Vector &pols,
 SComplex_Vector &ress,const size_t &offset) const
{
#ifdef DEBUG__BG
  msg_Debugging()<<METHOD<<"(): {\n";
  msg_Indent();
#endif
  double phase(0.0);
  const std::vector<size_t> *pm(NULL);
  if (p_sub) {
    Vertex *v(p_sub->Sub()->In().front());
    if (v->Info()->Mode()==1) {
      phase=v->Kin()->Phase(offset==1?0:1);
      pm=&v->Kin()->PM();
    }
  }
  if (c.Type()!='F') THROW(fatal_error,"Invalid current type.");
  size_t i(0);
  for (typename CObject_Matrix::const_iterator 
	 ajit1(m_j.begin());ajit1!=m_j.end();++ajit1) {	
    const CSpinorType_Vector *j(ajit1->Get<CSpinorType>());
    for (typename CObject_Matrix::const_iterator 
	   ajit2(c.J().begin());ajit2!=c.J().end();++ajit2,++i) {
      // if (!pols[i]) continue;
      const CSpinorType_Vector *cj(ajit2->Get<CSpinorType>());
      for (typename CSpinorType_Vector::const_iterator 
	     jit2(cj->begin());jit2!=cj->end();++jit2) 
	for (typename CSpinorType_Vector::const_iterator 
	       jit1(j->begin());jit1!=j->end();++jit1)
	  if ((**jit1)(0)==(**jit2)(1) && (**jit1)(1)==(**jit2)(0) &&
	      (*jit1)->S()==offset && (*jit2)->S()==offset) {
#ifdef DEBUG__BG
	    msg_Debugging()<<"Add ("<<m_hm[i]<<")"
		       <<**jit1***jit2<<" ["<<offset<<"]\n";
#endif
	    ress[m_hm[i]]+=**jit1***jit2;
	    if (offset && pm) {
#ifdef DEBUG__BG
	      msg_Debugging()<<"Add ("<<(*pm)[m_hm[i]]<<")"
			     <<**jit1***jit2*SType(phase)<<" ["
			     <<offset<<"] ( phase = "<<phase<<" )\n";
#endif
	      ress[(*pm)[m_hm[i]]]+=**jit1***jit2*SType(phase);
	    }
	  }
    }
  }
#ifdef DEBUG__BG
  msg_Debugging()<<"}\n";
#endif
}

template <typename SType>
std::string CF<SType>::Format(const CObject *c) const
{
  return ToString(*(CSpinorType*)c,6);
}

template <typename SType>
char CF<SType>::Type() const
{
  return 'F';
}

template <typename SType>
std::string CF<SType>::CLabel() const
{
  return "fermion,label.side=right,label=$"+
    (this->m_out.empty()?this->m_fl.Bar():this->m_fl).TexName()+"$";
}

DECLARE_GETTER(CF<double>,"DF",Current,Current_Key);

Current *ATOOLS::Getter<Current,Current_Key,CF<double> >::
operator()(const Current_Key &key) const
{
  if (key.m_fl.IsFermion()) return new CF<double>(key);
  return NULL;
}

void ATOOLS::Getter<Current,Current_Key,CF<double> >::
PrintInfo(std::ostream &str,const size_t width) const
{
  str<<"fermion current (double)";
}

#include "METOOLS/Currents/YFS_Stable_Current.H"

namespace METOOLS {

  /*!
    The fermion current of the YFS processes (YFS_Stable_Current.H): spinors
    from the projected double-double momentum, the propagator from the
    double-double p^2, a shifted line at (p + d), and with an invariant
    table the stable p^2 of YFS_Stable_Current::StableLine.
  */
  template <typename SType>
  class CF_YFS: public CF<SType>, public YFS_Stable_Current {
  public:
    typedef typename CF<SType>::SComplex SComplex;
    typedef typename CF<SType>::CSpinorType CSpinorType;
    typedef typename CF<SType>::CSpinorType_Vector CSpinorType_Vector;

    CF_YFS(const Current_Key &key):
      CF<SType>(key), YFS_Stable_Current(key.m_fl.Mass()) {}

    void SumMomenta() override
    { SumWideMomenta(this->m_in.front()->J(),this->m_p); }

    void ConstructJ(const ATOOLS::Vec4D &p,const int ch,
                    const int cr,const int ca,const int mode) override
    {
      this->m_p=p;
      SetExternal(p,this->m_mass);
      this->ResetJ();
      const ATOOLS::Vec4<SType> pw((SType)m_ph[0],(SType)m_ph[1],
                                   (SType)m_ph[2],(SType)m_ph[3]);
      bool anti(this->m_fl.IsAnti());
      if (this->m_fl.Majorana()) anti=(mode&1)?this->m_dir<0:this->m_dir>0;
      if (ch>=0) {
        CSpinorType j(anti^(this->m_dir>0)?
                      CSpinorType(this->m_fl.Majorana()?-2:-1,-this->m_dir,
                                  this->m_fl.Majorana()?(mode?1:-1):1,
                                  pw,cr,ca,0,0,sqr(this->m_mass),
                                  this->m_fl.MassSign()):
                      CSpinorType(this->m_fl.Majorana()?2:1,this->m_dir,
                                  this->m_fl.Majorana()?(mode?-1:1):1,
                                  pw,cr,ca,0,0,sqr(this->m_mass),
                                  this->m_fl.MassSign()));
        j.SetH(anti^(this->m_dir>0)?1:0);
        CSpinorType *c(CSpinorType::New(j));
        this->AddJ(c);
        if (this->p_sub) static_cast<Dipole_Color*>
          (this->p_sub->In().front()->Color().front())->AddJJK(c);
      }
      if (ch<=0) {
        CSpinorType j(anti^(this->m_dir>0)?
                      CSpinorType(this->m_fl.Majorana()?-2:-1,-this->m_dir,
                                  this->m_fl.Majorana()?(mode?-1:1):-1,
                                  pw,cr,ca,0,0,sqr(this->m_mass),
                                  this->m_fl.MassSign()):
                      CSpinorType(this->m_fl.Majorana()?2:1,this->m_dir,
                                  this->m_fl.Majorana()?(mode?1:-1):-1,
                                  pw,cr,ca,0,0,sqr(this->m_mass),
                                  this->m_fl.MassSign()));
        j.SetH(anti^(this->m_dir>0)?0:1);
        CSpinorType *c(CSpinorType::New(j));
        this->AddJ(c);
        if (this->p_sub) static_cast<Dipole_Color*>
          (this->p_sub->In().front()->Color().front())->AddJJK(c);
      }
    }

    void AddPropagator() override
    {
      typedef ATOOLS::DDouble DD;
      const size_t r1(Spinor<SType>::R1()), r2(Spinor<SType>::R2()),
                   r3(Spinor<SType>::R3());
      DD p2(m_p2);
      ATOOLS::Vec4<DD> ph(m_ph);
      bool sh(m_haveshift);
      DD sp2; ATOOLS::Vec4<DD> sph; bool shifted(false);
      if (StableLine(*this,sp2,sph,shifted)) {
        if (shifted) {
          // the small light-cone component from p+ p- = p^2 + pT^2
          DD pp(sph[0]+sph[r3]), pm(sph[0]-sph[r3]);
          const DD pt2(sph[r1]*sph[r1]+sph[r2]*sph[r2]);
          if (abs(pp)>abs(pm)) { if (pp!=DD(0.0)) pm=(sp2+pt2)/pp; }
          else                 { if (pm!=DD(0.0)) pp=(sp2+pt2)/pm; }
          DD c[4]={sph[0],sph[1],sph[2],sph[3]};
          c[0]=DD(0.5)*(pp+pm); c[r3]=DD(0.5)*(pp-pm);
          sph=ATOOLS::Vec4<DD>(c[0],c[1],c[2],c[3]);
        }
        p2=sp2; ph=sph; sh=false;
      }
      // with a shift the whole momentum of the line is (p + d), numerator
      // and pole alike
      const ATOOLS::Vec4D ps(this->m_p+m_pshift);
      SComplex prop(M_I/((sh?SComplex(SType(ps.Abs2())):SComplex(SType(p2)))
                         -this->m_cmass2));
      if (this->m_osd) prop=SComplex(M_I);
      // a vetoed line (Process_Base::VetoEntry), as in the vector and scalar currents
      if (m_propveto) prop=SComplex(SType(0.0));
      const DD hpp(sh?DD(ps[0]+ps[r3]):ph[0]+ph[r3]);
      const DD hpm(sh?DD(ps[0]-ps[r3]):ph[0]-ph[r3]);
      // braces, not parens: SComplex pp(SType(x)) parses as a function declaration
      const SType tr1(sh?SType(ps[r1]):SType(ph[r1]));
      const SType tr2(sh?SType(ps[r2]):SType(ph[r2]));
      SComplex pp{SType(hpp)}, pm{SType(hpm)};
      SComplex pt{tr1,tr2}, ptc{tr1,-tr2};
      for (size_t i(0);i<this->m_j.size();++i) {
        CSpinorType_Vector *j(this->m_j[i].template Get<CSpinorType>());
        for (typename CSpinorType_Vector::iterator
               jit(j->begin());jit!=j->end();++jit) {
          CSpinorType j((*jit)->R(),(*jit)->B(),(**jit)(0),(**jit)(1),
                        (*jit)->H(),(*jit)->S(),
                        ((*jit)->On()&1)<<1|((*jit)->On()&2)>>1);
          if ((*jit)->B()>0) {// S(-p)
            j[0]=-pm*(**jit)[2]+ptc*(**jit)[3];
            j[1]=pt*(**jit)[2]-pp*(**jit)[3];
            j[2]=-pp*(**jit)[0]-ptc*(**jit)[1];
            j[3]=-pt*(**jit)[0]-pm*(**jit)[1];
          }
          else {// S(p)
            j[0]=(**jit)[2]*pp+(**jit)[3]*pt;
            j[1]=(**jit)[2]*ptc+(**jit)[3]*pm;
            j[2]=(**jit)[0]*pm-(**jit)[1]*pt;
            j[3]=-(**jit)[0]*ptc+(**jit)[1]*pp;
          }
          if (this->m_fl.MassSign()>=0)
            **jit=(this->m_msv?j+**jit*this->m_cmass:j)*prop;
          else **jit=(this->m_msv?j-**jit*this->m_cmass:j)*prop;
        }
      }
    }
  };// end of class CF_YFS

}// end of namespace METOOLS

DECLARE_GETTER(CF_YFS<double>,"YF",Current,Current_Key);

Current *ATOOLS::Getter<Current,Current_Key,CF_YFS<double> >::
operator()(const Current_Key &key) const
{
  if (key.m_fl.IsFermion()) return new CF_YFS<double>(key);
  return NULL;
}

void ATOOLS::Getter<Current,Current_Key,CF_YFS<double> >::
PrintInfo(std::ostream &str,const size_t width) const
{
  str<<"fermion current, YFS (double)";
}
