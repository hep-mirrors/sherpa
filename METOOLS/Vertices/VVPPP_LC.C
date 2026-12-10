#include "METOOLS/Explicit/Lorentz_Calculator.H"
#include "METOOLS/Currents/C_Scalar.H"
#include "METOOLS/Currents/C_Vector.H"
#include "METOOLS/Explicit/Vertex.H"
#include "MODEL/Main/Single_Vertex.H"
#include "ATOOLS/Phys/Spinor.H"

using namespace ATOOLS;

namespace METOOLS {

  /*!
    gamma gamma pi+ pi- pi0 seagull of the VPPP contact current, required by
    gauge invariance for a photon radiated off the charged pions:

      S^{mu,nu} = eps^{mu,nu,rh,si} (k_mu - k_nu)_rh p_{0,si},

    k_mu, k_nu the momenta of the photon legs carrying mu, nu and p_0 the pi0
    momentum, all outgoing from the vertex.  Legs as declared in
    LowEnergy_Model: 0, 1 photons; 2 pi+; 3 pi-; 4 pi0.
  */
  template <typename SType>
  class VVPPP_Calculator: public Lorentz_Calculator {
  public:

    typedef std::complex<SType> SComplex;
    typedef CVec4<SType>   CVec4Type;
    typedef CScalar<SType> CScalarType;

    VVPPP_Calculator(const Vertex_Key &key):
      Lorentz_Calculator(key) {}

    std::string Label() const { return "VVPPP"; }

  private:

    static inline unsigned int I0() { return 0; }
    static inline unsigned int I1() { return Spinor<SType>::R1(); }
    static inline unsigned int I2() { return Spinor<SType>::R2(); }
    static inline unsigned int I3() { return Spinor<SType>::R3(); }

    template <class A, class B, class C>
    static SComplex Minor(const A &r0,const B &r1,const C &r2,
			  const unsigned int &c0,const unsigned int &c1,
			  const unsigned int &c2) {
      return ( r0[c0]*(r1[c1]*r2[c2]-r1[c2]*r2[c1])
	      -r0[c1]*(r1[c0]*r2[c2]-r1[c2]*r2[c0])
	      +r0[c2]*(r1[c0]*r2[c1]-r1[c1]*r2[c0]) );
    }

    // eps^{mu,al,be,ga} a_al b_be c_ga, as VPPP_LC.C
    template <class A, class B, class C>
    static CVec4Type EpsVec(const A &a,const B &b,const C &c) {
      CVec4Type j;
      j[I0()] =  Minor(a,b,c,I1(),I2(),I3());
      j[I1()] =  Minor(a,b,c,I0(),I2(),I3());
      j[I2()] = -Minor(a,b,c,I0(),I1(),I3());
      j[I3()] =  Minor(a,b,c,I0(),I1(),I2());
      return j;
    }

    // eps_{mu,al,be,ga} v^mu a^al b^be c^ga, as VPPP_LC.C
    template <class V, class A, class B, class C>
    static SComplex Eps4(const V &v,const A &a,const B &b,const C &c) {
      return ( v[I0()]*Minor(a,b,c,I1(),I2(),I3())
	      -v[I1()]*Minor(a,b,c,I0(),I2(),I3())
	      +v[I2()]*Minor(a,b,c,I0(),I1(),I3())
	      -v[I3()]*Minor(a,b,c,I0(),I1(),I2()) );
    }

  public:

    CObject *Evaluate(const CObject_Vector &jj)
    {
      const std::vector<size_t> &id(p_v->V()->id);
      const size_t nl(5), out(id.back());
      if (out>=nl || jj.size()!=nl-1) return NULL;
      // jj[i] and p_v->J(i) belong to declared leg id[i]; momenta outgoing
      // from the vertex
      size_t slot[5];
      Vec4D p[5];
      for (size_t i(0);i<nl-1;++i) {
	slot[id[i]]=i;
	p[id[i]]=p_v->J(i)->P();
      }
      p[out]=-p_v->JC()->P();
      if (out<2) {
	const size_t o(1-out);
	const CVec4Type &a(*jj[slot[o]]->Get<CVec4Type>());
	SComplex sc(1.,0.);
	for (size_t l(2);l<nl;++l) sc*=(*jj[slot[l]]->Get<CScalarType>())[0];
	CVec4Type *j(CVec4Type::New(EpsVec(a,p[out]-p[o],p[4])*sc));
	j->SetS(jj[0]->S()|jj[1]->S()|jj[2]->S()|jj[3]->S());
	return j;
      }
      const CVec4Type &a0(*jj[slot[0]]->Get<CVec4Type>());
      const CVec4Type &a1(*jj[slot[1]]->Get<CVec4Type>());
      SComplex sc(1.,0.);
      for (size_t l(2);l<nl;++l)
	if (l!=out) sc*=(*jj[slot[l]]->Get<CScalarType>())[0];
      CScalarType *j(CScalarType::New(Eps4(a0,a1,p[0]-p[1],p[4])*sc));
      j->SetS(jj[0]->S()|jj[1]->S()|jj[2]->S()|jj[3]->S());
      return j;
    }

  };// end of class VVPPP_Calculator

  template class VVPPP_Calculator<double>;

}// end of namespace METOOLS

using namespace METOOLS;

DECLARE_GETTER(VVPPP_Calculator<double>,"DVVPPP",
	       Lorentz_Calculator,Vertex_Key);
Lorentz_Calculator *ATOOLS::Getter
<Lorentz_Calculator,Vertex_Key,VVPPP_Calculator<double> >::
operator()(const Vertex_Key &key) const
{ return new VVPPP_Calculator<double>(key); }

void ATOOLS::Getter<Lorentz_Calculator,Vertex_Key,
		    VVPPP_Calculator<double> >::
PrintInfo(std::ostream &str,const size_t width) const
{ str<<"gamma gamma pi pi pi seagull of the contact current"; }
