#include "PHASIC++/Process/KP_Terms.H"

#include "PHASIC++/Main/Process_Integrator.H"
#include "PDF/Main/ISR_Handler.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Scoped_Settings.H"

using namespace PHASIC;
using namespace ATOOLS;

KP_Terms::KP_Terms(Process_Base *const proc,const sbt::subtype st,
                   const std::vector<size_t>& partonlist):
  m_stype(st), m_itype(cs_itype::K|cs_itype::P),
  m_kcontrib(cs_kcontrib::Kb|cs_kcontrib::KFS|cs_kcontrib::t|cs_kcontrib::Kt|cs_kcontrib::Keps),
  m_subtype(subscheme::CS),
  p_proc(proc), p_nlomc(NULL), p_kernel(NULL),
  p_cpl(NULL), m_flavs(p_proc->Flavours()),
  m_massive(true), m_cemode(false), m_cpldef(0.), m_NC(3.),
  m_photonsplittingonly(false), m_beam{0, 1},
  m_epsa(0.), m_epsb(0.), m_epsdefa(0.), m_epsdefb(0.),
  m_Vsubmode(1), m_facscheme(facscheme::MSbar),
  m_sa(false), m_sb(false),
  m_typea(m_flavs[0].IntSpin()), m_typeb(m_flavs[1].IntSpin()),
  m_plist(partonlist)
{
  DEBUG_FUNC("");
  RegisterDefaults();
  Settings& s = Settings::GetMainSettings();
  Scoped_Settings kpsettings{ s["KP"] };

  m_subtype = s["DIPOLES"]["SCHEME"].Get<subscheme::code>();

  const size_t nf(Flavour(kf_quark).Size()/2);
  const auto nfgs
    = s["DIPOLES"]["NF_GSPLIT"].GetScalarWithOtherDefault<int>(nf);

  if (nfgs<nf) THROW(fatal_error,"Number of flavours in g->qq splitting ("
                                 +ToString(nfgs)
                                 +") smaller than number of light flavours ("
                                 +ToString(nf)+").");
  const size_t nmf(nfgs-nf);
  p_kernel=new Massive_Kernels(st,nf,nmf);
  p_kernel->SetSubType(m_subtype);

  m_kcontrib=ToType<cs_kcontrib::type>(
      kpsettings["KCONTRIB"].Get<std::string>());
  msg_Tracking()<<"Set K-Term contribution to "<<m_kcontrib<<" .\n";

  m_cemode = kpsettings["CHECK_ENERGY"].Get<bool>();
  msg_Tracking()<<"Set KP-term energy check mode "<<m_cemode<<" .\n";
  m_negativepdf = kpsettings["ACCEPT_NEGATIVE_PDF"].Get<bool>();
  msg_Tracking()<<"Set KP-term accepts negative PDF "<<m_negativepdf<<" .\n";

  m_facscheme = FactorisationScheme();
  if (m_facscheme==facscheme::DIS)
    THROW(not_implemented,"DIS factorisation scheme not implemented yet.");
  if (m_facscheme==facscheme::Delta)
    msg_Info() << "Delta factorisation scheme for PDFe not implemented yet, will return zero.\n";
  msg_Tracking()<<"Set KP-term factorisation scheme to "<<m_facscheme<<".\n";

  m_NC = s["N_COLOR"].Get<double>();
  if (m_NC!=3.) msg_Out()<<"Set N_color="<<m_NC<<"."<<std::endl;
  p_kernel->SetNC(m_NC);
  SetColourFactors();

  double dalpha(s["DIPOLES"]["ALPHA"].Get<double>());
  double dalpha_ff(s["DIPOLES"]["ALPHA_FF"].Get<double>());
  double dalpha_fi(s["DIPOLES"]["ALPHA_FI"].Get<double>());
  double dalpha_if(s["DIPOLES"]["ALPHA_IF"].Get<double>());
  double dalpha_ii(s["DIPOLES"]["ALPHA_II"].Get<double>());
  const double kappa = s["DIPOLES"]["KAPPA"].Get<double>();
  msg_Tracking()<<"Set FF dipole alpha="<<dalpha_ff<<" . "<<std::endl;
  msg_Tracking()<<"Set FI dipole alpha="<<dalpha_fi<<" . "<<std::endl;
  msg_Tracking()<<"Set IF dipole alpha="<<dalpha_if<<" . "<<std::endl;
  msg_Tracking()<<"Set II dipole alpha="<<dalpha_ii<<" . "<<std::endl;
  msg_Tracking()<<"Set dipole kappa="<<kappa<<" . "<<std::endl;
  SetAlpha(dalpha_ff,dalpha_fi,dalpha_if,dalpha_ii);
  SetKappa(kappa);

  double eps(s["KP"]["EPSILON_KP_X_RANGE"].Get<double>());
  m_epsdefa = s["KP"]["EPSILON_KP_X_RANGE_1"].Get<double>();
  m_epsdefb = s["KP"]["EPSILON_KP_X_RANGE_2"].Get<double>();
  if (eps>0. && m_epsdefa==0.) m_epsdefa=eps;
  if (eps>0. && m_epsdefb==0.) m_epsdefb=eps;
  msg_Tracking()<<METHOD<<"(): Set epsilon_1 = "<<m_epsdefa
	                <<", epsilon_2 = "<<m_epsdefb<<std::endl;

  m_Vsubmode = s["DIPOLES"]["V_SUBTRACTION_MODE"].Get<int>();
  msg_Tracking()<<"Use "<<(m_Vsubmode?"fermionic":"scalar")
                <<" V->VP subtraction term."<<std::endl;
  if (!(m_Vsubmode==0 || m_Vsubmode==1)) THROW(fatal_error,"Unknown mode.");
  p_kernel->SetVSubtractionMode(m_Vsubmode);

  int collVFF = s["DIPOLES"]["COLLINEAR_VFF_SPLITTINGS"].Get<int>();
  if (!s["DIPOLES"]["COLLINEAR_VFF_SPLITTINGS"].IsSetExplicitly()
      && m_stype == sbt::qed) {
    collVFF = 0;  // overwrite default for QED splittings
  }
  msg_Tracking()<<"Switch collinear VFF splittings "<<(collVFF?"on":"off")
                <<"."<<std::endl;
  p_kernel->SetCollinearVFFSplitting(collVFF);

  SetMassive();
  m_sa=((m_stype==sbt::qcd && m_flavs[0].Strong()) ||
        (m_stype==sbt::qed && (m_flavs[0].Charge() || m_flavs[0].IsPhoton())));
  m_sb=((m_stype==sbt::qcd && m_flavs[1].Strong()) ||
        (m_stype==sbt::qed && (m_flavs[1].Charge() || m_flavs[1].IsPhoton())));

  for (int i=0;i<8;i++) m_kpca[i]=0.;
  for (int i=0;i<8;i++) m_kpcb[i]=0.;
  for (int i=0;i<8;i++) m_kpcta[i]=0.;
  for (int i=0;i<8;i++) m_kpctb[i]=0.;
}

KP_Terms::~KP_Terms()
{
  if (p_kernel) { delete p_kernel; p_kernel=NULL; }
}

void KP_Terms::RegisterDefaults() const
{
  Scoped_Settings s{ Settings::GetMainSettings()["KP"] };
  s["KCONTRIB"].SetDefault("BSGTE");
  s["CHECK_ENERGY"].SetDefault(false);
  s["ACCEPT_NEGATIVE_PDF"].SetDefault(true);
  s["EPSILON_KP_X_RANGE"].SetDefault(0.);
  s["EPSILON_KP_X_RANGE_1"].SetDefault(0.);
  s["EPSILON_KP_X_RANGE_2"].SetDefault(0.);
}

void KP_Terms::SetColourFactors()
{
  DEBUG_FUNC(m_stype);
  std::vector<double> cpls(m_flavs.size(),0.);
  for (size_t i(0);i<m_flavs.size();++i) {
    if (m_stype==sbt::qcd) {
      if      (abs(m_flavs[i].StrongCharge())==0) cpls[i]=0.;
      else if (abs(m_flavs[i].StrongCharge())==3) cpls[i]=p_kernel->CF();
      else if (abs(m_flavs[i].StrongCharge())==8) cpls[i]=p_kernel->CA();
      else THROW(fatal_error,"Unknown colour charge.");
    }
    else if (m_stype==sbt::qed) {
      if      (m_flavs[i].Charge())   cpls[i]=sqr(m_flavs[i].Charge());
      else if (m_flavs[i].IsPhoton()) cpls[i]=1.;
      else                            cpls[i]=0.;
    }
    msg_Debugging()<<m_flavs[i]<<": "<<cpls[i]<<std::endl;
  }
  p_kernel->SetCpls(cpls);
}

void KP_Terms::SetNLOMC(PDF::NLOMC_Base *const nlomc)
{
  p_nlomc=nlomc;
  m_subtype=p_nlomc->SubtractionType();
  p_kernel->SetSubType(m_subtype);
  if (m_subtype==subscheme::Dire) p_kernel->SetKappa(1.0);
}

void KP_Terms::SetMassive()
{
  // determine whether massive,
  // count number of FS gluons/photons that can split into massive partons
  size_t fsgluons(0);
  for (size_t i=p_proc->NIn();i<m_flavs.size();i++) {
    if (m_flavs[i].IsMassive() &&
        ((m_stype==sbt::qcd && m_flavs[i].Strong()) ||
         (m_stype==sbt::qed && m_flavs[i].Charge()))) m_massive=true;
    if ((m_stype==sbt::qcd && m_flavs[i].IsGluon() ) ||
        (m_stype==sbt::qed && m_flavs[i].IsPhoton())) fsgluons++;
  }
  if (p_kernel->Nmf()>0) m_massive=true;

  m_xpa.resize(p_kernel->Nmf()*fsgluons);
  m_xpb.resize(p_kernel->Nmf()*fsgluons);
  m_xpta.resize(p_kernel->Nmf()*fsgluons);
  m_xptb.resize(p_kernel->Nmf()*fsgluons);
}

void KP_Terms::SetCoupling(const MODEL::Coupling_Map *cpls)
{
  std::string cplname("");
  if      (m_stype==sbt::qcd) cplname="Alpha_QCD";
  else if (m_stype==sbt::qed) cplname="Alpha_QED";
  else THROW(fatal_error,"Cannot set coupling for subtraction type"
                         +ToString(m_stype));

  if (cpls->find(cplname)!=cpls->end()) p_cpl=cpls->find(cplname)->second;
  else THROW(fatal_error,"Coupling not found");
  msg_Tracking()<<METHOD<<"(): "<<cplname<<" = "<<*p_cpl<<std::endl;
  m_cpldef = p_cpl->Default()/(2.*M_PI);
}

void KP_Terms::SetAlpha(const double &aff,const double &afi,
                        const double &aif,const double &aii)
{
  p_kernel->SetAlpha(aff,afi,aif,aii);
}

void KP_Terms::SetKappa(const double &kappa)
{
  p_kernel->SetKappa(kappa);
}

void KP_Terms::Calculate
(const Vec4D_Vector &mom,const std::vector<std::vector<double > > &dsij_,
 const double &x0_,const double &x1_,
 const double &eta0,const double &eta1,
 const double &etar0,const double &etar1)
{
  DEBUG_FUNC(m_itype<<": type(a)="<<m_typea<<", beam(a)="<<m_sa
                    <<", type(b)="<<m_typeb<<", beam(b)="<<m_sb);
  // mom is flavour-ordered, the bunches are not
  m_beam[0] = mom[0][3] > 0. ? 0 : 1;
  m_beam[1] = mom[1][3] < 0. ? 1 : 0;
  // pointlike mode: charge-correlated Born from the QCD Born dsij_[0][0]
  if (m_photonsplittingonly) {
    const double born(dsij_.size() && dsij_[0].size() ? dsij_[0][0] : 0.);
    for (size_t i(0);i<m_Q2ij.size();++i)
      for (size_t k(0);k<m_Q2ij.size();++k) m_dsijph[i][k]=born*m_Q2ij[i][k];
  }
  const std::vector<std::vector<double > > &dsij(m_photonsplittingonly?m_dsijph:dsij_);
  // photon bunch: f_{gamma/gamma}(y)=delta(1-y) pins the a<-photon splitting
  // to x=eta and removes the (1-eta) measure; Get() then uses fagx=1
  const bool colla(m_photonsplittingonly && m_sa
                   && rpa->gen.Bunch(m_beam[0]).IsPhoton());
  const bool collb(m_photonsplittingonly && m_sb
                   && rpa->gen.Bunch(m_beam[1]).IsPhoton());
  const double x0(colla?eta0:x0_), x1(collb?eta1:x1_);
  msg_Debugging()<<"x0="<<x0<<", x1="<<x1
                 <<", eta0="<<eta0<<", eta1="<<eta1
                 <<", etar0="<<etar0<<", etar1="<<etar1<<std::endl;
  // reset first, so that a rejected point does not leak the previous
  // point's coefficients into FillMEwgts
  for (int i=0;i<8;i++) m_kpca[i]=0.;
  for (int i=0;i<8;i++) m_kpcb[i]=0.;
  if (!m_sa && !m_sb) return;
  if ((m_sa && x0<eta0) || (m_sb && x1<eta1)) return;
  if (m_facscheme==facscheme::Delta) {
    msg_Debugging() << "Returning zero from electron KP terms\n";
    return;
  }
  double cpl(Coupling());
  msg_Debugging()<<"cpl="<<Coupling()<<std::endl;
  size_t pls=1;
  if (m_sa&&m_sb) pls++;
  double muf2(p_proc->ScaleSetter(1)->Scale(stp::fac,1));
  for (int i=0;i<8;i++) m_kpca[i]=0.;
  for (int i=0;i<8;i++) m_kpcb[i]=0.;
  msg_Debugging()<<"kernel->Cpl(0): "<<p_kernel->Cpl(0)
	         <<", dsij[0][0] = "<<dsij[0][0]<<std::endl;

  msg_Debugging()<<"parton list: "<<m_plist<<std::endl;

  // itype&K
  // K = as/2pi [ Ti^2*(Kbar+K_FS) - sum TiTa Kcal(i)
  //              - sum TaTk KbarM(k) + TaTb Ktilde ]
  // itype&P
  // P = as/2pi [ sum TaTk P(k)*log(muf2/xsak) + TaTb P*log(muf2/xsab) ]
  if (m_sa) {
    double w(colla?1.:1.-etar0);
    msg_Debugging()<<"w="<<w<<std::endl;
    if (m_itype&cs_itype::K) {
      if (m_kcontrib&cs_kcontrib::Kb) {
        // Kbar terms
        msg_Debugging()<<"sa: Kbar"<<std::endl;
        m_kpca[0]=-(w?w*p_kernel->Kb1(m_typea,x0):0.)
                  +p_kernel->Kb2(m_typea)
                  -p_kernel->Kb4(m_typea,eta0);
        m_kpca[1]=(w?w*(p_kernel->Kb1(m_typea,x0)
                        +p_kernel->Kb3(m_typea,x0)):0.);
        m_kpca[2]=-(w?w*p_kernel->Kb1(m_typea+2,x0):0.)
                  +p_kernel->Kb2(m_typea+2)
                  -p_kernel->Kb4(m_typea+2,eta0);
        m_kpca[3]=(w?w*(p_kernel->Kb1(m_typea+2,x0)
                        +p_kernel->Kb3(m_typea+2,x0)):0.);
      }
      if (m_kcontrib&cs_kcontrib::KFS) {
        // KFS terms (only in the DIS scheme; MSbar and DISgamma skip them)
        if (m_facscheme==facscheme::DIS) {
          msg_Debugging()<<"sa: KFS"<<std::endl;
          m_kpca[0]+=-(w?w*p_kernel->KFS1(m_typea,x0):0.)
                     +p_kernel->KFS2(m_typea)
                     -p_kernel->KFS4(m_typea,eta0);
          m_kpca[1]+=(w?w*(p_kernel->KFS1(m_typea,x0)
                           +p_kernel->KFS3(m_typea,x0)):0.);
          m_kpca[2]+=-(w?w*p_kernel->KFS1(m_typea+2,x0):0.)
                     +p_kernel->KFS2(m_typea+2)
                     -p_kernel->KFS4(m_typea+2,eta0);
          m_kpca[3]+=(w?w*(p_kernel->KFS1(m_typea+2,x0)
                           +p_kernel->KFS3(m_typea+2,x0)):0.);
        }
      }
      for (int i=0;i<4;i++) m_kpca[i]*=p_kernel->Cpl(0)*dsij[0][0];
      msg_Debugging()
          <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
          <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]<<std::endl;

      if (m_kcontrib&cs_kcontrib::t) {
        size_t xpcnt(0);
        // (1/(1-x)_+ + delta(1-x)) terms
        msg_Debugging()<<"sa: t"<<std::endl;
        for (size_t i=pls;i<m_plist.size();i++) {
          int spin=m_flavs[m_plist[i]].IntSpin();
          if (m_stype==sbt::qed && m_flavs[m_plist[i]].IsMassive() &&
              m_flavs[m_plist[i]].IsVector()) {
            if (m_Vsubmode==0) spin=0;
            else               spin=1;
          }
          double saj=dabs(2.*mom[m_plist[0]]*mom[m_plist[i]]);
          double muq2=saj;
          double sajx = saj/x0;
          double muq2x=sajx;
          if (spin!=2) muq2=sqr(m_flavs[m_plist[i]].Mass())/saj;
          if (spin!=2) muq2x=sqr(m_flavs[m_plist[i]].Mass())/sajx;
          m_kpca[0]+=dsij[0][i]*(-(w?w*p_kernel->t1(m_typea,spin,muq2,x0):0.)
                                 +p_kernel->t2(m_typea,spin,muq2)
                                 -p_kernel->t4(m_typea,spin,muq2,eta0));
          m_kpca[1]+=dsij[0][i]*(w?w*(p_kernel->t1(m_typea,spin,muq2x,x0)
                                      +p_kernel->t3(m_typea,spin,muq2x,x0)):0.);
          m_kpca[2]+=dsij[0][i]*(-(w?w*p_kernel->t1(m_typea+2,spin,muq2,x0):0.)
                                 +p_kernel->t2(m_typea+2,spin,muq2)
                                 -p_kernel->t4(m_typea+2,spin,muq2,eta0));
          m_kpca[3]+=dsij[0][i]*(w?w*(p_kernel->t1(m_typea+2,spin,muq2x,x0)
                                      +p_kernel->t3(m_typea+2,spin,muq2x,x0)):0.);
	  m_kpca[m_typea*2-2]+=dsij[0][i]*p_kernel->t2c
	    (m_typea,spin,sqr(m_flavs[m_plist[i]].Mass())/saj,saj);
	  if (spin!=2) {
	    m_kpca[1]-=dsij[0][i]*(w?w*p_kernel->Kbc3(m_typea,muq2x,x0):0.);
	    m_kpca[3]-=dsij[0][i]*(w?w*p_kernel->Kbc3(m_typea+2,muq2x,x0):0.);
	  }
          if (spin==2) {
            for (size_t j=0;j<p_kernel->Nmf();j++) {
              m_xpa[xpcnt].xp=1.-4.*sqr(p_kernel->FMass(j))/saj;
              if (m_xpa[xpcnt].xp>eta0) {
                m_kpca[0]+=dsij[0][i]*p_kernel->t6(m_typea,m_xpa[xpcnt].xp);
                m_kpca[1]+=dsij[0][i]*(w?w*p_kernel->t5(m_typea,x0,m_xpa[xpcnt].xp):0.);
                m_kpca[2]+=dsij[0][i]*p_kernel->t6(m_typea+2,m_xpa[xpcnt].xp);
                m_kpca[3]+=dsij[0][i]*(w?w*p_kernel->t5(m_typea+2,x0,m_xpa[xpcnt].xp):0.);

                m_xpa[xpcnt].kpc=dsij[0][i]*(-(w?w*p_kernel->t5(m_typea,x0,m_xpa[xpcnt].xp):0.)
                                             -p_kernel->t6(m_typea,m_xpa[xpcnt].xp)
                                             -p_kernel->t7(m_typea,eta0,m_xpa[xpcnt].xp));
              }
              xpcnt++;
            }
          }
        }
        msg_Debugging()
            <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
            <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]<<std::endl;
      }

      if (m_kcontrib&cs_kcontrib::Kt) {
        // Ktilde terms
        if (m_sb) {
          msg_Debugging()<<"sa: Ktilde"<<std::endl;
          m_kpca[0]-=dsij[0][1]*(-(w?w*p_kernel->Kt1(m_typea,x0):0.)
                                 +p_kernel->Kt2(m_typea)
                                 -p_kernel->Kt4(m_typea,eta0));
          m_kpca[1]-=dsij[0][1]*(w?w*(p_kernel->Kt1(m_typea,x0)
                                      +p_kernel->Kt3(m_typea,x0)):0.);
          m_kpca[2]-=dsij[0][1]*(-(w?w*p_kernel->Kt1(m_typea+2,x0):0.)
                                 +p_kernel->Kt2(m_typea+2)
                                 -p_kernel->Kt4(m_typea+2,eta0));
          m_kpca[3]-=dsij[0][1]*(w?w*(p_kernel->Kt1(m_typea+2,x0)
                                      +p_kernel->Kt3(m_typea+2,x0)):0.);
	  m_kpca[m_typeb*2-2]+=dsij[0][1]*p_kernel->t2c(m_typea,m_typeb,0.,0.);
        }
        msg_Debugging()
            <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
            <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]<<std::endl;
      }
    }

    if (m_itype&cs_itype::P) {
      // P terms
      msg_Debugging()<<"sa: P"<<std::endl;
      double asum=0.,fsum=0.;
      for (size_t i=1;i<m_plist.size();i++) {
        fsum+=dsij[0][i];
        asum+=dsij[0][i]*log(muf2/dabs(2.*mom[m_plist[0]]*mom[m_plist[i]]));
      }
      double p4(-(w?w*p_kernel->P1(m_typea,x0):0.)
                +p_kernel->P2(m_typea)
                -p_kernel->P4(m_typea,eta0));
      double p5(w?w*(p_kernel->P1(m_typea,x0)
                     +p_kernel->P3(m_typea,x0)):0.);
      double p6(-(w?w*p_kernel->P1(m_typea+2,x0):0.)
                +p_kernel->P2(m_typea+2)
                -p_kernel->P4(m_typea+2,eta0));
      double p7(w?w*(p_kernel->P1(m_typea+2,x0)
                     +p_kernel->P3(m_typea+2,x0)):0.);
      // TODO: fix muf2 dependence
      m_kpca[0]+=asum*p4;
      m_kpca[1]+=asum*p5;
      m_kpca[2]+=asum*p6;
      m_kpca[3]+=asum*p7;
      m_kpca[4]=fsum*p4;
      m_kpca[5]=fsum*p5;
      m_kpca[6]=fsum*p6;
      m_kpca[7]=fsum*p7;
      msg_Debugging()
          <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
          <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]<<std::endl;
    }
  }

  if (m_sb) {
    double w(collb?1.:1.-etar1);
    msg_Debugging()<<"w="<<w<<std::endl;
    if (m_itype&cs_itype::K) {
      if (m_kcontrib&cs_kcontrib::Kb) {
        // Kbar terms
        msg_Debugging()<<"sb: Kbar"<<std::endl;
        m_kpcb[0]=-(w?w*p_kernel->Kb1(m_typeb,x1):0.)
                  +p_kernel->Kb2(m_typeb)
                  -p_kernel->Kb4(m_typeb,eta1);
        m_kpcb[1]=(w?w*(p_kernel->Kb1(m_typeb,x1)
                        +p_kernel->Kb3(m_typeb,x1)):0.);
        m_kpcb[2]=-(w?w*p_kernel->Kb1(m_typeb+2,x1):0.)
                  +p_kernel->Kb2(m_typeb+2)
                  -p_kernel->Kb4(m_typeb+2,eta1);
        m_kpcb[3]=(w?w*(p_kernel->Kb1(m_typeb+2,x1)
                        +p_kernel->Kb3(m_typeb+2,x1)):0.);
      }
      if (m_kcontrib&cs_kcontrib::KFS) {
        // KFS terms (only in the DIS scheme; MSbar and DISgamma skip them)
        if (m_facscheme==facscheme::DIS) {
          msg_Debugging()<<"sb: KFS"<<std::endl;
          m_kpcb[0]+=-(w?w*p_kernel->KFS1(m_typeb,x1):0.)
                     +p_kernel->KFS2(m_typeb)
                     -p_kernel->KFS4(m_typeb,eta1);
          m_kpcb[1]+=(w?w*(p_kernel->KFS1(m_typeb,x1)
                           +p_kernel->KFS3(m_typeb,x1)):0.);
          m_kpcb[2]+=-(w?w*p_kernel->KFS1(m_typeb+2,x1):0.)
                     +p_kernel->KFS2(m_typeb+2)
                     -p_kernel->KFS4(m_typeb+2,eta1);
          m_kpcb[3]+=(w?w*(p_kernel->KFS1(m_typeb+2,x1)
                           +p_kernel->KFS3(m_typeb+2,x1)):0.);
        }
      }
      for (int i=0;i<4;i++) m_kpcb[i]*=p_kernel->Cpl(1)*dsij[0][0];
      msg_Debugging()
          <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
          <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]<<std::endl;

      if (m_kcontrib&cs_kcontrib::t) {
        size_t xpcnt(0);
        // (1/(1-x)_+ + delta(1-x)) terms
        msg_Debugging()<<"sb: t"<<std::endl;
        for (size_t i=pls;i<m_plist.size();i++) {
          int spin=m_flavs[m_plist[i]].IntSpin();
          if (m_stype==sbt::qed && m_flavs[m_plist[i]].IsMassive() &&
              m_flavs[m_plist[i]].IsVector()) {
            if (m_Vsubmode==0) spin=0;
            else               spin=1;
          }
          double saj=dabs(2.*mom[m_plist[pls-1]]*mom[m_plist[i]]);
          double muq2=saj;
          double sajx = saj/x1;
          double muq2x=sajx;
          if (spin!=2) muq2=sqr(m_flavs[m_plist[i]].Mass())/saj;// mu-tilde
          if (spin!=2) muq2x=sqr(m_flavs[m_plist[i]].Mass())/sajx;// mu
          m_kpcb[0]+=dsij[pls-1][i]*(-(w?w*p_kernel->t1(m_typeb,spin,muq2,x1):0.)
                                     +p_kernel->t2(m_typeb,spin,muq2)
                                     -p_kernel->t4(m_typeb,spin,muq2,eta1));
          m_kpcb[1]+=dsij[pls-1][i]*(w?w*(p_kernel->t1(m_typeb,spin,muq2x,x1)
                                          +p_kernel->t3(m_typeb,spin,muq2x,x1)):0.);
          m_kpcb[2]+=dsij[pls-1][i]*(-(w?w*p_kernel->t1(m_typeb+2,spin,muq2,x1):0.)
                                     +p_kernel->t2(m_typeb+2,spin,muq2)
                                     -p_kernel->t4(m_typeb+2,spin,muq2,eta1));
          m_kpcb[3]+=dsij[pls-1][i]*(w?w*(p_kernel->t1(m_typeb+2,spin,muq2x,x1)
                                          +p_kernel->t3(m_typeb+2,spin,muq2x,x1)):0.);
	  m_kpcb[m_typeb*2-2]+=dsij[pls-1][i]*p_kernel->t2c
	    (m_typeb,spin,sqr(m_flavs[m_plist[i]].Mass())/saj,saj);
	  if (spin!=2) {
	    m_kpcb[1]-=dsij[pls-1][i]*(w?w*p_kernel->Kbc3(m_typeb,muq2x,x1):0.);
	    m_kpcb[3]-=dsij[pls-1][i]*(w?w*p_kernel->Kbc3(m_typeb+2,muq2x,x1):0.);
	  }
          if (spin==2) {
            for (size_t j=0;j<p_kernel->Nmf();j++) {
              m_xpb[xpcnt].xp=1.-4.*sqr(p_kernel->FMass(j))/saj;
              if (m_xpb[xpcnt].xp>eta1) {
                m_kpcb[0]+=dsij[pls-1][i]*p_kernel->t6(m_typeb,m_xpb[xpcnt].xp);
                m_kpcb[1]+=dsij[pls-1][i]*(w?w*p_kernel->t5(m_typeb,x1,m_xpb[xpcnt].xp):0.);
                m_kpcb[2]+=dsij[pls-1][i]*p_kernel->t6(m_typeb+2,m_xpb[xpcnt].xp);
                m_kpcb[3]+=dsij[pls-1][i]*(w?w*p_kernel->t5(m_typeb+2,x1,m_xpb[xpcnt].xp):0.);

                m_xpb[xpcnt].kpc=dsij[pls-1][i]*(-(w?w*p_kernel->t5(m_typeb,x1,m_xpb[xpcnt].xp):0.)
                                                 -p_kernel->t6(m_typeb,m_xpb[xpcnt].xp)
                                                 -p_kernel->t7(m_typeb,eta1,m_xpb[xpcnt].xp));
              }
              xpcnt++;
            }
          }
        }
        msg_Debugging()
            <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
            <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]<<std::endl;
      }

      if (m_kcontrib&cs_kcontrib::Kt) {
        // Ktilde terms
        if (m_sa) {
          msg_Debugging()<<"sb: Ktilde"<<std::endl;
          m_kpcb[0]-=dsij[0][1]*(-(w?w*p_kernel->Kt1(m_typeb,x1):0.)
                                 +p_kernel->Kt2(m_typeb)
                                 -p_kernel->Kt4(m_typeb,eta1));
          m_kpcb[1]-=dsij[0][1]*(w?w*(p_kernel->Kt1(m_typeb,x1)
                                      +p_kernel->Kt3(m_typeb,x1)):0.);
          m_kpcb[2]-=dsij[0][1]*(-(w?w*p_kernel->Kt1(m_typeb+2,x1):0.)
                                 +p_kernel->Kt2(m_typeb+2)
                                 -p_kernel->Kt4(m_typeb+2,eta1));
          m_kpcb[3]-=dsij[0][1]*(w?w*(p_kernel->Kt1(m_typeb+2,x1)
                                      +p_kernel->Kt3(m_typeb+2,x1)):0.);
        }
        msg_Debugging()
            <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
            <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]<<std::endl;
      }
    }

    if (m_itype&cs_itype::P) {
      // P terms
      msg_Debugging()<<"sb: P"<<std::endl;
      double asum=0.,fsum=0.;
      for (size_t i=0;i<m_plist.size();i++) if (i!=pls-1) {
        fsum+=dsij[pls-1][i];
        asum+=dsij[pls-1][i]*log(muf2/dabs(2.*mom[m_plist[pls-1]]
                                             *mom[m_plist[i]]));
      }
      double p4(-(w?w*p_kernel->P1(m_typeb,x1):0.)
                +p_kernel->P2(m_typeb)
                -p_kernel->P4(m_typeb,eta1));
      double p5(w?w*(p_kernel->P1(m_typeb,x1)
                     +p_kernel->P3(m_typeb,x1)):0.);
      double p6(-(w?w*p_kernel->P1(m_typeb+2,x1):0.)
                +p_kernel->P2(m_typeb+2)
                -p_kernel->P4(m_typeb+2,eta1));
      double p7(w?w*(p_kernel->P1(m_typeb+2,x1)
                     +p_kernel->P3(m_typeb+2,x1)):0.);
      // TODO: fix muf2 dependence
      m_kpcb[0]+=asum*p4;
      m_kpcb[1]+=asum*p5;
      m_kpcb[2]+=asum*p6;
      m_kpcb[3]+=asum*p7;
      m_kpcb[4]=fsum*p4;
      m_kpcb[5]=fsum*p5;
      m_kpcb[6]=fsum*p6;
      m_kpcb[7]=fsum*p7;
      msg_Debugging()
          <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
          <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]<<std::endl;
    }
  }

  if (m_photonsplittingonly) {
    // keep only the a<-photon coefficients kpc[2,3,6,7]; the diagonal q<-q
    // ones are the O(alpha) q->q gamma correction, not part of the pointlike term
    if (m_sa) m_kpca[0]=m_kpca[1]=m_kpca[4]=m_kpca[5]=0.;
    if (m_sb) m_kpcb[0]=m_kpcb[1]=m_kpcb[4]=m_kpcb[5]=0.;
  }

  if (m_facscheme==facscheme::DISgamma && m_stype==sbt::qed) {
    // DISgamma: the pointlike q<-photon term is part of the photon PDF, so drop
    // kpc[2,3,6,7] for photon bunches only (a proton with a photon-inside PDF,
    // e.g. LUXqed, keeps its q<-photon term as an ordinary MSbar contribution)
    if (m_sa && rpa->gen.Bunch(m_beam[0]).IsPhoton())
      m_kpca[2]=m_kpca[3]=m_kpca[6]=m_kpca[7]=0.;
    if (m_sb && rpa->gen.Bunch(m_beam[1]).IsPhoton())
      m_kpcb[2]=m_kpcb[3]=m_kpcb[6]=m_kpcb[7]=0.;
  }

  if (m_sa) {
    for (int i=0;i<8;i++) m_kpca[i]*=cpl;
    for (size_t i=0;i<m_xpa.size();i++) m_xpa[i].kpc*=cpl;
  }
  if (m_sb) {
    for (int i=0;i<8;i++) m_kpcb[i]*=cpl;
    for (size_t i=0;i<m_xpb.size();i++) m_xpb[i].kpc*=cpl;
  }

  msg_Debugging()<<"sa & sb: final"<<std::endl;
  msg_Debugging()
      <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
      <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]<<std::endl;
  msg_Debugging()
      <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
      <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]<<std::endl;

}

void KP_Terms::CalculateEpsilon
(const Vec4D_Vector &mom,const std::vector<std::vector<double > > &dsij,
 const double &etaa,const double &etab,const double &epsa,const double &epsb)
{
  m_epsa=0.; m_epsb=0;
  if (!epsa && !epsb) return;
  // if (!(m_kcontrib&cs_kcontrib::Keps)) return;
  DEBUG_FUNC(m_itype<<": type(a)="<<m_typea<<", beam(a)="<<m_sa
  <<", type(b)="<<m_typeb<<", beam(b)="<<m_sb);
  msg_Debugging()<<"etaa="<<etaa<<", etab="<<etab<<std::endl
	         <<"epsa="<<epsa<<", epsb="<<epsb<<std::endl;
  m_epsa=epsa; m_epsb=epsb;
  if (!m_sa && !m_sb) return;
  double cpl(Coupling());
  msg_Debugging()<<"cpl="<<Coupling()<<std::endl;
  size_t pls=1;
  if (m_sa&&m_sb) pls++;
  double muf2(p_proc->ScaleSetter()->Scale(stp::fac,1));
  for (int i=0;i<8;i++) m_kpcta[i]=0.;
  for (int i=0;i<8;i++) m_kpctb[i]=0.;

  msg_Debugging()<<"parton list: "<<m_plist<<std::endl;

  // itype&K
  // K = as/2pi [ Ti^2*(Kbar+K_FS) - sum TiTa Kcal(i)
  //              - sum TaTk KbarM(k) + TaTb Ktilde ]
  // itype&P
  // P = as/2pi [ sum TaTk P(k)*log(muf2/xsak) + TaTb P*log(muf2/xsab) ]
  if (m_sa && epsa) {
    if (m_itype&cs_itype::K) {
      if (m_kcontrib&(cs_kcontrib::Kb|cs_kcontrib::Keps)) {
        // Kbar terms
        msg_Debugging()<<"sa: Kbar"<<std::endl;
        m_kpcta[0]=-p_kernel->Kb1(m_typea,etaa);
        m_kpcta[1]=p_kernel->Kb1(m_typea,etaa)
                   +p_kernel->Kb3(m_typea,etaa);
        m_kpcta[2]=-p_kernel->Kb1(m_typea+2,etaa);
        m_kpcta[3]=p_kernel->Kb1(m_typea+2,etaa)
                   +p_kernel->Kb3(m_typea+2,etaa);
      }
      if (m_kcontrib&(cs_kcontrib::KFS|cs_kcontrib::Keps)) {
        // KFS terms (only if not MSbar)
        if (m_facscheme>0) {
          msg_Debugging()<<"sa: KFS"<<std::endl;
          m_kpcta[0]+=-p_kernel->KFS1(m_typea,etaa);
          m_kpcta[1]+=p_kernel->KFS1(m_typea,etaa)
                      +p_kernel->KFS3(m_typea,etaa);
          m_kpcta[2]+=-p_kernel->KFS1(m_typea+2,etaa);
          m_kpcta[3]+=p_kernel->KFS1(m_typea+2,etaa)
                      +p_kernel->KFS3(m_typea+2,etaa);
        }
      }
      for (int i=0;i<4;i++) m_kpcta[i]*=p_kernel->Cpl(0)*dsij[0][0];
      msg_Debugging()
      <<"    kpcta[0]="<<m_kpcta[0]<<" ,  kpcta[1]="<<m_kpcta[1]
      <<" ,  kpcta[2]="<<m_kpcta[2]<<" ,  kpcta[3]="<<m_kpcta[3]<<std::endl;

      if (m_kcontrib&(cs_kcontrib::t|cs_kcontrib::Keps)) {
        size_t xpcnt(0);
        // (1/(1-x)_+ + delta(1-x)) terms
        msg_Debugging()<<"sa: t"<<std::endl;
        for (size_t i=pls;i<m_plist.size();i++) {
          int spin=m_flavs[m_plist[i]].IntSpin();
          if (m_stype==sbt::qed && m_flavs[m_plist[i]].IsMassive() &&
            m_flavs[m_plist[i]].IsVector()) {
            if (m_Vsubmode==0) spin=0;
            else               spin=1;
            }
            double saj=dabs(2.*mom[m_plist[0]]*mom[m_plist[i]]);
          double muq2=saj;
          if (spin!=2) muq2=sqr(m_flavs[m_plist[i]].Mass())/saj;
          m_kpcta[0]+=dsij[0][i]*(-p_kernel->t1(m_typea,spin,muq2,etaa));
          m_kpcta[1]+=dsij[0][i]*(p_kernel->t1(m_typea,spin,muq2,etaa)
                                  +p_kernel->t3(m_typea,spin,muq2,etaa));
          m_kpcta[2]+=dsij[0][i]*(-p_kernel->t1(m_typea+2,spin,muq2,etaa));
          m_kpcta[3]+=dsij[0][i]*(p_kernel->t1(m_typea+2,spin,muq2,etaa)
                                  +p_kernel->t3(m_typea+2,spin,muq2,etaa));
          m_kpcta[m_typea*2-2]+=dsij[0][i]*p_kernel->t2c
          (m_typea,spin,sqr(m_flavs[m_plist[i]].Mass())/saj,saj);
          if (spin!=2) {
            m_kpcta[1]-=dsij[0][i]*p_kernel->Kbc3(m_typea,muq2,etaa);
            m_kpcta[3]-=dsij[0][i]*p_kernel->Kbc3(m_typea+2,muq2,etaa);
          }
          if (spin==2) {
            if (p_kernel->Nmf())
	      THROW(not_implemented,
                    "Epsilon contribution to massive splittings not implemented.");
            // for (size_t j=0;j<p_kernel->Nmf();j++) {
            //   m_xpa[xpcnt].xp=1.-4.*sqr(p_kernel->FMass(j))/saj;
            //   if (m_xpa[xpcnt].xp>etaa) {
            //     m_kpcta[0]+=dsij[0][i]*p_kernel->t6(m_typea,m_xpa[xpcnt].xp);
            //     m_kpcta[1]+=dsij[0][i]*p_kernel->t5(m_typea,etaa,m_xpa[xpcnt].xp);
            //     m_kpcta[2]+=dsij[0][i]*p_kernel->t6(m_typea+2,m_xpa[xpcnt].xp);
            //     m_kpcta[3]+=dsij[0][i]*p_kernel->t5(m_typea+2,etaa,m_xpa[xpcnt].xp);

            //     m_xpa[xpcnt].kpc=dsij[0][i]*(-p_kernel->t5(m_typea,etaa,m_xpa[xpcnt].xp));
            //   }
            //   xpcnt++;
            // }
          }
        }
        msg_Debugging()
        <<"    kpcta[0]="<<m_kpcta[0]<<" ,  kpcta[1]="<<m_kpcta[1]
        <<" ,  kpcta[2]="<<m_kpcta[2]<<" ,  kpcta[3]="<<m_kpcta[3]<<std::endl;
      }

      if (m_kcontrib&(cs_kcontrib::Kt|cs_kcontrib::Keps)) {
        // Ktilde terms
        if (m_sb) {
          msg_Debugging()<<"sa: Ktilde"<<std::endl;
          m_kpcta[0]-=dsij[0][1]*(-p_kernel->Kt1(m_typea,etaa));
          m_kpcta[1]-=dsij[0][1]*(p_kernel->Kt1(m_typea,etaa)
                                  +p_kernel->Kt3(m_typea,etaa));
          m_kpcta[2]-=dsij[0][1]*(-p_kernel->Kt1(m_typea+2,etaa));
          m_kpcta[3]-=dsij[0][1]*(p_kernel->Kt1(m_typea+2,etaa)
                                  +p_kernel->Kt3(m_typea+2,etaa));
          m_kpcta[m_typeb*2-2]+=dsij[0][1]*p_kernel->t2c(m_typea,m_typeb,0.,0.);
        }
        msg_Debugging()
        <<"    kpcta[0]="<<m_kpcta[0]<<" ,  kpcta[1]="<<m_kpcta[1]
        <<" ,  kpcta[2]="<<m_kpcta[2]<<" ,  kpcta[3]="<<m_kpcta[3]<<std::endl;
      }
    }

    if (m_itype&cs_itype::P) {
      // P terms
      msg_Debugging()<<"sa: P"<<std::endl;
      double asum=0.,fsum=0.;
      for (size_t i=1;i<m_plist.size();i++) {
        fsum+=dsij[0][i];
        asum+=dsij[0][i]*log(muf2/dabs(2.*mom[m_plist[0]]*mom[m_plist[i]]));
      }
      double p4(-p_kernel->P1(m_typea,etaa));
      double p5(p_kernel->P1(m_typea,etaa)
                +p_kernel->P3(m_typea,etaa));
      double p6(-p_kernel->P1(m_typea+2,etaa));
      double p7(p_kernel->P1(m_typea+2,etaa)
                +p_kernel->P3(m_typea+2,etaa));
      // TODO: fix muf2 dependence
      m_kpcta[0]+=asum*p4;
      m_kpcta[1]+=asum*p5;
      m_kpcta[2]+=asum*p6;
      m_kpcta[3]+=asum*p7;
      m_kpcta[4]=fsum*p4;
      m_kpcta[5]=fsum*p5;
      m_kpcta[6]=fsum*p6;
      m_kpcta[7]=fsum*p7;
      msg_Debugging()
      <<"    kpcta[0]="<<m_kpcta[0]<<" ,  kpcta[1]="<<m_kpcta[1]
      <<" ,  kpcta[2]="<<m_kpcta[2]<<" ,  kpcta[3]="<<m_kpcta[3]<<std::endl;
    }
  }

  if (m_sb && epsb) {
    if (m_itype&cs_itype::K) {
      if (m_kcontrib&(cs_kcontrib::Kb|cs_kcontrib::Keps)) {
        // Kbar terms
        msg_Debugging()<<"sb: Kbar"<<std::endl;
        m_kpctb[0]=-p_kernel->Kb1(m_typeb,etab);
        m_kpctb[1]=p_kernel->Kb1(m_typeb,etab)
                   +p_kernel->Kb3(m_typeb,etab);
        m_kpctb[2]=-p_kernel->Kb1(m_typeb+2,etab);
        m_kpctb[3]=p_kernel->Kb1(m_typeb+2,etab)
                   +p_kernel->Kb3(m_typeb+2,etab);
      }
      if (m_kcontrib&(cs_kcontrib::KFS|cs_kcontrib::Keps)) {
        // KFS terms (only if not MSbar)
        if (m_facscheme>0) {
          msg_Debugging()<<"sb: KFS"<<std::endl;
          m_kpctb[0]+=-p_kernel->KFS1(m_typeb,etab);
          m_kpctb[1]+=p_kernel->KFS1(m_typeb,etab)
                      +p_kernel->KFS3(m_typeb,etab);
          m_kpctb[2]+=-p_kernel->KFS1(m_typeb+2,etab);
          m_kpctb[3]+=p_kernel->KFS1(m_typeb+2,etab)
                      +p_kernel->KFS3(m_typeb+2,etab);
        }
      }
      for (int i=0;i<4;i++) m_kpctb[i]*=p_kernel->Cpl(1)*dsij[0][0];
      msg_Debugging()
      <<"    kpctb[0]="<<m_kpctb[0]<<" ,  kpctb[1]="<<m_kpctb[1]
      <<" ,  kpctb[2]="<<m_kpctb[2]<<" ,  kpctb[3]="<<m_kpctb[3]<<std::endl;

      if (m_kcontrib&(cs_kcontrib::t|cs_kcontrib::Keps)) {
        size_t xpcnt(0);
        // (1/(1-x)_+ + delta(1-x)) terms
        msg_Debugging()<<"sb: t"<<std::endl;
        for (size_t i=pls;i<m_plist.size();i++) {
          int spin=m_flavs[m_plist[i]].IntSpin();
          if (m_stype==sbt::qed && m_flavs[m_plist[i]].IsMassive() &&
            m_flavs[m_plist[i]].IsVector()) {
            if (m_Vsubmode==0) spin=0;
            else               spin=1;
          }
          double saj=dabs(2.*mom[m_plist[pls-1]]*mom[m_plist[i]]);
          double muq2=saj;
          if (spin!=2) muq2=sqr(m_flavs[m_plist[i]].Mass())/saj;// mu-tilde
          m_kpctb[0]+=dsij[pls-1][i]*(-p_kernel->t1(m_typeb,spin,muq2,etab));
          m_kpctb[1]+=dsij[pls-1][i]*(p_kernel->t1(m_typeb,spin,muq2,etab)
                                      +p_kernel->t3(m_typeb,spin,muq2,etab));
          m_kpctb[2]+=dsij[pls-1][i]*(-p_kernel->t1(m_typeb+2,spin,muq2,etab));
          m_kpctb[3]+=dsij[pls-1][i]*(p_kernel->t1(m_typeb+2,spin,muq2,etab)
                                      +p_kernel->t3(m_typeb+2,spin,muq2,etab));
          m_kpctb[m_typeb*2-2]+=dsij[pls-1][i]*p_kernel->t2c
          (m_typeb,spin,sqr(m_flavs[m_plist[i]].Mass())/saj,saj);
          if (spin!=2) {
            m_kpctb[1]-=dsij[pls-1][i]*p_kernel->Kbc3(m_typeb,muq2,etab);
            m_kpctb[3]-=dsij[pls-1][i]*p_kernel->Kbc3(m_typeb+2,muq2,etab);
          }
          if (spin==2) {
            if (p_kernel->Nmf()) 
              THROW(not_implemented,
                    "Epsilon contribution to massive splittings not implemented.");
            // for (size_t j=0;j<p_kernel->Nmf();j++) {
            //   m_xpb[xpcnt].xp=1.-4.*sqr(p_kernel->FMass(j))/saj;
            //   if (m_xpb[xpcnt].xp>etab) {
            //     m_kpctb[0]+=dsij[pls-1][i]*p_kernel->t6(m_typeb,m_xpb[xpcnt].xp);
            //     m_kpctb[1]+=dsij[pls-1][i]*p_kernel->t5(m_typeb,etab,m_xpb[xpcnt].xp);
            //     m_kpctb[2]+=dsij[pls-1][i]*p_kernel->t6(m_typeb+2,m_xpb[xpcnt].xp);
            //     m_kpctb[3]+=dsij[pls-1][i]*p_kernel->t5(m_typeb+2,etab,m_xpb[xpcnt].xp);

            //     m_xpb[xpcnt].kpc=dsij[pls-1][i]*(-p_kernel->t5(m_typeb,etab,m_xpb[xpcnt].xp));
            //   }
            //   xpcnt++;
            // }
          }
        }
        msg_Debugging()
        <<"    kpctb[0]="<<m_kpctb[0]<<" ,  kpctb[1]="<<m_kpctb[1]
        <<" ,  kpctb[2]="<<m_kpctb[2]<<" ,  kpctb[3]="<<m_kpctb[3]<<std::endl;
      }

      if (m_kcontrib&(cs_kcontrib::Kt|cs_kcontrib::Keps)) {
        // Ktilde terms
        if (m_sa) {
          msg_Debugging()<<"sb: Ktilde"<<std::endl;
          m_kpctb[0]-=dsij[0][1]*(-p_kernel->Kt1(m_typeb,etab));
          m_kpctb[1]-=dsij[0][1]*(p_kernel->Kt1(m_typeb,etab)
                      +p_kernel->Kt3(m_typeb,etab));
          m_kpctb[2]-=dsij[0][1]*(-p_kernel->Kt1(m_typeb+2,etab));
          m_kpctb[3]-=dsij[0][1]*(p_kernel->Kt1(m_typeb+2,etab)
                      +p_kernel->Kt3(m_typeb+2,etab));
        }
        msg_Debugging()
        <<"    kpctb[0]="<<m_kpctb[0]<<" ,  kpctb[1]="<<m_kpctb[1]
        <<" ,  kpctb[2]="<<m_kpctb[2]<<" ,  kpctb[3]="<<m_kpctb[3]<<std::endl;
      }
    }

    if (m_itype&cs_itype::P) {
      // P terms
      msg_Debugging()<<"sb: P"<<std::endl;
      double asum=0.,fsum=0.;
      for (size_t i=0;i<m_plist.size();i++) if (i!=pls-1) {
        fsum+=dsij[pls-1][i];
        asum+=dsij[pls-1][i]*log(muf2/dabs(2.*mom[m_plist[pls-1]]
        *mom[m_plist[i]]));
      }
      double p4(-p_kernel->P1(m_typeb,etab));
      double p5(p_kernel->P1(m_typeb,etab)
                +p_kernel->P3(m_typeb,etab));
      double p6(-p_kernel->P1(m_typeb+2,etab));
      double p7(p_kernel->P1(m_typeb+2,etab)
                +p_kernel->P3(m_typeb+2,etab));
      // TODO: fix muf2 dependence
      m_kpctb[0]+=asum*p4;
      m_kpctb[1]+=asum*p5;
      m_kpctb[2]+=asum*p6;
      m_kpctb[3]+=asum*p7;
      m_kpctb[4]=fsum*p4;
      m_kpctb[5]=fsum*p5;
      m_kpctb[6]=fsum*p6;
      m_kpctb[7]=fsum*p7;
      msg_Debugging()
      <<"    kpctb[0]="<<m_kpctb[0]<<" ,  kpctb[1]="<<m_kpctb[1]
      <<" ,  kpctb[2]="<<m_kpctb[2]<<" ,  kpctb[3]="<<m_kpctb[3]<<std::endl;
    }
  }

  double cplfac(cpl);
  
  if (m_sa) {
    double fac(epsa*etaa);
    for (size_t i=0;i<8;i+=2) m_kpcta[i]*=fac;
    for (size_t i=0;i<8;i++)  m_kpcta[i]*=cplfac;
    //for (size_t i=0;i<m_xpa.size();i++) m_xpa[i].kpc*=cplfac;
  }
  if (m_sb) {
    double fac(epsb*etab);
    for (size_t i=0;i<8;i+=2) m_kpctb[i]*=fac;
    for (size_t i=0;i<8;i++)  m_kpctb[i]*=cplfac;
    //for (size_t i=0;i<m_xpb.size();i++) m_xpb[i].kpc*=cplfac;
  }

  msg_Debugging()<<"sa & sb: final"<<std::endl;
  msg_Debugging()
  <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
  <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]<<std::endl;
  msg_Debugging()
  <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
  <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]<<std::endl;
}

double KP_Terms::Get(PDF::PDF_Base *pdfa, PDF::PDF_Base *pdfb,
                     const double &x0,const double &x1,
                     const double &eta0,const double &eta1,
                     const double &muf02,const double &muf12,
                     const double &muf02fac,const double &muf12fac,
                     const ATOOLS::Flavour &fl0,const ATOOLS::Flavour &fl1)
{
  DEBUG_FUNC(m_stype<<": "<<
             "fl0="<<fl0<<", x0="<<x0<<", eta0="<<eta0<<
                          ", muf02="<<muf02<<", muf02fac="<<muf02fac<<
             "\n                   "<<
             "fl1="<<fl1<<", x1="<<x1<<", eta1="<<eta1<<
                          ", muf12="<<muf12<<", muf12fac="<<muf12fac);
  if (m_sa && (pdfa==NULL || !pdfa->Contains(fl0))) return 0.0;
  if (m_sb && (pdfb==NULL || !pdfb->Contains(fl1))) return 0.0;
  if (!m_sa && !m_sb) return 0.;
  if ((m_sa && x0<eta0) || (m_sb && x1<eta1)) return 0.;
  size_t pls=1;
  if (m_sa&&m_sb) pls++;
  Flavour gluon(m_stype==sbt::qcd?kf_gluon:kf_photon);
  Flavour quark(kf_quark);
  double fa(0.),faq(0.),fag(0.),faqx(0.),fagx(0.), intfaq(0.), intfag(0.);
  double fb(0.),fbq(0.),fbg(0.),fbqx(0.),fbgx(0.), intfbq(0.), intfbg(0.);
  double g2massq(0.);

  // assumption: a/a' = gluon/photon, quark only
  if (m_sa) {
    msg_Debugging()<<"sa"<<std::endl;
    if (m_cemode && eta0*rpa->gen.PBunch(m_beam[0])[0]<fl0.Mass(true)) {
      msg_Tracking()<<METHOD<<"(): E < m ! ( "<<eta0*rpa->gen.PBunch(m_beam[0])[0]
                    <<" vs. "<<fl0.Mass(true)<<" )"<<std::endl;
      return 0.0;
    }
    // 1/x f_a'(eta/x)
    pdfa->Calculate(eta0/x0,muf02*muf02fac);
    // a' = gluon/photon
    if (pdfa->Contains(gluon))                fagx = pdfa->GetXPDF(gluon)/eta0;
    // a' = quark (if a = quark)
    if (fl0.IsFermion() && pdfa->Contains(fl0)) faqx = pdfa->GetXPDF(fl0)/eta0;
    // a' = quark (if a = gluon,photon)
    // in QCD CF/CA already in kpca/b[1]
    // in QED -Q_i^2 needs to be multiplied in
    else {
      for (size_t i=0;i<quark.Size();i++)
        if (pdfa->Contains(quark[i])) {
          if (m_stype==sbt::qcd)              faqx += pdfa->GetXPDF(quark[i]);
          else                                faqx += sqr(quark[i].Charge())
                                                      *pdfa->GetXPDF(quark[i]);
        }
      faqx/=eta0;
    }
    // contribution if [eta,eta/(1-eps)] region is treated analytically
    // \int_{eta}^{eta/(1-eps)} dx/x f_a'(eta/x)
    if (m_epsa) {
      // a' = gluon/photon
      if (pdfa->Contains(gluon))   intfag = pdfa->GetIntPDF(gluon,m_epsa,
		                                            muf02*muf02fac);
      // a' = quark/lepton (if a = quark)
      if (fl0.IsFermion() && pdfa->Contains(fl0))
	                           intfaq = pdfa->GetIntPDF(fl0,m_epsa,
						            muf02*muf02fac);
      // a' = quark/lepton (if a = photon/gluon)
      else {
	for (size_t i=0;i<quark.Size();i++)
          if (pdfa->Contains(quark[i])) {
            if (m_stype==sbt::qcd) intfaq += pdfa->GetIntPDF(quark[i],m_epsa,
			                                     muf02*muf02fac);
            else                   intfaq += sqr(quark[i].Charge())
                                             *pdfa->GetIntPDF(quark[i],m_epsa,
							      muf02*muf02fac);
	  }
      }
    }
    // f_a(eta), f_a'(eta)
    pdfa->Calculate(eta0,muf02*muf02fac);
    if (pdfa->Contains(fl0)) fa = pdfa->GetXPDF(fl0)/eta0;
    // TODO: check whether this check is sensible (fa>0.)
    if (m_cemode && IsZero(fa,1.0e-16)) {
      msg_Tracking()<<METHOD<<"(): fa is zero, fa = "<<fa<<std::endl;
      return 0.;
    }
    if (!m_negativepdf && !(fa>0.)) {
      msg_Tracking()<<METHOD<<"(): fa is not pos. definite, fa = "<<fa<<std::endl;
      return 0.;
    }
    if (pdfa->Contains(gluon))                fag = pdfa->GetXPDF(gluon)/eta0;
    if (fl0.IsFermion() && pdfa->Contains(fl0)) faq = fa;
    // a' = quark (if a = gluon)
    // in QCD CF/CA already in kpca/b[1]
    // in QED -Q_i^2 needs to be multiplied in
    else {
      for (size_t i=0;i<quark.Size();i++)
        if (pdfa->Contains(quark[i])) {
          if (m_stype==sbt::qcd)              faq += pdfa->GetXPDF(quark[i]);
          else                                faq += sqr(quark[i].Charge())
                                                     *pdfa->GetXPDF(quark[i]);
        }
      faq/=eta0;
    }

    // pointlike collapse (see Calculate): fagx=1 replaces the photon-in-photon PDF
    if (m_photonsplittingonly && rpa->gen.Bunch(m_beam[0]).IsPhoton()) {
      fag=0.;
      fagx=1.;
    }

    if (fa) for (size_t i=0;i<m_xpa.size();i++) if (m_xpa[i].xp>eta0) {
      pdfa->Calculate(eta0/m_xpa[i].xp,muf02*muf02fac);
      g2massq+=m_xpa[i].kpc*pdfa->GetXPDF(fl0)/eta0/fa;
    }
  }

  if (m_sb) {
    msg_Debugging()<<"sb"<<std::endl;
    if (m_cemode && eta1*rpa->gen.PBunch(m_beam[1])[0]<fl1.Mass(true)) {
      msg_Tracking()<<METHOD<<"(): E < m ! ( "<<eta1*rpa->gen.PBunch(m_beam[1])[0]
                    <<" vs. "<<fl1.Mass(true)<<" )"<<std::endl;
      return 0.0;
    }
    // 1/x f_b'(eta/x)
    pdfb->Calculate(eta1/x1,muf12*muf12fac);
    // b' = gluon/photon
    if (pdfb->Contains(gluon))                fbgx = pdfb->GetXPDF(gluon)/eta1;
    // b' = quark (if b = quark)
    if (fl1.IsFermion() && pdfb->Contains(fl1)) fbqx = pdfb->GetXPDF(fl1)/eta1;
    // b' = quark (if b = gluon)
    // in QCD CF/CA already in kpca/b[1]
    // in QED -Q_i^2 needs to be multiplied in
    else {
      for (size_t i=0;i<quark.Size();i++)
        if (pdfb->Contains(quark[i])) {
          if (m_stype==sbt::qcd)              fbqx += pdfb->GetXPDF(quark[i]);
          else                                fbqx += sqr(quark[i].Charge())
                                                      *pdfb->GetXPDF(quark[i]);
        }
      fbqx/=eta1;
    }
    // contribution if [eta,eta/(1-eps)] region is treated analytically
    // \int_{eta}^{eta/(1-eps)} dx/x f_b'(eta/x)
    if (m_epsb) {
      // b' = gluon/photon
      if (pdfb->Contains(gluon))   intfbg = pdfb->GetIntPDF(gluon,m_epsb,
		                                            muf12*muf12fac);
      // b' = quark/lepton (if b = quark)
      if (fl1.IsFermion() && pdfb->Contains(fl1))
                                   intfbq = pdfb->GetIntPDF(fl1,m_epsb,
						            muf12*muf12fac);
      // b' = quark/lepton (if b = photon/gluon)
      else {
        for (size_t i=0;i<quark.Size();i++)
          if (pdfb->Contains(quark[i])) {
            if (m_stype==sbt::qcd) intfbq += pdfb->GetIntPDF(quark[i],m_epsb,
			                                     muf12*muf12fac);
            else                   intfbq += sqr(quark[i].Charge())
                                             *pdfb->GetIntPDF(quark[i],m_epsb,
							      muf12*muf12fac);
          }
      }       
    }
    // f_b(eta), f_b'(eta)
    pdfb->Calculate(eta1,muf12*muf12fac);
    if (pdfb->Contains(fl1)) fb = pdfb->GetXPDF(fl1)/eta1;
    // TODO: check whether this check is sensible (fa>0.)
    if (m_cemode && IsZero(fb,1.0e-16)) {
      msg_Tracking()<<METHOD<<"(): fb is zero, fb = "<<fb<<std::endl;
      return 0.;
    }
    if (!m_negativepdf && !(fb>0.)) {
      msg_Tracking()<<METHOD<<"(): fb is not pos. definite, fb = "<<fb<<std::endl;
      return 0.;
    }
    if (pdfb->Contains(gluon))                fbg = pdfb->GetXPDF(gluon)/eta1;
    if (fl1.IsFermion() && pdfb->Contains(fl1)) fbq = fb;
    // b' = quark (if b = gluon)
    // in QCD CF/CA already in kpca/b[1]
    // in QED -Q_i^2 needs to be multiplied in
    else {
      for (size_t i=0;i<quark.Size();i++)
        if (pdfb->Contains(quark[i])) {
          if (m_stype==sbt::qcd)              fbq += pdfb->GetXPDF(quark[i]);
          else                                fbq += sqr(quark[i].Charge())
                                                     *pdfb->GetXPDF(quark[i]);
        }
      fbq/=eta1;
    }

    if (m_photonsplittingonly && rpa->gen.Bunch(m_beam[1]).IsPhoton()) { fbg=0.; fbgx=1.; }

    if (fb) for (size_t i=0;i<m_xpb.size();i++) if (m_xpb[i].xp>eta1) {
      pdfb->Calculate(eta1/m_xpb[i].xp,muf12*muf12fac);
      g2massq+=m_xpb[i].kpc*pdfb->GetXPDF(fl1)/eta1/fb;
    }
  }

  msg_Debugging()<<"composing results"<<std::endl;
  double res(g2massq);
  // As this is intended to be a contribution to the *partonic* cross section,
  // multiplying with the two incoming parton PDFs should give the hadronic
  // cross section. Therefore, the following is used:
  //   (...)/fa * (fa * fb) = (...)*fb .
  // Note that this introduces an error, if fa or fb is 0.0. The only fix would
  // require this to be calculated elsewhere, e.g. from PHASIC's
  // Single_Process. But it would be semantically confusing to exclude the KP
  // from the ME generator's Partonic functions.
  if (m_sa && fa) {
    double a(m_kpca[0]*faq + m_kpca[1]*faqx + m_kpca[2]*fag + m_kpca[3]*fagx);
    if (m_epsa) {
      a += m_kpcta[0]*faq  + m_kpcta[2]*fag;
      a += m_kpcta[1]*intfaq + m_kpcta[3]*intfag;
    }
    if (muf02fac != 1.) {
      const double lF(log(muf02fac));
      a += (m_kpca[4]*faq + m_kpca[5]*faqx + m_kpca[6]*fag + m_kpca[7]*fagx) * lF;
      if (m_epsa) {
        a += (m_kpcta[4]*faq +  m_kpcta[6]*fag) * lF;
        a += (m_kpcta[5]*intfaq + m_kpcta[7]*intfag) *lF;
      }
    }
    a /= fa;
    res += a;
  }
  if (m_sb && fb) {
    double b(m_kpcb[0]*fbq + m_kpcb[1]*fbqx + m_kpcb[2]*fbg + m_kpcb[3]*fbgx);
    if (m_epsb) {
      b += m_kpctb[0]*fbq  + m_kpctb[2]*fbg ;
      b += m_kpctb[1]*intfbq + m_kpctb[3]*intfbg;
    }
    if (muf12fac != 1.) {
      const double lF(log(muf12fac));
      b += (m_kpcb[4]*fbq + m_kpcb[5]*fbqx + m_kpcb[6]*fbg + m_kpcb[7]*fbgx) * lF;
      if (m_epsb) {
        b += (m_kpctb[4]*fbq  + m_kpctb[6]*fbg ) * lF;
        b += (m_kpctb[5]*intfbq + m_kpctb[7]*intfbg) * lF;
      }
    }
    b /= fb;
    res += b;
  }
  if (msg_LevelIsDebugging()) {
    double precision(msg_Out().precision());
    msg->SetPrecision(16);
    msg_Out()<<"  "<<m_itype<<"-Terms Beam A:\n"
                   <<"    xa="<<x0<<" ,   etaa="<<eta0
                   <<"    fa="<<fa<<" ,  faq="<<faq<<" ,  faqx="<<faqx
                   <<" ,  fag="<<fag<<" ,  fagx="<<fagx<<"\n"
                   <<"    kpca[0]="<<m_kpca[0]<<" ,  kpca[1]="<<m_kpca[1]
                   <<" ,  kpca[2]="<<m_kpca[2]<<" ,  kpca[3]="<<m_kpca[3]
                   <<std::endl;
    msg_Out()<<"  => "<<(m_kpca[0]*faq+m_kpca[1]*faqx
                               +m_kpca[2]*fag+m_kpca[3]*fagx)*fb<<std::endl;
    msg_Out()<<"  "<<m_itype<<"-Terms Beam B:\n"
                   <<"    xb="<<x1<<" ,   etab="<<eta1
                   <<"    fb="<<fb<<" ,  fbq="<<fbq<<" ,  fbqx="<<fbqx
                   <<" ,  fbg="<<fbg<<" ,  fbgx="<<fbgx<<"\n"
                   <<"    kpcb[0]="<<m_kpcb[0]<<" ,  kpcb[1]="<<m_kpcb[1]
                   <<" ,  kpcb[2]="<<m_kpcb[2]<<" ,  kpcb[3]="<<m_kpcb[3]
                   <<std::endl;
    msg_Out()<<"  => "<<(m_kpcb[0]*fbq+m_kpcb[1]*fbqx
                               +m_kpcb[2]*fbg+m_kpcb[3]*fbgx)*fa<<std::endl;
    msg_Out()<<"res="<<res<<std::endl<<"  => "<<res*fa*fb<<std::endl;
    msg->SetPrecision(precision);
  }

  return res;
}

void KP_Terms::FillMEwgts(ATOOLS::ME_Weight_Info &wgtinfo)
{
  if (wgtinfo.m_type&mewgttype::KP) {
    size_t offset(m_stype==sbt::qed?16:0);
    for (int i=0;i<4;i++) {
      wgtinfo.m_wfac[i+offset]=wgtinfo.m_swap?m_kpcb[i]:m_kpca[i];
      wgtinfo.m_wfac[i+offset+4]=wgtinfo.m_swap?m_kpca[i]:m_kpcb[i];
      wgtinfo.m_wfac[i+offset+8]=wgtinfo.m_swap?m_kpcb[i+4]:m_kpca[i+4];
      wgtinfo.m_wfac[i+offset+12]=wgtinfo.m_swap?m_kpca[i+4]:m_kpcb[i+4];
    }
  }
}

void KP_Terms::SetPhotonSplittingOnly(const bool on)
{
  m_photonsplittingonly=on;
  m_Q2ij.clear();
  m_dsijph.clear();
  if (!on) return;
  // charge correlations factorise, Q2ij = (crossing sign) Q_i Q_k, Q2ii = 1
  const size_t n(m_plist.size()), nin(p_proc->NIn());
  m_Q2ij.assign(n,std::vector<double>(n,0.));
  m_dsijph.assign(n,std::vector<double>(n,0.));
  for (size_t i(0);i<n;++i) {
    m_Q2ij[i][i]=1.;
    const double Qi(m_flavs[m_plist[i]].Charge());
    for (size_t k(0);k<n;++k) {
      const double Qk(m_flavs[m_plist[k]].Charge());
      if (i==k || !Qi || !Qk) continue;
      const bool ini(m_plist[i]<nin), ink(m_plist[k]<nin);
      m_Q2ij[i][k]=(ini==ink?1.:-1.)*Qi*Qk;
    }
  }
}

KP_Terms *KP_Terms::PhotonSplitting(Process_Base *const proc,
                                    const MODEL::Coupling_Map *cpls,
                                    const cs_itype::type imode)
{
  if (!proc->HasResolvedPhotonBeam()) return NULL;
  // in the DISgamma scheme the pointlike term is part of the photon PDF
  if (FactorisationScheme()==facscheme::DISgamma) return NULL;
  std::vector<size_t> plist;
  const Flavour_Vector &flavs(proc->Flavours());
  for (size_t i(0);i<flavs.size();++i)
    if (flavs[i].Charge() || flavs[i].IsPhoton()) plist.push_back(i);
  if (plist.size()<2) return NULL;
  KP_Terms *kp(new KP_Terms(proc,sbt::qed,plist));
  kp->SetIType(imode);
  kp->SetCoupling(cpls);
  kp->SetPhotonSplittingOnly(true);
  msg_Tracking()<<"Enabled resolved-photon gamma->q qbar pointlike KP term for "
                <<proc->Name()<<"."<<std::endl;
  return kp;
}

facscheme::code PHASIC::FactorisationScheme()
{
  return Settings::GetMainSettings()["KP"]["FACTORISATION_SCHEME"]
    .SetDefault(facscheme::MSbar).Get<facscheme::code>();
}

