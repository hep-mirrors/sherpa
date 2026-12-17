#include "SPINDLE++/Tools/Cluster.H"

using namespace SPINDLE;
using namespace ATOOLS;

Cluster::Cluster(Proto_Particle * part1,Proto_Particle * part2) :
  m_momentum(part1->Momentum()+part2->Momentum()),
  m_l(0), m_m(0), m_S2(0), m_MS2(0), m_J2(0), m_P(0), m_C(0),
  m_generation(0)
{
  bool barit = false;
  if ((part1->Flavour().IsQuark() && part1->Flavour().IsAnti()) ||
      (part1->Flavour().IsDiQuark() && !part1->Flavour().IsAnti()))
    barit = true;
  m_parts.first  = barit?part2:part1;
  m_parts.second = barit?part1:part2;
}

Cluster::Cluster(std::pair<Proto_Particle *,Proto_Particle *> parts) :
  Cluster(parts.first,parts.second)
{ }

Cluster::~Cluster() {}

void Cluster::Clear() {
  delete m_parts.first;
  delete m_parts.second;
}


namespace SPINDLE {
  std::ostream& operator<<(std::ostream& str, const Cluster &cluster) {
  str<<"Cluster ["<<cluster.m_parts.first->Flavour()<<", "
     <<cluster.m_parts.second->Flavour()<<"] "
     <<"("<<cluster.m_momentum<<", "
     <<"mass = "<<sqrt(cluster.m_momentum.Abs2())<<", "
     <<"y = "<<cluster.m_momentum.Y()<<")\n";
  return str;
}

std::ostream & operator<<(std::ostream & s, const Cluster_List & cl) {
  Vec4D totmom(0.,0.,0.,0.);
  for (Cluster_Const_Iterator cit=cl.begin(); cit!=cl.end(); ++cit) 
    totmom += (*cit)->Momentum();
  s<<"Cluster List with "<<cl.size()<<" elements, mom = "<<totmom<<":\n";
  for (Cluster_Const_Iterator cit=cl.begin(); cit!=cl.end(); ++cit) {
    s<<**cit<<std::endl;
  }
  return s;
}
}

Proto_Particle * Cluster::AtVertex(Proto_Particle * h,const int & from) {
  if (h==NULL) return h;
  h->SetPosition(Vertex());
  if (from==0 || from==1) h->Inherit((*this)[from]);
  else if (from==2)       h->Inherit((*this)[0],(*this)[1]);
  return h;
}

void Cluster::DeleteAll(Cluster_List & clusters) {
  while (!clusters.empty()) {
    clusters.front()->Clear();
    delete clusters.front();
    clusters.pop_front();
  }
}
