#include "SPINDLE++/Tools/Singlet_Tools.H"

using namespace SPINDLE;
using namespace ATOOLS;
using namespace std;

Singlet::Singlet() {}

Singlet::~Singlet() {
  while (!empty()) {
    delete front();
    pop_front();
  }
  clear();
}

double Singlet::Mass2() const {
  return Max(0.,Momentum().Abs2());
}

Vec4D Singlet::Momentum() const {
  Vec4D mom(0.,0.,0.,0.);
  for (list<Proto_Particle *>::const_iterator pliter=begin();
       pliter!=end();pliter++) mom += (*pliter)->Momentum();
  return mom;
}

std::ostream& SPINDLE::operator<<(std::ostream & str,const Singlet & sing) {
  str<<"****** Singlet ("<<sing.size()<<", mass = "<<sqrt(sing.Mass2())
     <<") **********:\n";
  for (list<Proto_Particle *>::const_iterator pliter=sing.begin();
       pliter!=sing.end();pliter++)
    str<<"*** "<<(*pliter)<<" : "
       <<(*pliter)->Flavour()
       <<" (lead = "<<(*pliter)->IsLeading()<<", "
       <<"beam = "<<(*pliter)->IsBeam()<<")"
       <<": "<<(*pliter)->Momentum()<<"("<<(*pliter)->Momentum().Abs2()<<")\n";
  str<<"***********************************************************\n";
  return str;
}

/*!
  NULL or empty gives an empty set.
*/
std::vector<Proto_Particle *> Singlet::Partons(Singlet * singlet) {
  std::vector<Proto_Particle *> parts;
  if (singlet!=NULL) parts.assign(singlet->begin(),singlet->end());
  return parts;
}

std::vector<Proto_Particle *>
Singlet::Partons(const std::list<Singlet *> & singlets) {
  std::vector<Proto_Particle *> parts;
  for (Singlet * s : singlets)
    if (s!=NULL) parts.insert(parts.end(),s->begin(),s->end());
  return parts;
}
