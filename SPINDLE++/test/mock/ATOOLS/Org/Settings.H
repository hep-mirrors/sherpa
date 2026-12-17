#ifndef MOCK_ATOOLS_Org_Settings_H
#define MOCK_ATOOLS_Org_Settings_H

/*!
  Enough Settings to compile against, not enough to configure with.

  Its whole purpose is compile_all.sh: three Tools sources read the run card
  through Settings, and every one of them was therefore outside every check in
  the project -- Multiplet_Constructor.C, Constituents.C and
  Hadronisation_Parameters.C.  That is where a mistake silently deletes
  hadrons, and it is where a most-vexing-parse of mine sat undetected because
  nothing compiled the file.

  So this mock exists to make `-fsyntax-only` work, and it returns the default
  for every key.  It is not a settings system: nothing reads a card, nothing
  can be overridden, and a harness that linked against it would silently run at
  defaults.  Hence header-only and value-returning, so a link attempt is the
  thing that fails rather than a run quietly doing the wrong thing.

  The supported shape is exactly the one production uses:

      auto s = Settings::GetMainSettings()["SPINDLE"];
      s["KEY"].SetDefault(x).Get<double>();      // also <int>, <bool>

  If production grows a different call shape this stops compiling, which is the
  correct outcome: the mock should track the interface, not guess at it.
*/

#include <string>

/*!
  Split as production splits it.

  ATOOLS/Org/Settings.H only forward-declares Scoped_Settings; the definition
  lives in ATOOLS/Org/Scoped_Settings.H.  This mock defined the class inline
  and so was more complete than the real header -- which let
  `Settings::GetMainSettings()["SPINDLE"]` compile here and fail in Sherpa on
  an incomplete type.

  A mock that is more permissive than the thing it stands for does not merely
  fail to catch an error; it actively certifies one.  So the split is
  reproduced.
*/

namespace ATOOLS {

  //! forward declaration only, as production Settings.H has it
  class Scoped_Settings;

  class Settings {
  public:
    //! Declared here, defined in Scoped_Settings.H, because the return type is
    //! incomplete at this point -- exactly as production has it
    static Scoped_Settings & GetMainSettings();
  };
}
#endif
