.. _Selectors:

*********
Selectors
*********

.. index:: SHOW_SELECTOR_SYNTAX

Sherpa provides the following selectors that set up cuts at the matrix
element level:

.. contents::
   :local:

Some selectors modify the momenta and flavours of the set of final
state particles. These selectors also take a list of subselectors
which then act on the modified flavours and momenta.  Details are
explained in the respective selectors' description.

.. _Inclusive selectors:

Inclusive selectors
===================

The selectors listed here implement cuts on the matrix element level,
based on event properties.  The corresponding syntax is

.. code-block:: yaml

   SELECTORS:
     - [<keyword>, <parameter 1>, <parameter 2>, ...]
     - # other selectors ...

Parameters that accept numbers can also be given in a form that is
understood by the internal algebra interpreter, see
:ref:`Interpreter`.  The selectors act on *all* final-state particles
of the event.  Their respective keywords are

:option:`[N, <kf>, <min value>, <max value>]`
  Minimum and maximum multiplicity of flavour ``<kf>`` in the
  final state.

:option:`[PTmis, <min value>, <max value>]`
  Missing transverse momentum cut (at the moment only neutrinos are
  considered invisible)

:option:`[ETmis, <min value>, <max value>]`
  Missing transverse energy cut (at the moment only neutrinos are
  considered invisible)

:option:`[IsolationCut, <kf>, <dR>, <exponent>, <epsilon>, <optional: mass_max>]`
  Smooth cone isolation :cite:`Frixione1998jh`, the parameters given
  are the flavour ``<kf>`` to be isolated against massless partons
  and the isolation cone parameters.

.. _One particle selectors:

One particle selectors
======================

The selectors listed here implement cuts on the
matrix element level, based on single particle kinematics.
The corresponding  syntax is

.. code-block:: yaml

   SELECTORS:
     - [<keyword>, <flavour code>, <min value>, <max value>]
     - # other selectors ...

:option:`<min value>` and :option:`<max value>` are floating point
numbers, which can also be given in a form that is understood by the
internal algebra interpreter, see :ref:`Interpreter`.  The selectors
act on *all* possible final-state particles with the given flavour
(except for :option:`PZIN`, which acts on initial-state particles).
Their respective keywords are

:option:`PT`
  transverse momentum cut

:option:`ET`
  transverse energy cut, using :math:`E_\perp=\sqrt{m^2+p_\perp^2}=\sqrt{E^2-p_z^2}`
  (the transverse mass). For massless particles this equals :math:`p_\perp`
  and :math:`E\sin\theta`; for :math:`E\sin\theta` of massive particles use the
  ``ET`` variable of the :ref:`Universal selector`.

:option:`Y`
  rapidity cut

:option:`Eta`
  pseudorapidity cut

:option:`PZIN`
  cut on the z-component of the momentum, acts on initial-state flavours only
  (commonly used in DIS analyses)

:option:`HT`
  cut on the scalar sum of the transverse momenta of all final-state
  particles of the given flavour; unlike the other selectors in this list it
  applies a single cut to the sum, e.g. ``[HT, 93, 200, E_CMS]`` for the
  partons' :math:`H_T`

:option:`E`
    energy cut

:option:`Polar_Angle`
    Polar angle cut, in radians by default. The optional ``radians`` flag
    selects radians (``1``) or degrees (``0``). A further optional
    ``labframe`` flag (default ``0``) boosts the momenta back to the
    laboratory frame before applying the cut. The syntax is
    ``[Polar_Angle, <flavour code>, <min value>, <max value>, <radians>, <labframe>]``.
    Both trailing flags may be omitted, or ``labframe`` may be omitted after
    an explicit ``radians`` flag.


.. _Two particle selectors:

Two particle selectors
======================

The selectors listed here implement cuts on the matrix element level,
based on two particle kinematics.  The corresponding is

.. code-block:: yaml

   SELECTORS:
     - [<keyword>, <flavour1 code>, <flavour2 code>, <min value>, <max value>]
     - # other selectors ...

:option:`<min value>` and :option:`<max value>` are floating point
numbers, which can also be given in a form that is understood by the
internal algebra interpreter, see :ref:`Interpreter`.  The selectors
act on *all* possible pairs of final-state particles with the given flavours
(except for :option:`Q2` and :option:`INEL`, which each pair an
initial-state with a final-state particle, and :option:`T_Channel`,
which only uses the first two final-state particles).
Their respective keywords are

:option:`Mass`
  invariant mass

:option:`Q2`
  DIS-like virtuality

:option:`PT2`
  pair transverse momentum

:option:`MT2`
  pair transverse mass :math:`\sqrt{m_{ij}^2+p_{\perp,ij}^2}` of the sum of the
  two momenta; for the transverse mass used for :math:`W\to\ell\nu`, see
  ``MT2_v2``

:option:`MT2_v2`
  transverse mass
  :math:`\sqrt{2p_{\perp,i}p_{\perp,j}(1-\cos\Delta\phi_{ij})}`, e.g. of a
  charged lepton and a neutrino

:option:`DY`
  rapidity separation

:option:`DEta`
  pseudorapidity separation

:option:`DPhi`
  azimuthal separation

:option:`DR`
  angular separation (build from eta and phi)

:option:`DR(y)`
  angular separation (build from y and phi)

:option:`Acoplanarity`
  acoplanarity :math:`\pi-\Delta\phi_{ij}` in radians. An optional sixth entry
  ``1`` boosts the momenta back to the laboratory frame before applying the
  cut: ``[Acoplanarity, <flavour1 code>, <flavour2 code>, <min value>, <max value>, 1]``

:option:`PhiStar`
  :math:`\phi^*=\tan\left(\frac{\pi-\Delta\phi_{ij}}{2}\right)\sin\theta^*`
  with :math:`\cos\theta^*=\tanh(\Delta\eta_{ij}/2)`, commonly used for
  Drell-Yan lepton pairs

:option:`T_Channel`
  cut on :math:`t=(p_0-p_2)^2`, intended for :math:`2\to2` processes. It is
  applied when the first two final-state particles have exactly the given
  flavours (particle containers such as ``93`` are not resolved); :math:`t` is
  negative, so the range has to be given in negative values

:option:`INEL`
  inelasticity, one of the flavours must be in the initial-state (commonly used
  in DIS analyses)

.. _Decay selectors:

Decay selectors
===============

The selectors listed here implement cuts on the matrix element level,
based on particle decays, see :ref:`Decay` and :ref:`DecayOS`.

:option:`DecayMass`
  Invariant mass of a decaying particle. The syntax is

  .. code-block:: yaml

     - [DecayMass, <flavour code>, <min value>, <max value>]

:option:`Decay`
  Any kinematic variable of a decaying particle. The syntax is

  .. code-block:: yaml

     - [Decay(<expression>), <flavour code>, <min value>, <max value>]

  where ``<expression>`` is an expression handled by the internal
  interpreter, see :ref:`Interpreter`.

:option:`Decay2`
  Any kinematic variable of a pair of decaying particles. The syntax is

  .. code-block:: yaml

     - [Decay2(<expression>), <flavour1 code>, <flavour2 code>, <min value>, <max value>]

  where ``<expression>`` is an expression handled by the internal
  interpreter, see :ref:`Interpreter`.

Particles are identified by flavour, i.e. the cut is applied on
*all* decaying particles that match :option:`<flavour code>`.
:option:`<min value>` and :option:`<max value>` are floating point
numbers, which can also be given in a format that is understood by the
internal algebra interpreter, see :ref:`Interpreter`.

.. _Particle dressers:

Particle dressers
=================

Particle dressers modify the momenta of final state particles by
recombining them with nearby radiation (e.g. photons around charged
leptons).  This allows to apply cuts on dressed particles that more
closely resemble experimentally reconstructed objects. The dressed
particles are then passed to subselectors for further cuts.

:option:`DressedParticleSelector`
  Dresses particles by recombining them with nearby photons or other
  radiation. The syntax is

  .. code-block:: yaml

     SELECTORS:
     - DressedParticleSelector:
         DressingAlgorithm: [<algorithm>, <dR>]
         FlavourDependentRadius:  # optional
         - [<kf1>, <dR1>]
         - [<kf2>, <dR2>]
         Subselectors:
         - <selector 1>
         - <selector 2>
         ...

  The ``DressingAlgorithm`` parameter takes two values: the algorithm
  name and the angular separation parameter ``<dR>``. Valid algorithms
  are ``Cone`` (simple cone dressing), ``kt`` (k_T-type recombination),
  ``antikt`` (anti-k_T recombination), and ``CA`` (Cambridge/Aachen).
  The optional ``FlavourDependentRadius`` parameter allows to specify
  different cone sizes for specific particle flavours. Each entry
  consists of a flavour code ``<kf>`` and the corresponding cone radius
  ``<dR>``.

  The ``Subselectors`` list defines the cuts to be applied to the
  dressed particles. Any selector can be used as a
  subselector.

  For example: dress all charged particles with nearby photons using a
  default cone size of ``dR = 0.1``, while for electrons and muons use
  flavour-specific cone sizes (0.1 and 0.2, respectively) before cuts:

  .. code-block:: yaml

     SELECTORS:
     - DressedParticleSelector:
         DressingAlgorithm: [Cone, 0.1]
         FlavourDependentRadius:
         - [11, 0.1]   # electrons with dR=0.1
         - [13, 0.2]   # muons with dR=0.2
         Subselectors:
         - [PT, 11, 20, E_CMS]
         - [PT, 13, 20, E_CMS]
         - [Mass, 11, -11, 50, E_CMS]

.. _Jet selectors:

Jet selectors
=============

There are two different types of jet finders

:option:`NJetFinder`
  k_T-type algorithm to select on a given number of jets

:option:`FastjetFinder`
  Select on a given number of jets using FastJet algorithms

Their respective syntax and defaults are

.. code-block:: yaml

   SELECTORS:
   - NJetFinder:
       N: 0
       PTMin: 0.0
       ETMin: 0.0
       R: 0.4
       Exp: 1
       EtaMax: None
       YMax: None
       MassMax: 0.0
   - FastjetFinder:
       Algorithm: kt
       N: 0
       PTMin: 0.0
       ETMin: 0.0
       DR: 0.4
       EtaMax: None
       YMax: None
       Nb: -1
       Nb2: -1

Note that all parameters are optional. If they are not specified,
their respective default values as indicated in the above snippet is
used.  However, at the very least the number of jets, :option:`N`,
should be specified to require a non-zero number of jets.

The :option:`NJetFinder` allows to select for kinematic configurations
with at least :option:`<N>` jets that satisfy both, the
:option:`<PTMin>` and the :option:`<ETMin>` minimum requirements and
that are in a pseudo-rapidity region :option:`|eta|<EtaMax>`. The
:option:`<Exp>` (exponent) allows to apply a kt-algorithm
(1) or an anti-kt algorithm (-1). As only massless partons are clustered by
default, the :option:`<MassMax>` allows to also include partons with a mass
up to the specified values. This is useful e.g. in calculations with massive
b-quarks which shall nonetheless satisfy jet criteria.

The second option :option:`FastjetFinder` allows to use the `FastJet
<http://www.fastjet.fr>`_ plugin, through fjcore.
It takes the following arguments: ``<Algorithm>`` can take the values
``kt,antikt,cambridge,eecambridge``, ``<N>`` is the
minimum number of jets to be found, ``<PTMin>`` and ``<ETMin>`` are
the minimum transverse momentum and/or energy, ``<DR>`` is the radial
parameter.  Optional arguments are: ``<EtaMax>`` and ``<YMax>`` as
maximal absolute (pseudo-)rapidity, ``<Nb>`` and ``<Nb2>`` set the
number of required b-jets, where for the former both b and anti-b
quarks are counted equally towards b-jets, while for the latter they
are added with a relative sign as constituents, i.e. a jet containing
b and anti-b is not tagged (default: -1, i.e. no b jets are required).
Note that only ``<Algorithm>``, ``<N>`` and ``<PTMin>`` are relevant
for the lepton-lepton collider algorithms.

The selector :option:`FastjetVeto` allows to use the `FastJet
<http://www.fastjet.fr>`_ plugin to apply jet veto cuts. Its syntax is
identical to :option:`FastjetFinder`.

The momenta and
nodal values of the jets found with FastJet can also be used to
calculate more elaborate selector criteria. The syntax of this
selector is

.. code-block:: yaml

   - FastjetSelector:
       Expression: <expression>
       Algorithm: kt
       N: 0
       PTMin: 0.0
       ETMin: 0.0
       DR: 0.4
       EtaMax: None
       YMax: None
       BMode: 0

wherein ``Algorithm`` can take the values
``kt,antikt,cambridge,eecambridge``.  In the algebraic
``<expression>``, ``MU_n2`` (n=2..njet+1) signify the nodal values of
the jets found and ``p[i]`` are their momenta after clustering and ordered
by :math:`p_T`. For details see :ref:`Scale setters`. For example, in
lepton pair production in association with jets

.. code-block:: yaml

   - FastjetSelector:
       Expression: Mass(p[4]+p[5])>100
       Algorithm: antikt
       N: 2
       PTMin: 40
       ETMin: 0
       DR: 0.5

selects all phase space points where two anti-kt jets with at least 40
GeV of transverse momentum and an invariant mass of at least 100 GeV
are found. The expression must calculate a boolean value.  The
``BMode`` parameter, if specified different from its default 0, allows
to use b-tagged jets only, based on the parton-level constituents of
the jets.  There are two options: With ``BMode: 1`` both b and anti-b
quarks are counted equally towards b-jets, while for ``BMode: 2`` they
are added with a relative sign as constituents, i.e. a jet containing
b and anti-b is not tagged.  Note that only ``<epression>``,
``<algorithm>``, ``<n>`` and ``<ptmin>`` are relevant when using the
lepton-lepton collider algorithms.

:option:`NJettiness`
  NJettiness from :cite:`Stewart2010tn`. Selects all phase space points
  that have a value of ``NJettiness`` larger than a specified minimum value.

.. code-block:: yaml

   - NJettiness:
       N: <N>
       TauN: <Taucut>
       Frame: lab
       Normalization: jet2
       Algorithm: antikt
       RecombinationScheme: E
       PTMin: 0.0
       ETMin: 0.0
       DR: 1
       EtaMax: None
       YMax: None

where ``<N>`` specifies the number of hard directions -- jets -- that
are required, and ``<Taucut>`` the minimum value that the observable
is allowed to have to be considered a valid phase space point.
In the current implementation, the algorithm used to cluster the jets defining
the hard directions can be specified using the ``Algorithm`` option. The
accepted values are ``antikt``, ``kt`` and ``cambridge``, corresponding to the
associated ``Fastjet`` algorithms; any other value is rejected at setup. This
includes ``genkt``, whose exponent cannot be configured here. In lepton-lepton
collisions ``kt`` is the Durham algorithm, which ignores ``DR``. The algorithm is
then used to find ``<N>`` pseudojets, which are
used to compute the minima that determine the final value of ``NJettiness``.
Note, that in the case of Hadron Colliders, the beam are added internally as
additional ``jets``. Further options can be specified to determine the behaviour
of this selector. In particular as ``NJettiness`` is a frame dependent quantity,
the frame in which to compute its value can be specified using the ``Frame``
option. Currently only two values are accepted which correspond to the hadronic
centre of mass frame (or Laboratory frame), which is the default and referred to
as ``lab``, and the partonic centre of mass frame specified as ``com``.
Additionally, the normalization of each contribution to ``NJettiness`` can be
chosen through the ``Normalization`` parameter between three options: ``jet``, ``jet2``
and ``com``.
The first correspond to normalizing the scalar product with the jet energy, the second and
default choice is equal to the first but multiplied by a factor two, while the
last one corresponds to normalizing each contribution with the centre of mass
energy and leads to a Lorentz invariant definition of ``NJettiness``.

Finally, a variety of parameters controlling the clustering of the hard
directions can be passed, similarly to the :option:`FastjetFinder` case. In
particular the minimum transverse momentum and/or transverse energy
(``PTMin,ETMin``), the radius of the jet (``DR``, default ``1``), and the
maximum rapidity and/or pseudorapidity (``YMax,EtaMax``) can be specified.

For example, in the case of vector boson plus jet setup, with ``0.1`` GeV
0-Jettiness cut, one would use something along the lines of

.. code-block:: yaml

   PROCESSES:
   - 93 93 -> 11 -11 93:
     Order: {QCD:1,EW:2}
   SELECTORS:
   - [Mass, 11, -11, 75.,125.]
   - NJettiness:
       N: 0
       TauN: 0.1


.. _Isolation selector:

Isolation selector
==================

Instead of the simple ``IsolationCut`` (:ref:`Inclusive selectors`), you may
also use the more flexible ``Isolation_Selector`` to require photons (or other
particles) with a smooth cone isolation and additionally apply further criteria
to them. Example:

.. code-block:: yaml

   SELECTORS:
   - Isolation_Selector:
       Isolation_Particle: 22
       Rejection_Particles: [93]
       Isolation_Parameters:
         R: 0.1
         EMAX: 0.1
         EXP: 2
         PT: 0.
         Y: 2.7
       NMin: 2
       Remove_Nonisolated: true
       Subselectors:
       - VariableSelector:
           Variable: PT
           Flavs: [22]
           Ranges:
           - [20, E_CMS]
           - [18, E_CMS]
       - [DR, 22, 22, 0.2, 10000.0 ]
       #for integration efficiency: m_yy >= sqrt(2 pTmin1 pTmin2 (1-cos dR))
       - [Mass, 22, 22, 3.7, E_CMS]

.. _Universal selector:

Universal selector
==================

.. index:: SHOW_VARIABLE_SYNTAX

The universal selector is intended to implement non-standard cuts on
the matrix element level. Its syntax is

.. code-block:: yaml

   SELECTORS:
   - VariableSelector:
       Variable: <variable>
       Flavs: [<kf1>, ..., <kfn>]
       Ranges:
       - [<min1>, <max1>]
       - ...
       - [<minn>, <maxn>]
       Ordering: [<order1>, ..., <orderm>]

The ``Variable`` parameter defines the name of the variable to cut
on. The variable is evaluated on one momentum per entry of ``Flavs``, for
every combination of matching particles. The predefined variables are listed
below, and can also be printed by running
:option:`Sherpa "SHOW_VARIABLE_SYNTAX: true"`. Variables of one or more
particles are evaluated on the sum of their momenta, unless stated otherwise;
:math:`p_1` and :math:`p_2` denote the momenta of the first and second
``Flavs`` entry.

.. list-table::
   :header-rows: 1
   :widths: 14 16 70

   * - Variable
     - Particles
     - Definition
   * - ``PT``
     - 1 or more
     - transverse momentum :math:`p_\perp`
   * - ``ET``
     - 1 or more
     - transverse energy :math:`E\sin\theta`
   * - ``mT``
     - 1 or more
     - transverse mass :math:`\sqrt{E^2-p_z^2}=\sqrt{m^2+p_\perp^2}`
   * - ``m``
     - 1 or more
     - invariant mass
   * - ``E``
     - 1 or more
     - energy
   * - ``y``
     - 1 or more
     - rapidity
   * - ``Eta``
     - 1 or more
     - pseudorapidity
   * - ``Theta``
     - 1 or more
     - polar angle
   * - ``Phi``
     - 1 or more
     - azimuthal angle
   * - ``HT``
     - 1 or more
     - scalar sum of the transverse momenta (not of their sum)
   * - ``mTWW``
     - 3
     - transverse mass of a lepton pair (first two entries) and the missing
       momentum (third entry), using :math:`m_{\ell\ell}` for both
   * - ``DEta``
     - 2
     - :math:`|\eta_2-\eta_1|`
   * - ``DY``
     - 2
     - :math:`y_2-y_1` (signed)
   * - ``DPhi``
     - 2
     - azimuthal separation in :math:`[0,\pi]`
   * - ``DR``
     - 2
     - :math:`\sqrt{\Delta\phi^2+\Delta\eta^2}`
   * - ``Theta2``
     - 2
     - opening angle between the two momenta
   * - ``N``
     - any
     - number of momenta, i.e. the number of ``Flavs`` entries

Note that ``ET`` here is :math:`E\sin\theta`, while the ``ET`` selector of the
:ref:`One particle selectors` uses :math:`\sqrt{m^2+p_\perp^2}`; both agree
for massless particles. Alternatively, an
arbitrary cut variable can be constructed using the internal
interpreter, see :ref:`Interpreter`. This is invoked with the command
``Calc(...)``. In the formula specified there you have to use place
holders for the momenta of the particles: ``p[0]`` ... ``p[n]`` hold
the momenta of the respective particles ``kf1`` ... ``kfn``. A list of
available vector functions and operators can be found here
:ref:`Interpreter`.

:option:`<kf1>,..,<kfn>` specify the PDG codes of the particles the
variable has to be calculated from.  The ranges :option:`[<min>,
<max>]` then define the cut regions.

If the ``Ordering`` parameter is not given, the order of cuts is
determined internally, according to Sherpa's process classification
scheme. This then has to be matched if you want to have different cuts
on certain particles in the matrix element. To do this, you should put
enough (for the possible number of combinations of your particles)
arbitrary ranges at first and run Sherpa with debugging output for the
universal selector: ``Sherpa 'FUNCTION_OUTPUT:
{"Variable_Selector::Trigger": 15}'``. This will start to produce lots
of output during integration, at which point you can interrupt the run
(Ctrl-c). In the ``Variable_Selector::Trigger(): {...}`` output you can
see which particle combinations have been found and which cut range
your selector has held for them (vs. the arbitrary range you specified).

.. warning::

   ``Ordering`` is currently parsed but not applied by
   ``VariableSelector``. Do not rely on it to select, for example, the
   hardest lepton.

Examples

.. code-block:: yaml

   SELECTORS:
   # two-body transverse mass
   - VariableSelector:
       Variable: mT
       Flavs: [11, -12]
       Ranges:
       - [50, E_CMS]

   # cut on the pT of a lepton in the event
   - VariableSelector:
       Variable: PT
       Flavs: 90
       Ranges:
       - [50, E_CMS]

   # using bool operations to restrict eta of the electron to |eta| < 1.1 or
   # 1.5 < |eta| < 2.5
   - VariableSelector:
       Variable: Calc(abs(Eta(p[0]))<1.1||(abs(Eta(p[0]))>1.5&&abs(Eta(p[0]))<2.5))
       Flavs: 11
       Ranges:
       - [1, 1]  # NOTE: this means true for bool operations

   # requesting opposite side tag jets in VBF
   - VariableSelector:
       Variable: Calc(Eta(p[0])*Eta(p[1]))
       Flavs: [93, 93]
       Ranges:
       - [-100, 0]

   # restricting electron+photon mass to be outside of [87.0,97.0]
   - VariableSelector:
       Variable: Calc(Mass(p[0]+p[1])<87.0||Mass(p[0]+p[1])>97.0)
       Flavs: [11, 22]
       Ranges:
       - [1, 1]

   # in ``Z[lepton lepton] Z[lepton lepton]``, cut on mass of lepton-pairs
   # produced from Z's
   - VariableSelector:
       Variable: m
       Flavs: [90, 90]
       # here we use knowledge about the internal ordering to cut only on the
       # correct lepton pairs
       Ranges:
       - [80, 100]
       - [0, E_CMS]
       - [0, E_CMS]
       - [0, E_CMS]
       - [0, E_CMS]
       - [80, 100]


.. _Minimum selector:

Minimum selector
================

This selector can combine several selectors to pass an event if either
those passes the event. It is mainly designed to generate more
inclusive samples that, for instance, include several jet finders and
that allows a specification later. The syntax is

.. code-block:: yaml

   SELECTORS:
   - MinSelector:
       Subselectors:
       - <selector 1>
       - <selector 2>
       ...

The :ref:`Minimum selector` can be used if constructed with other
selectors mentioned in this section
