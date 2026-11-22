
.. _Matrix Elements:

***************
Matrix elements
***************


The following parameters are used to steer the matrix element calculation setup. To learn how to specify the hard scattering process and further process-specific options in its calculation, please also refer to :ref:`Processes`.

.. contents::
   :local:

.. _ME_GENERATORS:

ME_GENERATORS
=============

.. index:: ME_GENERATORS

The list of matrix element generators to be employed during the run.
When setting up hard processes, Sherpa calls these generators in order
to check whether either one is capable of generating the corresponding
matrix element. This parameter can also be set on the command line
using option :option:`-m`, see :ref:`Command line`.

The built-in generators are

:option:`Internal`
  Simple matrix element library, implementing a variety of 2->2 processes.

:option:`Amegic`
  The AMEGIC++ generator published under :cite:`Krauss2001iv`

:option:`Comix`
  The `Comix <http://comix.freacafe.de>`_ generator published under
  :cite:`Gleisberg2008fv`

It is possible to employ an external matrix element generator within
Sherpa.  For advice on this topic please contact the authors,
:ref:`Authors`.

.. _RESULT_DIRECTORY:

RESULT_DIRECTORY
================

.. index:: RESULT_DIRECTORY

This parameter specifies the name of the directory which is used by
Sherpa to store integration results and phase-space mappings. The
default is ``Results/``.  It can also be set using the command line
parameter :option:`-r`, see :ref:`Command line`. The directory will be
created automatically, unless the option
:option:`GENERATE_RESULT_DIRECTORY: false` is specified.  Its location
is relative to a potentially specified input path, see :ref:`Command
line`.

.. _EVENT_GENERATION_MODE:

EVENT_GENERATION_MODE
=====================

.. index:: EVENT_GENERATION_MODE
.. index:: OVERWEIGHT_THRESHOLD

This parameter specifies the event generation mode.  It can also be
set on the command line using option :option:`-w`, see :ref:`Command
line`.  The three possible options are:

:option:`Weighted`
  (alias :option:`W`) Weighted events.

:option:`Unweighted`
  (alias :option:`U`)
  Events with constant weight, which have been unweighted against the
  maximum determined during phase space integration.  In case of rare
  events with ``w > max`` the parton level event is repeated
  ``floor(w/max)`` times and the remainder is unweighted.  While this
  leads to unity weights for all events it can be misleading since the
  statistical impact of a high-weight event is not accounted for. In
  the extreme case this can lead to a high-weight event looking like a
  significant bump in distributions (in particular after the effects
  of the parton shower).

:option:`PartiallyUnweighted`
  (alias :option:`P`)
  Identical to :option:`Unweighted` events, but if the weight exceeds
  the maximum determined during the phase space integration, the event
  will carry a weight of ``w/max`` to correct for that. This is the
  recommended option to generate unweighted events and the default
  setting in Sherpa.

For :option:`Unweighted` and :option:`PartiallyUnweighted` events the user may
set :option:`OVERWEIGHT_THRESHOLD: <maxweight>` to cap the maximal over-weight
``w/max`` taken into account.

.. index:: Pilot run strategy

To improve the performance of (partially) unweighted event generation,
Sherpa uses a pilot run strategy :cite:`Bothmann:2022thx`. Until an
event has been accepted, everything that is not required to perform
the unweighting is disabled. Once an event is accepted, the exact same
phase-space point is recomputed with everything enabled to get the
full result. For example, on-the-fly variations are only calculated
for accepted events. The pilot run can also use a cheaper loop
matrix element than the accepted events, see
:ref:`Pilot_Loop_Generator`. In that case, the cross section reported
after the integration refers to the pilot loop matrix element. The
pilot run strategy requires a random number generator that can restore
its state, which is the case for the default one.


.. _COLOR_SCHEME:

COLOR_SCHEME
============

.. index:: COLOR_SCHEME

This parameter specifies how to perform the color algebra in hard matrix elemens.
The available options are :option:`0` for the generator-specific default,
:option:`1` for sum, and :option:`2` for sampling.

.. _HELICITY_SCHEME:

HELICITY_SCHEME
===============

.. index:: HELICITY_SCHEME

This parameter specifies how to perform the helicity algebra in hard matrix elemens.
The available options are :option:`0` for the generator-specific default,
:option:`1` for sum, and :option:`2` for sampling.

.. _SKIP_ME_FOR_READ_EVENTS:

COMIX:SKIP_ME_FOR_READ_EVENTS
=============================

.. index:: SKIP_ME_FOR_READ_EVENTS

Events read in from an external source (see :ref:`Event_Files` and
:ref:`Event_Source`) are reweighted to Sherpa's own scales by evaluating
their matrix element both at the scales stored with the event and at
Sherpa's. For leading-order events, the squared amplitude cancels in
this ratio. Setting

.. code-block:: yaml

   COMIX:
     SKIP_ME_FOR_READ_EVENTS: true

lets Comix skip its evaluation and apply only the factor by which the
running couplings change the weight. The event weights are unchanged,
but event generation can be much faster, in particular at high jet
multiplicities and when summing over colours (see :ref:`COLOR_SCHEME`).
The evaluation is only skipped where this leaves the weight unchanged,
i.e. for leading-order processes of a single coupling order, without a
K-factor or with the one used in CKKW merging (which includes the
leading-order multiplicities of MENLOPS). Otherwise, the matrix element
is evaluated as usual. Default: ``false``.

.. note::

   With this setting enabled,

   * the matrix-element weight information of read-in events holds the
     coupling factor instead of the squared amplitude. This concerns the
     ``EXTRA__MEWeight`` and ``EXTRA__PSWeight`` entries of the event
     output (e.g. HepMC3 and HDF5), and the ROOT NTuple output
     (``EVENT_OUTPUT: Root[...]``). Leave the setting disabled if any of
     these is needed.

   * with colour sampling, Comix's default, the colours of a read-in
     event are no longer resampled until its squared amplitude is
     non-zero. Physical results are unaffected, but random numbers are
     drawn in a different order, such that runs with and without the
     setting do not give identical events. For events written out
     without a shower, it has not been verified that their colour
     configuration always has a non-zero squared amplitude.

.. _SCALES:

SCALES
======

.. index:: SCALES

This parameter specifies how to compute the renormalisation and
factorisation scale and potential additional scales.

.. note::

   In a setup with the parton shower enabled, it is strongly recommended to
   leave this at its default value, :option:`METS`, and to instead customise the
   :option:`CORE_SCALE` setting as described in :ref:`METS scale setting with multiparton core processes`.
   If however the parton shower is disabled then the scale will have to be explicity
   set, as described in :ref:`Predefined scale tags`.

.. contents::
   :local:

Sherpa provides several built-in scale setting schemes. For each
scheme the scales are then set using expressions understood by the
:ref:`Interpreter`.  Each scale setter's syntax is

.. code-block:: yaml

   SCALES: <scale-setter>{<scale-definition>}

to define a single scale for both the factorisation and renormalisation scale.
They can be set to different values using

.. code-block:: yaml

   SCALES: <scale-setter>{<fac-scale-definition>}{<ren-scale-definition>}

In parton shower matched/merged calculations a third perturbative
scale is present, the resummation or parton shower starting scale. It
can be set by the user in the third argument like

.. code-block:: yaml

   SCALES: <scale-setter>{<fac-scale-definition>}{<ren-scale-definition>}{<res-scale-definition>}

If the final state of your hard scattering process contains QCD
partons, their kinematics fix the resummation scale for subsequent
emissions (cf. the description of the :option:`METS` scale setter
below).  With the CS Shower, you can instead specify your own
resummation scale also in such a case: Set ``SHOWER:RESPECT_Q2: true``
and use the third argument to specify your resummation scale as above.

.. note::

   For all scales their squares have to be given. See
   :ref:`Predefined scale tags` for some predefined scale tags.

More than three scales can be set as well to be subsequently used,
e.g.  by different couplings, see :ref:`COUPLINGS`.

.. _Scale setters:

Scale setters
-------------


The scale setter options which are currently available are

:option:`METS`
  ``METS`` is the default scale scheme in Sherpa and employed
  for multi-leg merging, both at leading and next-to-leading order.
  Since it is important and complex at the same time, it will be described in
  detail in the next section.


:option:`VAR`
  The variable scale setter is the simplest scale setter available. Scales
  are simply specified by additional parameters in a form which is understood
  by the internal interpreter, see :ref:`Interpreter`. If, for example the invariant
  mass of the lepton pair in Drell-Yan production is the desired scale,
  the corresponding setup reads

  .. code-block:: yaml

     SCALES: VAR{Abs2(p[2]+p[3])}

  Renormalisation and factorisation scales can be chosen differently.
  For example in Drell-Yan + jet production one could set

  .. code-block:: yaml

     SCALES: VAR{Abs2(p[2]+p[3])}{MPerp2(p[2]+p[3])}

  For lepton-hadron collisions with the lepton as the first beam and a
  lepton as the first incoming parton, the momenta are boosted to the Breit
  frame before the expressions are evaluated, using ``p[0]-p[2]`` as the
  photon momentum, i.e. the scattered lepton has to be ``p[2]``. With the
  hadron as the first beam, no boost is applied.

:option:`FASTJET`
  This scale setter can be used to set a scale based on jet-, rather
  than parton-momenta, using `FastJet <http://www.fastjet.fr>`_.

  The final state parton configuration is first clustered using
  FastJet and resulting jet momenta are then added back to the list of
  non strongly interacting particles. The numbering of momenta
  therefore stays effectively the same as in standard Sherpa, except
  that final state partons are replaced with jets, if applicable (a
  parton might not pass the jet criteria and get "lost"). In
  particular, the indices of the initial state partons and all EW
  particles are unaffected, unless massive b or c quarks are listed
  before them, e.g. the photon in :math:`gg\to b\bar{b}\gamma` with
  massive b quarks moves to ``p[2]``. Jet momenta can then be accessed as
  described in :ref:`Predefined scale tags` through the identifiers
  ``p[i]``, and the nodal values of the clustering sequence can be
  used through ``MU_n2``. The flavour-dependent tags ``hH_T2``,
  ``hH_TM2`` and ``P_TM2`` give the jets the flavours of the clustered
  partons in their order, e.g. with massive b quarks the jets count as
  massive in ``P_TM2``. The syntax is


  .. code-block:: yaml

     SCALES: FASTJET[<jet-algo-parameter>]{<scale-definition>}

  Therein the parameters of the jet algorithm to be used to define the
  jets are given as a comma separated list of

  * the jet algorithm ``A:kt,antikt,cambridge`` (default
    ``antikt``)

  * phase space restrictions, i.e. ``PT:<min-pt>``, ``ET:<min-et>``,
    ``Eta:<max-eta>``, ``Y:<max-rap>`` (defaults ``0``, ``0``, ``100``,
    ``100``, respectively; ``100`` disables the ``Eta`` or ``Y`` cut)

  * radial parameter ``R:<rad-param>`` (default ``0.4``)

  * recombination scheme ``C:E,pt,pt2,Et,Et2,BIpt,BIpt2``
    (default ``E``)

  * b-tagging mode ``B:0,1,2`` (default ``0``)
    This parameter, if specified different from its default 0, allows
    to use b-tagged jets only, based on the parton-level constituents of the jets.
    There are two options: With ``B:1`` both b and anti-b quarks are
    counted equally towards b-jets, while for ``B:2`` they are added with a
    relative sign as constituents, i.e. a jet containing b and anti-b is not tagged.

  * scale setting mode ``M:0,1`` (default ``1``) It is possible to
    specify multiple scale definition blocks, each enclosed in curly
    brackets. The scale setting mode parameter then determines, how
    those are interpreted: In the ``M:0`` case, they specify
    factorisation, renormalisation and resummation scale separately in
    that order.  In the ``M:1`` case, the ``n`` given scales are used
    to calculate a mean scale such that
    :math:`\alpha_s^n(\mu_\text{mean})=\alpha_s(\mu_1)\dots\alpha_s(\mu_n)`
    This scale is then used for factorisation, renormalisation and
    resummation scale.

  Consider the example of lepton pair production in association with jets. The
  following scale setter

  .. code-block:: yaml

     SCALES: FASTJET[A:kt,PT:10,R:0.4,M:0]{sqrt(PPerp2(p[4])*PPerp2(p[5]))}

  reconstructs jets using the kt-algorithm with R=0.4 and a minimum
  transverse momentum of 10 GeV. The scale of all strong couplings is
  then set to the geometric mean of the hardest and second hardest
  jet. Note ``M:0``.

  Similarly, in processes with multiple strong couplings, their
  renormalisation scales can be set to different values, e.g.


  .. code-block:: yaml

     SCALES: FASTJET[A:kt,PT:10,R:0.4,M:1]{PPerp2(p[4])}{PPerp2(p[5])}

  sets the scale of one strong coupling to the transverse momentum of
  the hardest jet, and the scale of the second strong coupling to the
  transverse momentum of second hardest jet. Note ``M:1`` in this
  case.

  The additional tags :samp:`{MU_22}` .. :samp:`{MU_n2}`
  (n=2..njet+1), hold the nodal values of the jet clustering in
  descending order.

  Please note that currently this type of scale setting can only be done within
  the process block (:ref:`Processes`) and not within the (me) section.

..
..   :option:`QCD`
     The matrix element is clustered onto a core 2->2 configuration using a
     k_T-type algorithm with recombination into on-shell partons.
     Scales are defined as the minimum of the largest transverse momentum
     during clustering and the lowest invariant mass in the core process.


:option:`VBF`
  Very similar to the :option:`METS` scale setter and thus also applicable in multi-leg merged setups, but
  catering specifically to topologies with two colour-separated parton lines like in VBF/VBS
  processes for the incoming quarks.

:option:`E_Gamma`
  This follows closely the :option:`METS` scale setter, but allows the
  computation of jet production in lepton-photon collision, analogously to
  deep-inelastic scattering in lepton-hadron collisions. Essentially, it
  initialises all necessary amplitudes. To be used with the corresponding
  core scale setter, see below.


.. _METS scale setting with multiparton core processes:

Scale setting in multi-parton processes (METS)
----------------------------------------------

.. index:: METS
.. index:: CORE_SCALE
.. index:: ALLOW_SCALE_UNORDERING

``METS`` is the default scale setting in Sherpa, since it is employed
for multi-leg merging, both at leading and next-to-leading order.
It dynamically defines the three tags ``MU_F2``, ``MU_R2`` and
``MU_Q2`` as will be explained below. Those can then be employed in the
actual ``<scale-definition>`` in the scale setter. The default is

.. code-block:: yaml

   SCALES: METS{MU_F2}{MU_R2}{MU_Q2}

The tags may be omitted, i.e.

.. code-block:: yaml

   SCALES: METS

leads to an identical scale definition.

``METS`` is a very dynamic scheme and depends on two ingredients to construct
a scale that preserves the logarithmic accuracy of the parton evolution defined
by the parton shower:

1. A sequential recombination algorithm to cluster the multi-leg matrix element onto a core
   configuration (typically 2->2) using an inversion of the current parton shower.
   The clustered flavours are determined using run-time information from the matrix element
   generator. The clustering stops, when no combination
   is found that corresponds to a parton shower branching, or if
   two subsequent branchings are unordered in terms of the parton shower
   evolution parameter. That defines the core process.

2. A freely selectable scale in the core process, ``CORE_SCALE``.

These are then defined to calculate ``MU_R2`` from the core scale and the
individual clustering scales such that:

.. math::

   \alpha_s(\mu_{R}^2)^{n+k} = \alpha_s(\mu_{R,\text{core-scale}}^2)^k \alpha_s(k_{t,1}^2) \dots \alpha_s(k_{t,n}^2)

where :math:`n` is the order in strong coupling of the core process and :math:`k` is
the number of clusterings, :math:`k_{t,i}` are the relative transverse momenta
at each clustering.

The definition of ``MU_F2`` and ``MU_Q2`` are passed directly on from the core scale setter.

The functional form of the core scale can be defined by the user in the ``MEPS``
settings block as follows:

.. code-block:: yaml

   MEPS:
     CORE_SCALE: <core-scale-setter>{<core-fac-scale-definition>}{<core-ren-scale-definition>}{<core-res-scale-definition>}

Again, for core scale setters which define ``MU_F2``, ``MU_R2`` and
``MU_Q2`` the actual scale listing can be dropped.

Possible choices for the core scale setter are:

:option:`Default`
  The core scales are defined depending on the core process and as the list
  and functional form is regularly extended to more core processes, its definition
  is most easily seen in the `source code <https://gitlab.com/sherpa-team/sherpa/-/blob/master/PHASIC%2B%2B/Scales/Default_Core_Scale.C>`_

:option:`VAR`
  Variable core scale setter for free functional definition by the user.
  Syntax is identical to variable scale setter.

:option:`QCD`
  QCD core scale setter. Scales are set to harmonic mean of s, t and u. Only
  useful for 2->2 cores as alternative to the :option:`Default` core scale.

:option:`TTBar`
  Core scale setter for processes involving top quarks. Implementation details
  are described in Appendix C of :cite:`Hoeche2013mua`.

:option:`SingleTop`
  Core scale setter for single-top production in association with one jet.
  If the W is in the t-channel (s-channel), the squared scales are set to the
  Mandelstam variables ``t=2*p[0]*p[2]`` (``t=2*p[0]*p[1]``).

:option:`Photons`
  Core scale setter for photon(s)+jets production.
  Sets the following scales for the possible core processes:

    - :math:`\gamma\gamma`: :math:`\mu_f=\mu_r=\mu_q=m_{\gamma\gamma}`
    - :math:`\gamma j`: :math:`\mu_f=\mu_r=\mu_q=p_{\perp,\gamma}`
    - :math:`jj`: same as QCD core scale (harmonic mean of s, t, u)

:option:`E_Gamma`
  Core scale setter for jet production in lepton-photon scattering.
  For the :math:`2\to2` DIS-like core the scale is the momentum transfer
  :math:`Q^2` on the lepton line, :math:`\mu^2 = Q^2`. For higher
  multiplicities the squared scalar sum of the final-state hadronic transverse
  masses, :math:`H_{T,\mathrm{had}} = \sum_h \sqrt{m_h^2 + p_{\perp,h}^2}`, is
  added, i.e. :math:`\mu^2 = (Q^2 + H_{T,\mathrm{had}}^2)/4`.
  To be used with the corresponding scale setter, see above.

:option:`HTPrime`
  Core scale setter for W/Z+jets production with leptonic decays. Sets
  :math:`\mu_f=\mu_r=\hat{H}_T'/2` with
  :math:`\hat{H}_T'=m_{\perp,\ell\ell'}+\sum_\text{partons}p_\perp`, the
  transverse mass of the lepton pair plus the scalar sum of the parton
  transverse momenta, and :math:`\mu_q=m_{\ell\ell'}`. The core must contain
  exactly one lepton and one antilepton, and all other final-state particles
  must be quarks or gluons; otherwise the run stops.

:option:`HIGGS`
  Core scale setter for Higgs-boson and other colour-singlet production in
  hadron collisions. Colourless final-state particles that can stem from a
  common colourless particle, and particles from a decay specified for the
  process, are first combined, e.g. :math:`\gamma\gamma\to H`. If the result
  is a :math:`2\to2` core, the scales are

    - four coloured partons: as the :option:`QCD` core scale (harmonic mean of
      s, t and u);
    - two colourless final-state particles: :math:`\mu^2=\hat{s}`;
    - one coloured and one colourless final-state particle: the transverse
      mass of the colourless particle.

  Otherwise :math:`\mu_f=\mu_r=m_X+(p_{\perp,X}+\sum_\text{coloured}p_\perp)/2`
  and :math:`\mu_q=m_X`, where X is the sum of the colourless final-state
  particles, e.g. :math:`\mu=m_H` for :math:`gg\to H`. In lepton-lepton
  collisions, :math:`\mu_f^2=\mu_r^2=\hat{s}` for a :math:`2\to2` core into two
  coloured partons and for larger cores; other :math:`2\to2` cores are not
  handled. Lepton-hadron collisions are not supported.

:option:`QQSinglet`
  Core scale setter for a heavy-quark pair produced with colour-singlet
  particles, e.g. :math:`t\bar{t}H` or :math:`t\bar{t}Z`. The core must contain
  exactly two massive coloured particles and at least three final-state
  particles. Sets :math:`\mu_f=\mu_r=p_{\perp,Q}+p_{\perp,\bar{Q}}`, the sum of
  the heavy-quark transverse momenta, and
  :math:`\mu_q=\max(p_{\perp,Q},p_{\perp,\bar{Q}})`. For other cores an error
  is printed and the scales are invalid.

:option:`TZj`
  Core scale setter for single-top production in association with a vector
  boson and a jet, e.g. :math:`tZj`. For :math:`2\to2` cores
  (:math:`\mu_f=\mu_r=\mu_q` unless stated otherwise):

    - :math:`tW`: :math:`\mu^2=m_t^2+p_{\perp,t}^2`;
    - s-channel :math:`tb`: :math:`\mu^2=\hat{s}`;
    - W plus a light jet (s-channel top clustered into :math:`W^*`+jet):
      :math:`\mu_f^2=\mu_q^2=m_{\perp,W}^2`, :math:`\mu_r^2=p_{\perp,j}^2`;
    - t-channel top with a light quark: :math:`\mu^2=|\hat{t}|`;
    - top in the initial state: :math:`\mu^2=\hat{s}` if the other incoming
      parton is a b quark, :math:`|\hat{t}|` otherwise;
    - W in the initial state: :math:`\mu^2=\hat{t}\hat{u}/\hat{s}`.

  Cores with more than two final-state particles use :math:`\mu^2=\hat{s}`.
  Any other :math:`2\to2` core stops the run.


Unordered cluster histories are allowed by default in ``METS``
(``MEPS: {ALLOW_SCALE_UNORDERING: 1}``). This automatically requests the
:ref:`CCFM KFactor scheme <CCFM KFactor>`.

To disallow unordered histories, set
``MEPS: {ALLOW_SCALE_UNORDERING: 0}``. If during clustering a new smaller
scale is encountered, the previous maximal scale will be used, or
alternatively a user-defined scale specified, e.g.

.. code-block:: yaml

   MEPS:
     UNORDERED_SCALE: VAR{H_Tp2/sqr(N_FS-2)}

Clusterings onto 2->n (n>2) configurations is possible and for complicated
processes can warrant the implementation of a custom core scale, cf. :ref:`Customization`.

Occasionally, users might encounter the warning message

.. code-block:: console

   METS_Scale_Setter::CalculateScale(): No CSS history for '<process name>' in <percentage>% of calls. Set \hat{s}.

As long as the percentage quoted here is not too high, this does not pose
a serious problem. The warning occurs when - based on the current colour
configuration and matrix element information - no suitable clustering is
found by the algorithm. In such cases the scale is set to the invariant mass
of the partonic process.

One final word of caution: The ``METS`` scale scheme might be subject to changes
to enable further classes of processes for merging in the future and integration
results might thus change slightly between different Sherpa versions.


.. _Custom scale implementation:

Custom scale implementation
---------------------------


When the flexibility of the :option:`VAR` scale setter above is not sufficient,
it is also possible to implement a completely custom scale scheme within Sherpa
as C++ class plugin. For details please refer to the :ref:`Customization`
section.

.. _Predefined scale tags:

Predefined scale tags
---------------------


There exist a few predefined tags to facilitate commonly used scale
choices or easily implement a user defined scale. The same tag names are
evaluated in three places, and not every tag is available, or defined the
same way, in each of them:

* scale setters (``SCALES``, e.g. ``VAR{...}`` or ``METS{...}``), evaluated on
  the momenta of the full matrix-element configuration;
* the ``VAR`` core scale (``MEPS: {CORE_SCALE: VAR{...}}`` and
  ``MEPS: {UNORDERED_SCALE: VAR{...}}``), evaluated on the momenta of the
  clustered core process, see
  :ref:`METS scale setting with multiparton core processes`;
* ``VAR{...}`` in :ref:`Enhance_Function` and :ref:`Enhance_Observable`.

In the following table, :math:`m_\perp=\sqrt{m^2+p_\perp^2}` is the transverse
mass, sums run over final-state particles, "coloured" means strongly
interacting and "colourless" means not strongly interacting. A dash means that
the tag is not available.

.. list-table::
   :header-rows: 1
   :widths: 14 30 30 26

   * - Tag
     - Scale setters
     - ``VAR`` core scale
     - Enhance function/observable
   * - ``H_T2``
     - :math:`(\sum p_\perp)^2`
     - same
     - same
   * - ``H_TM2``
     - :math:`(\sum m_\perp)^2`
     - same
     - same
   * - ``hH_T2``
     - :math:`(\sum_\text{coloured} p_\perp)^2`
     - same
     - --
   * - ``hH_TM2``
     - :math:`(\sum_\text{coloured} m_\perp)^2`
     - same
     - --
   * - ``H_Tp2``
     - :math:`(m_{\perp,\ell\ell}+\sum_\text{others} p_\perp)^2`, exactly two
       final-state leptons required
     - :math:`(m_{\perp,\text{colourless}}+\sum_\text{coloured} p_\perp)^2`
     - as core scale
   * - ``H_TMp2``
     - :math:`(m_{\perp,\ell\ell}+\sum_\text{others} m_\perp)^2`, exactly two
       final-state leptons required
     - :math:`(m_{\perp,\text{colourless}}+\sum_\text{coloured} m_\perp)^2`
     - as core scale
   * - ``P_SUM``
     - :math:`\sum p` (four-vector)
     - --
     - same
   * - ``P_TM2``
     - :math:`(\prod_\text{massive} m_\perp)^{2/n}`
     - --
     - --
   * - ``N_FS``
     - --
     - number of final-state particles
     - --
   * - ``MU_F2``, ``MU_R2``, ``MU_Q2``, ``MU_n2``
     - ``METS``, ``FASTJET``
     - --
     - --
   * - ``H_TY2``, ``DH_Tp2``, ``DH_Tln2``
     - yes
     - --
     - --
   * - ``p[n]``
     - yes
     - yes
     - yes

Here :math:`m_{\perp,\ell\ell}` is the transverse mass of the lepton pair and
:math:`m_{\perp,\text{colourless}}` that of the sum of all colourless
final-state particles; for a lepton pair produced with partons both
definitions agree. The individual tags are:

:option:`p[n]`
  Access to the four momentum of the nth particle. The initial state
  particles carry n=0 and n=1, the final state momenta start from
  n=2. Their ordering is determined by Sherpa's internal particle
  ordering and can be read e.g.  from the process names displayed at
  run time. Please note, that when building jets out of the final
  state partons first, e.g. through the ``FASTJET`` scale setter,
  these parton momenta will be replaced by the jet momenta ordered in
  transverse momenta. For example the process u ub -> e- e+ G G will
  have the electron and the positron at positions ``p[2]`` and
  ``p[3]`` and the gluons on positions ``p[4]`` and ``p[5]``. However,
  when finding jets first, the electrons will still be at ``p[2]`` and
  ``p[3]`` while the harder jet will be at ``p[4]`` and the softer one
  at ``p[5]``.

  The sign of the incoming momenta ``p[0]`` and ``p[1]`` depends on where the
  expression is evaluated. The ``METS``, ``VBF``, ``E_Gamma``, ``MINLO`` and
  ``FASTJET`` scale setters, the ``VAR`` core scale and the ``FASTJET`` enhance
  observable use negative incoming momenta (all momenta outgoing), while the
  ``VAR`` scale setter and ``VAR{...}`` in enhance functions and observables
  use positive ones. For example, with the
  incoming lepton at ``p[0]`` and the scattered lepton at ``p[2]``,
  ``Abs2(p[2]-p[0])`` is :math:`+Q^2` in ``METS{...}`` but :math:`-Q^2` in
  ``VAR{...}``.

:option:`H_T2`
  Square of the scalar sum of the transverse momenta of
  all final state particles.

:option:`H_TM2`
  Square of the scalar sum of the transverse masses
  :math:`\sqrt{m^2+p_\perp^2}` of all final state particles, i.e. contrary to
  ``H_T2`` ``H_TM2`` takes particle masses into account.

:option:`hH_T2`
  Square of the scalar sum of the transverse momenta of
  all QCD final state particles.

:option:`hH_TM2`
  Square of the scalar sum of the transverse masses
  :math:`\sqrt{m^2+p_\perp^2}` of all QCD final state particles, i.e. the
  analogue of ``H_TM2`` for ``hH_T2``. For massive coloured particles, e.g.
  heavy quarks, it stays above the sum of their masses at low transverse
  momentum.

:option:`H_TY2(<factor>,<exponent>)`
  Square of the scalar sum of the transverse momenta of all final state particles
  weighted by their rapidity distance from the final state boost vector. Thus,
  takes the form

  .. code-block:: latex

     H_T^{(Y)} = sum_i pT_i exp [ fac |y-yboost|^exp ]

  Typical values to use would by ``0.3`` and ``1``.

:option:`H_Tp2`
  Intended for lepton-pair production in association with jets, implements

  .. code-block:: latex

     H_T' = sqrt(m_ll^2 + pT(ll)^2) + sum_i pT_i (i not l)

  i.e. the transverse mass of the lepton pair plus the scalar sum of the
  transverse momenta of all other final-state particles, as used for W/Z+jets
  calculations. In scale setters, the lepton pair consists of the two
  final-state leptons (charged leptons or neutrinos), and the run stops if
  the process does not have exactly two. In the ``VAR`` core scale and in
  enhance functions and observables, the transverse mass of the sum of all
  colourless final-state particles is used, and the sum runs over the
  coloured ones; for a lepton pair produced with partons this is the same.

:option:`H_TMp2`
  As ``H_Tp2``, but with the transverse masses
  :math:`\sqrt{m^2+p_\perp^2}` instead of the transverse momenta of the other
  final-state particles.

:option:`P_SUM`
  Sum of the four-momenta of all final-state particles, a four-vector; for
  example ``Abs2(P_SUM)`` is the squared partonic centre-of-mass energy.

:option:`N_FS`
  Number of final-state particles of the core process. Only available in the
  ``VAR`` core scale, e.g. ``UNORDERED_SCALE: VAR{H_Tp2/sqr(N_FS-2)}``.

:option:`DH_Tp2(<recombination-method>,<dR>)`
  Implements a version of ``H_Tp2`` which dresses charged particles first.
  The only implemented ``<recombination-method>`` is ``Cone``, which
  recombines each photon with the nearest charged particle within ``<dR>``.
  Any other method, or a missing ``<dR>``, is rejected at the first
  evaluation. The cone size can be set per charged-particle flavour by appending
  ``<kf>,<dR>`` pairs, e.g. ``DH_Tp2(Cone,0.1,13,0.2)``.

:option:`DH_Tln2(<recombination-method>,<dR>)`
  Square of the scalar sum of the transverse momenta of the charged leptons
  plus the transverse momentum of the sum of all neutrinos (the missing
  transverse momentum), with charged particles dressed first. The arguments
  are as for ``DH_Tp2``.

:option:`TAUB`
  Not available: evaluating it stops the run with an error. Earlier versions
  returned ``P_SUM`` instead of a beam thrust; Sherpa provides no beam-thrust
  scale tag.

:option:`P_TM2`
  Square of the geometric mean of the transverse masses of all massive
  final-state particles. "Massive" refers to the masses used in the matrix
  element, so the particles included depend on the ``MASSIVE`` settings, e.g.
  b quarks only count in a scheme with massive b quarks. Using the tag for a
  process without a massive final-state particle stops the run with an error.

:option:`MU_F2, MU_R2, MU_Q2`
  Tags holding the values of the factorisation, renormalisation scale and
  resummation scale determined through backwards clustering in the
  ``METS`` scale setter.

:option:`MU_22, MU_32, ..., MU_n2`
  Tags holding the nodal values of the jet clustering in the ``FASTJET``
  scale setter, cf. :ref:`Scale setters`.




All of those objects can be operated upon by any operator/function known
to the :ref:`Interpreter`.

.. _Scale schemes for NLO calculations:

Scale schemes for NLO calculations
----------------------------------


For next-to-leading order calculations it must be guaranteed that the scale is
calculated separately for the real correction and the subtraction terms,
such that within the subtraction procedure the same amount is subtracted
and added back. Starting from version 1.2.2 this is the case for all
scale setters in Sherpa. Also, the definition of the scale must be
infrared safe w.r.t. to the radiation of an extra parton. Infrared safe
(for QCD-NLO calculations) are:


* any function of momenta of NOT strongly interacting particles

* sum of transverse quantities of all partons (e.g. ``H_T2``)

* any quantity referring to jets, constructed by an IR safe
  jet algorithm, see below.


Not infrared safe are

* any function of momenta of specific partons
* for processes with hadrons in the initial state: any quantity that depends on parton momenta along the beam axis, including the initial state partons itself.

Since the total number of partons is different for different pieces of
the NLO calculation any explicit reference to a parton momentum will
lead to an inconsistent result.

.. _Explicit scale variations:

Explicit scale variations
-------------------------

The (nominal) factorisation and renormalisation scales
in the fixed-order matrix elements can be scaled explicitly
simply by introducing a prefactor into the scale definition, e.g.

.. code-block:: yaml

   SCALES: VAR{0.25*H_T2}{0.25*H_T2}

for setting both the renormalisation and factorisation scales to
H_T/2.

However, to calculate several variations in a single event generation run,
you need to use :ref:`On-the-fly event weight variations`.
See the instructions given there
to find out how to vary factorisation and
renormalisation scale factors on-the-fly,
both in the matrix element and in the parton shower.

The starting scale of the parton shower resummation
in a ME+PS merged sample, ``MU_Q2``,
can at the moment not be varied on-the-fly.
To change the (nominal) starting scale explicitly,
a scale factor can be introduced
in the third argument of the METS scale setter:

.. code-block:: yaml

   SCALES: METS{MU_F2}{MU_R2}{4.0*MU_Q2}


.. _COUPLINGS:

COUPLINGS
=========

.. index:: COUPLINGS

Within Sherpa, strong and electroweak couplings can be computed at any scale
specified by a scale setter (cf. :ref:`SCALES`). The :option:`COUPLINGS` tag
links the argument of a running coupling to one of the respective scales.
This is better seen in an example. Assuming the following input

.. code-block:: yaml

   SCALES: VAR{...}{PPerp2(p[2])}{Abs2(p[2]+p[3])}
   COUPLINGS:
     - "Alpha_QCD 1"
     - "Alpha_QED 2"

Sherpa will compute any strong couplings at scale one,
i.e. ``PPerp2(p[2])`` and electroweak couplings at scale two,
i.e. ``Abs2(p[2]+p[3])``.  Note that counting starts at zero.

.. _KFACTOR:

KFACTOR
=======

.. index:: KFACTOR

This parameter specifies how to evaluate potential K-factors in the hard
process. This is equivalent to the :option:`COUPLINGS` specification of Sherpa
versions prior to 1.2.2. To list all available
K-factors, the tag ``SHOW_KFACTOR_SYNTAX: 1`` can be specified
on the command line. Currently available options are

:option:`None`
  No reweighting

:option:`VAR`
  Couplings specified by an additional parameter in a form which is understood
  by the internal interpreter, see :ref:`Interpreter`. The tags :kbd:`Alpha_QCD`
  and :kbd:`Alpha_QED` serve as links to the built-in running coupling implementation.

  If for example the process ``g g -> h g`` in effective theory is computed,
  one could think of evaluating two powers of the strong coupling at the Higgs mass scale
  and one power at the transverse momentum squared of the gluon.
  Assuming the Higgs mass to be 125 GeV, the corresponding reweighting would read

  .. code-block:: yaml

     SCALES:    VAR{...}{PPerp2(p[3])}
     COUPLINGS: "Alpha_QCD 1"
     KFACTOR:   VAR{sqr(Alpha_QCD(sqr(125))/Alpha_QCD(MU_12))}

  As can be seen from this example, scales are referred to as :kbd:`MU_<i>2`,
  where :kbd:`<i>` is replaced with the appropriate number.
  Note that counting starts at zero.

.. _CCFM KFactor:

:option:`CCFM`
  Requires the :ref:`METS <METS scale setting with multiparton core processes>`
  scale and is automatically requested by this scale if
  :ref:`ALLOW_SCALE_UNORDERING <METS scale setting with multiparton core processes>`
  is enabled. Implements the non-Sudakov factors from
  :cite:`Ciafaloni:1987ur,Catani:1989yc`.

It is possible to implement a dedicated K-factor scheme within Sherpa.
For advice on this topic please contact the authors, :ref:`Authors`.

.. _METS_BBAR_MODE:

METS_BBAR_MODE
==============

.. index:: METS_BBAR_MODE

This parameter governs how the local K-factor applied to the
higher-multiplicity LO matrix element that are merged on top
of NLO matrix elements is calculated :cite:`Hoeche2014rya`.
The following options exist

:option:`None`
  The K factor disabled.

:option:`Enabled`
  The K factor is applied.

:option:`LowestMulti`
  While the local K-factor is computed on the basis of the
  highest multiplicity available at NLO accuracy, this setting
  instead causes it to be computed by the lowest-multiplicity
  configuration that is arrived at after clustering the final state.
  Computed in this way, the local K-factor is much cheaper to compute,
  but might miss some dynamical phase-space dependence it may otherwise
  have.

:option:`ExclCluster`
  The local K factor is calculated not using the cluster sequence
  determined by the METS scale setter, but instead a new cluster
  sequence is computed using QCD splittings only, ensuring that in
  an MEPS@NLO QCD multijet merged sample the local K-factor is
  always computed by the highest multiplicity available at NLO.

All settings options can be applied concurrently by simply
combining them in the string passed.
The default setting is ``Enabled+ExclCluster``.

.. _YUKAWA_MASSES:

YUKAWA_MASSES
=============

.. index:: YUKAWA_MASSES

This parameter specifies whether the Yukawa couplings are evaluated
using running or fixed quark masses: ``YUKAWA_MASSES: Running`` is the
default since version 1.2.2 while ``YUKAWA_MASSES: Fixed`` was the
default until 1.2.1.

.. _Dipole subtraction:

Dipole subtraction
==================

.. index:: NLO_SUBTRACTION_MODE
.. index:: ALPHA
.. index:: ALPHA_FF
.. index:: ALPHA_FI
.. index:: ALPHA_IF
.. index:: ALPHA_II
.. index:: KAPPA
.. index:: NF_GSPLIT
.. index:: AMIN
.. index:: LIST

There is one general switch that governs the behaviour of the
Catani-Seymour subtraction :cite:`Catani1996vz` as implemented
in Sherpa :cite:`Gleisberg2007md,Schonherr2017qcj`.
`NLO_SUBTRACTION_MODE` defines which type of divergences will
be subtracted (both off the virtual and real amplitudes).
Options are:

:option:`QCD`
  Only QCD infrared divergences will be subtracted.
  This is the default as most users will be familiar with this
  setting corresponding to the abilities of older Sherpa
  versions.

:option:`QED`
  Only QED infrared divergences will be subtracted.

:option:`QCD+QED`
  All Standard Model infrared divergences will be subtracted.

Further, the following list of parameters can be used to optimise
the performance of the dipole subtraction.  These dipole
parameters are specified as subsettings to the ``DIPOLES`` setting,
like this:

.. code-block:: yaml

   DIPOLES:
     ALPHA: <alpha>
     NF_GSPLIT: <nf>
     # other dipole settings ...

The following parameters can be customised:

:option:`SCHEME`
  Defines the finite parts of the splitting functions used.
  Options are:

  `CS`,
  this is the standard Catani-Seymour subtraction definition
  of the splitting functions. This is the default for fixed-order
  calculations.

  `Dire`,
  this selects the modified splitting functions used in the Dire
  dipole shower. It is the default for MC@NLO calculations matching
  to Dire.

  `CSS`,
  this selects the modified splitting functions used in the CSS
  parton shower. It is the default for MC@NLO calculations matching
  to the CSS.

:option:`ALPHA`
  Specifies a dipole cutoff in the nonsingular region :cite:`Nagy2003tz`.
  Changing this parameter shifts contributions from the subtracted real
  correction piece (RS) to the piece including integrated dipole terms (I),
  while their sum remains constant. This parameter can be used to optimize
  the integration performance of the individual pieces.
  Also the average calculation time for the subtracted real correction
  is reduced with smaller choices of "ALPHA" due to the (on average)
  reduced number of contributing dipole terms. For most processes
  a reasonable choice is between 0.01 and 1 (default). See also
  :ref:`Choosing DIPOLES ALPHA`

:option:`ALPHA_FF, ALPHA_FI, ALPHA_IF, ALPHA_II`
  Specifies the above dipole alpha only for FF, FI, IF, or II dipoles, respectively.

:option:`AMIN`
  Specifies the cutoff of real correction terms in the infrared region
  to avoid numerical problems with the subtraction. The default is 1.e-8.

:option:`NF_GSPLIT`
  Specifies the number of quark flavours that are produced from
  gluon splittings. This number must be at least the number of massless
  flavours (default). If this number is larger than the number of massless
  quarks the massive dipole subtraction :cite:`Catani2002hc` is employed.

:option:`KAPPA`
  Specifies the kappa-parameter in the massive dipole subtraction formalism
  :cite:`Catani2002hc`. The default is 2.0/3.0.

:option:`LIST`
  If set to 1 all generated dipoles will be listed for all generated processes.


.. _IGNORE_VANISHING_PROCESSES:

IGNORE_VANISHING_PROCESSES
==========================

.. index:: IGNORE_VANISHING_PROCESSES

This parameter instructs Sherpa to disregard formal warnings when a subprocess
of a process group (processes specified using containers) possesses valid 
amplitudes, but it's contribution to the cross section is zero as the interference 
between every pair of amplitudes vanishes, usually due to the properties of 
the colour matrix. This usually happens for subleading contributions encountered
in NLO EW calculations where amplitudes of two different orders are interfered.

