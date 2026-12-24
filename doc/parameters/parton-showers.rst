.. _Shower Parameters:

**************
Parton showers
**************

The following parameters are used to steer the shower setup.

.. contents::
   :local:

.. _SHOWER_GENERATOR:

SHOWER_GENERATOR
================

There are two shower generators in Sherpa, :option:`Dire` (default)
and :option:`CSS`. See the module summaries in :ref:`Basic structure`
for details about these showers.

Other shower modules are in principle supported and more choices will
be provided by Sherpa in the near future.  To list all available
shower modules, the tag ``SHOW_SHOWER_GENERATORS: 1`` can be specified
on the command line.

``SHOWER_GENERATOR: None`` switches parton showering off completely.
However, even in the case of strict fixed order calculations, this
might not be the desired behaviour as, for example, then neither the
METS scale setter, cf. :ref:`SCALES`, nor Sudakov rejection weights
can be employed.  To circumvent when using the Dire or CS Shower see
:ref:`Sherpa Shower options`.

.. _JET_CRITERION:

JET_CRITERION
=============

This option uses the value for ``SHOWER_GENERATOR`` as its default.
Correspondingly, the only natively supported options in Sherpa are
:option:`CSS` and :option:`Dire`. The corresponding jet criterion is
described in :cite:`Hoeche2009rj`. A custom jet criterion, tailored to
a specific experimental analysis, can be supplied using Sherpa's
plugin mechanism.

.. _MASSIVE_PS:

MASSIVE_PS
==========

This option instructs Sherpa to treat certain partons as massive in
the shower, which have been considered massless by the matrix element.
The argument is a list of parton flavours, for example
:option:`MASSIVE_PS: [4, 5]`, if both c- and b-quarks are to be
treated as massive.

.. _MASSLESS_PS:

MASSLESS_PS
===========

When hard decays are used, Sherpa treats all flavours as massive in
the parton shower. This option instructs Sherpa to treat certain
partons as massless in the shower nonetheless. The argument is a list
of parton flavours, for example :option:`MASSLESS_PS: [1, 2, 3]`, if
u-, d- and s-quarks are to be treated as massless.

.. _Sherpa Shower options:

Sherpa Shower options
=====================

.. index:: KIN_SCHEME
.. index:: IS_PT2MIN
.. index:: FS_PT2MIN
.. index:: IS_AS_FAC
.. index:: FS_AS_FAC
.. index:: MAXEM
.. index:: CKKW_VETO_EXTRA_PARTONS

Sherpa's default shower module is based on :cite:`Schumann2007mg`.  A
new ordering parameter for initial state splitters was introduced in
:cite:`Hoeche2009rj` and a novel recoil strategy for initial state
splittings was proposed in :cite:`Hoeche2009xc`.  The recoil strategy for dipoles with initial-state
emitter and final-state spectator can be changed for systematics
studies. Setting :option:`SHOWER:KIN_SCHEME: 0` (default) corresponds to using the
recoil scheme proposed in :cite:`Hoeche2009xc`, while
:option:`SHOWER:KIN_SCHEME: 1` enables the original recoil
strategy.  The lower cutoff of the shower evolution can be set via
:option:`SHOWER:FS_PT2MIN` and :option:`SHOWER:IS_PT2MIN` for final and
initial state shower, respectively.  Note that this value is specified
in GeV^2. Scale factors for the evaluation of the strong coupling in
the parton shower are given by :option:`SHOWER:FS_AS_FAC` and
:option:`SHOWER:IS_AS_FAC`. They multiply the ordering parameter, which
is given in units of GeV^2.

Setting :option:`SHOWER:MAXEM: <N>` forces the CS Shower to truncate its
evolution at the Nth emission. Note that in this case not all of the
Sudakov weights might be computed correctly. On the other hand, the
use of CS Shower in the METS scale setter is not affected,
cf. :ref:`SCALES`.

For LO CKKW production with CSS, ``SHOWER: {CKKW_VETO_EXTRA_PARTONS: true}``
rejects an event when the shower generates an additional outgoing QCD parton,
including in the highest matrix-element multiplicity and below the merging
cut. It also rejects shower splittings that emit a quarkonium or change a
quarkonium flavour, and discrete gluon-to-octet transitions. Enabled
quarkonium shower kernels contribute to the no-emission probability.
The shower runs to its usual cutoffs on events with no vetoed branchings.
The merging cut continues to separate the matrix-element multiplicities.
The default is ``false``.

The parton shower coupling scales, PDF scales and PDF themselves
can be varied on-the-fly, along with the on-the-fly variations
of the corresponding matrix element parameters.
See :ref:`On-the-fly event weight variations`
to find out how specify the variations
and enable them in the shower.

Most parton showers available in Sherpa allow the same options.
These options are specified as follows:

.. code-block:: yaml

   SHOWER:
     KIN_SCHEME: <scheme>
     IS_AS_FAC: <factor>
     # other shower settings ...

When the parton shower is used for MC@NLO matching, the options
can be set differently. They are then specified as follows:

.. code-block:: yaml

   MC@NLO:
     IS_AS_FAC: <factor>
     # other shower settings ...

.. _CS Shower options:

CS Shower options
=================

.. index:: EW_MODE
.. index:: MASS_THRESHOLD
.. index:: EVOLUTION_SCHEME
.. index:: SCALE_SCHEME
.. index:: FORCED_IS_QUARK_SPLITTING
.. index:: FORCED_SPLITTING_GLUON_SCALING
.. index:: IS_PT2MIN
.. index:: FS_PT2MIN
.. index:: QED_IS_PT2MIN
.. index:: QED_FS_PT2MIN

By default, only QCD splitting functions are enabled in the CS shower.
If you also want to allow for photon emission from fermions/scalars
and photon splittings, you can enable them
by using :option:`SHOWER:EW_MODE: true` or :option:`SHOWER:EW_MODE: all`.
If you only want to allow photon emissions and not photon splittings,
use :option:`SHOWER:EW_MODE: photons`.
Note, that if you have leptons
in your matrix-element final state, they are by default treated by a
soft photon resummation as explained in :ref:`QED Corrections`. To
avoid double counting, this has to be disabled as explained in that
section.

The evolution variable of the CS shower can be changed using
:option:`SHOWER:EVOLUTION_SCHEME`. Several options are currently implemented:

:option:`0`
  transverse momentum ordering

:option:`1`
  modified transverse momentum ordering.

:option:`2`
  like `0` but parton masses taken into account

:option:`3`
  like `1` but parton masses taken into account

:option:`20`
  like `0` but parton masses taken into account only for g->QQ

:option:`30`
  like `1` but parton masses taken into account only for g->QQ

The scale can be set differently for final- and initial-state shower.
The two values are combined as `FS+100*IS`, where `FS` is the choice
for the final state, and `IS` is the choice for the initial state.
The scale at which the strong coupling for shower splittings
is evaluated can be chosen with
:option:`SHOWER:SCALE_SCHEME`:

The default is ``14`` (2 + 4 + 8). Each flag selects the shower evolution
scale for the indicated splitting in place of its virtuality-based scale.
The initial-state descriptions follow backward evolution.

:option:`1`
  Final-state gluon splitting into a quark-antiquark pair.

:option:`2`
  Initial-state quark evolving back to a gluon.

:option:`4`
  Initial-state gluon evolving back to a quark.

:option:`8`
  Initial-state gluon evolving back to a gluon.

Additionally,
the CS shower allows to disable splittings at scales below the
on-shell mass of heavy quarks. The upper limit for the corresponding
heavy quark mass is set using :option:`SHOWER:MASS_THRESHOLD`.

Likewise, by default the CS shower forces heavy quarks to be produced 
from gluon splittings below their mass threshold. This behaviour can 
be steered using :option:`SHOWER:FORCED_IS_QUARK_SPLITTING`.
Its precise kinematics are governed by :option:`SHOWER:FORCED_SPLITTING_GLUON_SCALING`.

The infrared cutoffs of the shower are controlled with the four
options :option:`SHOWER:IS_PT2MIN`, :option:`SHOWER:FS_PT2MIN`,
:option:`SHOWER:QED_IS_PT2MIN` and :option:`SHOWER:QED_FS_PT2MIN`.
The default initial-state QCD cutoff is 3 GeV$^2$ and the final-state
QCD cutoff is 1 GeV$^2$. For QED emissions, the initial-state cutoff
is $10^{-4}$ GeV$^2$ and the final-state cutoff is $10^{-6}$ GeV$^2$.

The QED shower has a reduced-spectator scheme for photon emissions, in
which charged particles are paired up with their
opposite-sign-same-flavour partner with the minimum dipole mass.
This option is on by default (:option:`SHOWER:QED_SPECTATOR_SCHEME: One`)
but can be disabled with :option:`SHOWER:QED_SPECTATOR_SCHEME: All`, which
will allow all dipoles (including negatively-weighted dipoles) to contribute.

QED Parton Shower for Lepton-Lepton Collisions
==============================================

To use the QED parton shower to calculate ISR and/or FSR at $e^+e^-$ colliders,
the electron structure function must be switched on (:option:`PDF_SET: PDFe`).

For ISR, the setting :option:`SHOWER:PDF_MIN_X` must be set to `0.1` (default `0.01`)
to obtain the correct soft radiation pattern 

.. _MC@NLO options:

MC@NLO options
==============

.. index:: B_MODE

It is possible to integrate the BVI part (cf. :ref:`NLO_Part`) of an 
MC@NLO calculation as one process or as separate B and VI processes,
which can have consequences for convergence, however the optimal choice
is process-dependent. This behaviour is controlled by 
:Option:`MC@NLO:B_MODE` and has the following options:

:option:`Separate`
  separate B and VI processes. If there are multiple NLO corrections 
  (cf. :ref:`NLO_Order`), there is one VI process for each.

:option:`QCD`
  combined QCD BVI process. EW VI, if calculated, is a separate process

:option:`EW`
  combined EW BVI process. QCD VI, if calculated, is a separate process

:option:`Default`
  equivalent to :option:`QCD` or :option:`EW`, as appropriate, 
  for a single NLO correction and :option:`Separate` if there is more than one

CS shower debugging
===================

For CS shower debugging, :option:`SHOWER:FIXED_ALPHAS` (default ``-1`` for
running coupling) can be set to a nonnegative constant. The CS shower
then uses this alpha_s value,
with its usual colour factors, in all QCD splitting kernels and their
veto bounds.
This mode bypasses coupling scale shifts and renormalisation counterterms;
alternative shower couplings used for reweighting also retain this
constant. Discrete octet transitions still evaluate the running coupling
directly. Matrix-element couplings and PDFs are unaffected.

For CS shower debugging, :option:`SHOWER:DISABLE_PDF_RESCALING` (default
``false``) removes the PDF ratios from positive-scale evaluations of the
shower splittings and from gluon-to-octet transitions with an initial-state
spectator. Beam momentum limits and hard-process PDFs are unchanged.
Some ordinary shower proposals still query PDFs.

For fixed PDF-scale tests, set ``SHOWER: FIXED_PDF_SCALE2`` to a finite
positive scale squared in GeV squared. The default ``-1`` retains the
normal evolution-scale prescription. This shared setting controls PDF
evaluation in all CSS splitting kernels, octet transitions and PDF-aware
proposals. The shower factorization-scale multiplier still applies.
For ordinary splittings, shower factorization-scale variations also
multiply the fixed scale.
Couplings, evolution variables, cutoffs and hard-process PDFs are unchanged.

.. _Quarkonium options in CSS:

Quarkonium options in CSS
============================


``SHOWER: ENABLE_QUARKONIA`` controls the registration branches below.
Its default is ``-1``, which keeps this feature disabled.
Production denotes the quarkonium-emission kernels; transitions denote
one-gluon-to-octet threshold conversions; octet radiation denotes gluon
emission from an existing octet.

.. warning::

   Quarkonium production is experimental. In modes ``0``, ``2``, ``3`` and
   ``5``, the final-final (FF) gluon fragmentation kernels and the FF and
   final-initial (FI) quark fragmentation kernels use Jacobians derived
   for final-state evolution scheme 0. The default ``3030`` selects scheme
   30 for both initial and final states. This can affect rates and
   distributions. In fixed-coupling tests without PDF rescaling, some FI
   quark fragmentation kernels exceeded their veto bounds with scheme 30.

   For a comparison, ``SHOWER: EVOLUTION_SCHEME: 3000`` selects scheme 0
   for all final-state splittings, including ordinary QCD, and retains
   scheme 30 for initial-state splittings. Check sensitivity to
   ``SHOWER: FS_PT2MIN`` and validate the fragmentation rate and momentum
   distribution before using these kernels for quantitative predictions.

.. list-table:: Quarkonium registration modes
   :header-rows: 1
   :widths: 12 88

   * - Value
     - Registrations requested by the mode
   * - ``0``
     - Production, transitions and octet radiation
   * - ``1``
     - Transitions
   * - ``2``
     - Production
   * - ``3``
     - Production and transitions
   * - ``4``
     - Transitions and octet radiation
   * - ``5``
     - Production and octet radiation
   * - Other values
     - Disabled


For octet-transition validation, the following opt-in settings are available:

* ``SHOWER: OCTET_TRANSITION_TOPOLOGY`` selects ``ALL`` (default), ``FF``
  or ``FI`` spectator connections for gluon-to-octet transitions. It does
  not restrict quarkonium production splittings.
* ``SHOWER: OCTET_TRANSITION_DECOUPLE_MASS_SCALE`` (default ``false``)
  offers a transition below its mass threshold when the original connection
  starts below that threshold. The offer is placed immediately below the
  original starting boundary and is not repeated after scale resets.
  Physical recoil, PDF support and shower stopping boundaries still apply.
* ``SHOWER: OCTET_TRANSITION_DIAGNOSTICS`` (default ``false``) prints
  transition-window and eligibility diagnostics without additional random
  draws or PDF evaluations.

* ``SHOWER: OCTET_TRANSITION_V2_CORRECTION`` (default ``false``) multiplies
  the transition exponent by ``1 - (11/6) * v8_2``. The separate setting
  ``QUARKONIA: v8_2`` defaults to ``0.21``.
* ``QUARKONIA: Enhance`` (default ``1``) multiplies the transition exponent
  for biased sampling. Use a finite positive value. The shower compensates
  the weights for both conversion and survival.

For a gluon-to-octet transition with an initial-state spectator, the
default PDF scale squared is the octet mass squared plus the converting
gluon's transverse momentum squared. As for ordinary splittings,
``SHOWER: FIXED_PDF_SCALE2`` replaces this scale and ``SHOWER: PDF_FAC``
multiplies the resulting squared scale. Discrete transitions do not
contribute to on-the-fly shower scale variation weights.

Use ``SHOWER: QUARKONIA_PRODUCTION_TOPOLOGY`` to restrict quarkonium
production splittings by emitter and spectator type. The values
``FF``, ``FI``, ``IF`` and ``II`` select individual topologies.
``FINAL`` selects final-state emitters (FF and FI), and ``INITIAL``
selects initial-state emitters (IF and II). The default ``ALL``
registers all available production topologies.

For VV1S0 and VV3P0/1/2 II splittings with massless incoming legs, PDF rescaling uses
the mapped incoming fraction ``(1-M^2/Q^2)*eta/z``. The x-weighted PDF
ratio is divided by ``1-M^2/Q^2`` to preserve the sampled-z measure.
The same correction enters the veto bound and PDF variations. Other
kernels and massive incoming legs retain their existing prescription.


CS shower enhancement
=====================

Use ``SHOWER: ENHANCE`` for a constant enhancement or
``SHOWER: ENHANCE_FUNCTION`` for a factor that depends on the trial
kinematics. Both settings default to empty lists. The latter accepts ``VAR{expression}`` with an optional
``|minimum|maximum`` range. For example::

   SHOWER:
     ENHANCE_FUNCTION:
       - ['S{G}{G}{chi(c0)(1P)}', 'VAR{1+99*pow(z,8)}|1|100']

The expression can use the following trial variables:

* ``z`` and ``y`` are the splitting fraction and dipole variable.
* ``x`` is the incoming spectator's momentum fraction for FI and the
  incoming emitter's fraction for IF and II. It is zero for FF.
* ``t`` is the squared evolution scale in GeV squared.
* ``Q2`` is the dipole invariant mass squared for FF and II, or the
  negative of the squared momentum transfer for FI and IF, in GeV squared.

The constants ``M_PI`` and ``M_E`` are available. Hard-event momenta
``p[i]`` are unavailable.

The upper range limit sets the proposal bound for the splitting and
overrides any matching ``ENHANCE`` entry, including zero. Without range
limits, supply the bound through ``ENHANCE``.

The shower clamps the function to its specified range before applying
``QCD_ENHANCE`` or ``QED_ENHANCE``. The applicable global factor multiplies
both the local value b and the proposal bound B. Both global factors
default to one. For example, with
``QCD_ENHANCE: 2`` the function above gives b between 2 and 200 and
B = 200. Both the original and combined bounds must be finite and at
least one. The combined local value must be finite and satisfy 0 < b <= B.

Trial acceptance uses b/B times the usual kernel-to-overestimate ratio.
Accepted trials carry 1/b and rejected trials carry the corresponding
physical-to-biased survival correction. Both corrections enter the shower
weights, including spectator competition. A sharply localized enhancement
may generate many rejected trials.
