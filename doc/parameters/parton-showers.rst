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
splittings was proposed in :cite:`Hoeche2009xc`.  While the ordering
variable is fixed, the recoil strategy for dipoles with initial-state
emitter and final-state spectator can be changed for systematics
studies. Setting :option:`SHOWER:KIN_SCHEME: 0` corresponds to using the
recoil scheme proposed in :cite:`Hoeche2009xc`, while
:option:`SHOWER:KIN_SCHEME: 1` (default) enables the original recoil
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

By default, only QCD splitting functions are enabled in the CS shower.
If you also want to allow for photon splittings, you can enable them
by using :option:`SHOWER:EW_MODE: true`. Note, that if you have leptons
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

The default is to evaluate the strong coupling at the transverse momentum
in the parton splitting. Gluon splittings into quarks in the final state
are evaluated at the virtuality of the gluon, as are branchings into
a soft t-channel gluon in the initial state. Options are additive.

:option:`0`
  default

:option:`1`
  evaluate final-state gluon splitting into quarks at the transverse momentum

:option:`2`
  evaluate initial-state quark to gluon splittings at the transverse momentum

:option:`20`
  evaluate initial-state gluon splitting into soft t-channel gluons at the transverse momentum

Additionally,
the CS shower allows to disable splittings at scales below the
on-shell mass of heavy quarks. The upper limit for the corresponding
heavy quark mass is set using :option:`SHOWER:MASS_THRESHOLD`.

Likewise, by default the CS shower forces heavy quarks to be produced 
from gluon splittings below their mass threshold. This behaviour can 
be steered using :option:`SHOWER:FORCED_IS_QUARK_SPLITTING`.
Its precise kinematics are governed by :option:`SHOWER:FORCED_SPLITTING_GLUON_SCALING`.

For testing purposes, :option:`SHOWER:FIXED_ALPHAS` can be set to a nonnegative
constant. The CS shower then uses this alpha_s value,
with its usual colour factors, in all QCD splitting kernels and their
veto bounds.
This mode bypasses coupling scale shifts and renormalisation counterterms;
alternative shower couplings used for reweighting also retain this
constant. Matrix-element couplings and PDFs are unaffected. 

For CS shower debugging, :option:`SHOWER:DISABLE_PDF_RESCALING` (default
``false``) removes the PDF ratios from positive-scale evaluations of the
shower splitting. Overestimates, beam momentum limits and
hard-process PDFs are unchanged. 

``SHOWER: ENABLE_QUARKONIA`` controls the registration branches below.
Its default is ``99``, which skips the switch-controlled registrations.
Production denotes the quarkonium-emission kernels; transitions denote
one-gluon-to-octet threshold conversions; octet radiation denotes gluon
emission from an existing octet.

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
   * - Other values (including ``99``)
     - No switch-controlled registrations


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

For gluon-to-octet transitions, ``SHOWER: OCTET_TRANSITION_V2_CORRECTION``
(default ``false``) applies the relative-v-squared factor to the physical transition exponent.


Transition PDFs normally use the converting gluon's beam transverse
momentum squared. ``SHOWER: FIXED_PDF_SCALE2`` overrides that scale as
well as the scales used by ordinary splittings. The PDF-disabling debug
option above applies to ordinary splittings, not discrete transitions.

Use ``SHOWER: QUARKONIA_PRODUCTION_TOPOLOGY`` to restrict quarkonium
production splittings by emitter and spectator type. The values
``FF``, ``FI``, ``IF`` and ``II`` select individual topologies.
``FINAL`` selects final-state emitters (FF and FI), and ``INITIAL``
selects initial-state emitters (IF and II). The default ``ALL``
registers all available production topologies.

For fixed PDF-scale tests, set ``SHOWER: FIXED_PDF_SCALE2`` to a finite
positive scale squared in GeV squared. The default ``-1`` retains the
normal evolution-scale prescription. This shared setting controls PDF
evaluation in all CSS splitting kernels, octet transitions and PDF-aware
proposals. The shower factorization-scale multiplier still applies;
shower factorization-scale variations multiply the fixed scale as well.
Couplings, evolution variables, cutoffs and hard-process PDFs are unchanged.


For VV1S0 and VV3P0/1/2 II splittings with massless incoming legs, PDF rescaling uses
the mapped incoming fraction ``(1-M^2/Q^2)*eta/z``. The x-weighted PDF
ratio is divided by ``1-M^2/Q^2`` to preserve the sampled-z measure.
The same correction enters the veto bound and PDF variations. Other
kernels and massive incoming legs retain their existing prescription.

For fixed-scale VV1S0 IF and II tests with PDF rescaling enabled,
``SHOWER: VV1S0_IF_PDF_PROPOSAL: true`` and
``VV1S0_II_PDF_PROPOSAL: true`` use a piecewise envelope of the beam gluon
PDF to sample z. Both default to ``false`` and require a positive
``SHOWER: FIXED_PDF_SCALE2``. The II proposal also clips the massive endpoint.
The integral, sampled z and pointwise veto bound use the same envelope;
physical kernels and normalization are unchanged within the retained support.

These are experimental fixed-scale proposals, not a running-PDF-scale mode.
Each calculator caches a 256-bin table per beam, using 17 PDF evaluations
per bin when first needed by ``OverIntegrated``. Tables are rebuilt if the
PDF pointer or beam
rescaling factor changes. The numerical envelope includes a safety margin;
an evaluated PDF ratio above the envelope raises an error. A finite grid
does not establish a rigorous bound for arbitrary PDFs. Validate the PDF
configuration and benchmark accepted events per CPU time before large runs.

Likewise, the splitting kinematic can be biased using:
 - ``SHOWER: ENHANCE``, for flat enhancement
 - ``SHOWER: ENHANCE_FUNCTION`` with the same convention of the hard-event
``Enhance_Function`` ``VAR{expression}``, optionally followed
by ``|minimum|maximum`` to freeze the evaluated factor at those limits::

   SHOWER:
     ENHANCE:
       - ['S{G}{G}{chi(c0)(1P)}', 100] 
     ENHANCE_FUNCTION:
       - ['S{G}{G}{chi(c0)(1P)}', 'VAR{1+99*pow(z,8)}|1|100']

The available variables are the same as the ones in splitting trials in the shower, hard-event momenta ``p[i]`` are not available. 

With explicit range limits, the upper limit is the proposal bound B used
by ``EFac()`` to generate trial scales. It overrides any matching
``ENHANCE`` value, including zero, and no separate ``ENHANCE`` entry is
needed. 

B must be finite and at least one; every evaluated local factor b must be
finite and satisfy 0 < b <= B. Range limits freeze the function output as
specified. Invalid local values otherwise raise an error. 

Trial acceptance uses b/B times the usual kernel-to-overestimate ratio.
Accepted trials carry 1/b and rejected trials carry the corresponding
physical-to-biased survival correction. Both corrections enter the shower
weights, including spectator competition. Beware that a sharply localized enhancement may therefore generate many
rejected trials.
