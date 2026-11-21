.. _Processes:

*********
Processes
*********

In addition to the general matrix-element calculation settings specified as
described in :ref:`Matrix elements`, the hard scattering process has to be
defined and further process-specific calculation settings can be specified.
This happens in the ``PROCESSES`` part of the input file and is described in
the following section.

A simple example looks like:

.. code-block:: yaml

   PROCESSES:
   - 93 93 -> 11 -11 93{4}:
       Order: {QCD: 0, EW: 2}
       CKKW: 20

In general, the process setup takes the following form:

.. code-block:: yaml

   PROCESSES:
   # Process 1:
   - <process declaration>:
       <parameter>: <value>
       <multiplicities-to-be-applied-to>:
         <parameter>: <value>
         ...
   # Process 2:
   - <process declaration>
       ...

i.e. ``PROCESSES`` followed by a list of process definitions.

Each process definition starts with the declaration of the
(core) process itself. The initial and final state particles are
specified by their PDG codes, or by particle containers, see
:ref:`Particle containers`. Examples are

``- 93 93 -> 11 -11``
  Sets up a Drell-Yan process group with light quarks
  in the initial state.

``- 11 -11 -> 93 93 93{3}``
  Sets up jet production in e+e- collisions with up to three
  additional jets.


Special features of the process declaration will be documented in the following. The remainder of the section then documents all additional parameters for the process steering, e.g. the coupling order, which can be nested as ``key: value`` pairs within a given process declaration.

An advanced syntax feature shall be mentioned already here, since it will be used in some of the examples in the following: Most of the parameters can be grouped under a multiplicity key, which can
either be a single or a range of multiplicities, e.g. ``2->2-4: {
<settings for 2->2, 2->3 and 2->4 processes> }``. The usefulness of this will hopefully become clear in the examples in the following.

.. contents::
   :local:
   :depth: 1


Special features of the process declaration
===========================================

.. contents::
   :local:

.. _PDG codes:

PDG codes
---------

Initial and final state particles are specified using their PDG codes
(cf. `PDG
<http://pdg.lbl.gov/2009/mcdata/mc_particle_id_contents.html>`_).  A
list of particles with their codes, and some of their properties, is
printed at the start of each Sherpa run, when the :ref:`OUTPUT` is set
at level :option:`2`.

.. _Particle containers:

Particle containers
-------------------

Sherpa contains a set of containers that collect particles with
similar properties, namely

* lepton (carrying number ``90``),

* neutrino (carrying number ``91``),

* fermion (carrying number ``92``),

* jet (carrying number ``93``),

* quark (carrying number ``94``).


These containers hold all massless particles and anti-particles of the
denoted type and allow for a more efficient definition of initial and
final states to be considered. The jet container consists of the gluon
and all massless quarks, as set by

.. code-block:: yaml

   PARTICLE_DATA:
     <id>:
       Mass: 0
       # ... and/or ...
       Massive: false

A list of particle containers is printed at the start of each Sherpa
run, when the :ref:`OUTPUT` is set at level :option:`2`.

.. index:: PARTICLE_CONTAINERS

It is also possible to define a custom particle container using the
keyword ``PARTICLE_CONTAINERS``. The container must be given an
unassigned particle ID (kf-code) and its name (freely chosen by you)
and the flavour content must be specified.  An example would be the
collection of all down-type quarks using the unassigned ID 98, which
could be declared as

.. code-block:: yaml

   PARTICLE_CONTAINERS:
     98:
       Name: downs
       Flavs: [1, -1, 3, -3, 5, -5]

Note that, if wanted, you have to add both particles and
anti-particles. Note also that the identifying codes of each container
are saved as unsigned integers and therefore have to strictly be positive.

.. _Parentheses:

Parentheses
-----------

The parenthesis notation allows to group a list of processes with
different flavor content but similar structure. This is most useful in
the context of simulations containing heavy quarks.  In a setup with
massive b-quarks, for example, the b-quark will not be part of the
jets container. In order to include b-associated processes easily, the
following can be used:

.. code-block:: yaml

   PARTICLE_DATA:
     5: {Massive: true}
   PARTICLE_CONTAINERS:
     98: {Name: B, Flavours: [5, -5]}
   PROCESSES:
   - 11 -11 -> (93,98) (93,98):
     ...

.. _Curly brackets:

Curly brackets
--------------

The curly bracket notation when specifying a process allows up to a
certain number of jets to be included in the final state. This is
easily seen from an example, ``11 -11 -> 93 93 93{3}`` sets
up jet production in e+e- collisions. The matrix element final state
may be 2, 3, 4 or 5 light partons or gluons.

.. _Decay:

Decay
=====

Specifies the exclusive decay of a particle produced in the matrix
element. The virtuality of the decaying particle is sampled according
to a Breit-Wigner distribution. In practice this amounts to selecting
only those diagrams containing s-channels of the specified flavour
while the phase space is kept general. Consequently, all spin
correlations are preserved.  An example would be

.. code-block:: yaml

    - 11 -11 -> 6[a] -6[b]:
       Decay:
       - 6[a] -> 5 24[c]
       - -6[b] -> -5 -24[d]
       - 24[c] -> -13 14
       - -24[d] -> 94 94

Note that intermediate particles that were indistinguishable at the time
of their production may not be indistinguishable once their decay is taken
into account. To obtain the correct cross section for cases where the
intermediate particles decay via distinct decay channels, all possible
assignments between the intermediate states ``a, b, ...`` and the different
decay channels need to be given explicitly in the ``PROCESSES`` block,
for example:

.. code-block:: yaml

    - 93 93 -> 23[a] 23[b]:
       Decay:
       - 23[a] -> 11 -11
       - 23[b] -> 13 -13
    - 93 93 -> 23[a] 23[b]:
       Decay:
       - 23[a] -> 13 -13
       - 23[b] -> 11 -11

.. _DecayOS:

DecayOS
=======

Specifies the exclusive decay of a particle produced in the matrix
element. The decaying particle is on mass-shell, i.e.  a strict
narrow-width approximation is used. This tag can be specified
alternatively as :option:`DecayOS`. In practice this amounts to
selecting only those diagrams containing s-channels of the specified
flavour and the phase space is factorised as well. Nonetheless, all
spin correlations are preserved.  An example would be

.. code-block:: yaml

   - 11 -11 -> 6[a] -6[b]:
       DecayOS:
       - 6[a] -> 5 24[c]
       - -6[b] -> -5 -24[d]
       - 24[c] -> -13 14
       - -24[d] -> 94 94

For several identical decaying particles, see :ref:`Decay` for the correct
handling.

.. _No_Decay:

No_Decay
========

Remove all diagrams associated with the decay/s-channel of the given
flavours.  Serves to avoid resonant contributions in processes like
W-associated single-top production. Note that this method breaks gauge
invariance!  At the moment this flag can only be set for Comix.  An
example would be

.. code-block:: yaml

   - 93 93 -> 6[a] -24[b] 93{1}:
       Decay: 6[a] -> 5 24[c]
       DecayOS:
       - 24[c] -> -13 14
       - -24[b] -> 11 -12
       No_Decay: -6

.. _proc_Scales:

Color_Scheme
============

Sets a process-specific color scheme.  For the corresponding syntax see
:ref:`COLOR_SCHEME`.

.. _proc_Color_Scheme:

Helicity_Scheme
===============

Sets a process-specific helicity scheme.  For the corresponding syntax see
:ref:`HELICITY_SCHEME`.

.. _proc_Helicity_Scheme:

Scales
======

Sets a process-specific scale.  For the corresponding syntax see
:ref:`SCALES`.

.. _proc_Couplings:

Couplings
=========

Sets process-specific couplings.  For the corresponding syntax see
:ref:`COUPLINGS`.

.. _CKKW:

CKKW
====

Sets up multijet merging according to :cite:`Hoeche2009rj`.  The
additional argument specifies the parton separation criterion
("merging cut") :math:`Q_{\text{cut}}` in GeV.  It can be given in any form which is
understood by the internal interpreter, see
:ref:`Interpreter`. Examples are


* Hadronic collider: ``CKKW: 20``

* Leptonic collider: ``CKKW: pow(10,-2.5/2.0)*E_CMS``

* DIS: ``CKKW: $(QCUT)/sqrt(1.0+sqr($(QCUT)/$(SDIS))/Abs2(p[2]-p[0]))``

See :ref:`On-the-fly event weight variations`
to find out how to vary the merging cut on-the-fly.

.. _param_Process_Selectors:

Process_Selectors
=================

Using ``Selectors: [<selector 1>, <selector 2>]`` in a process
definition sets up process-specific selectors. They use the same
syntax as described in :ref:`Selectors`.

.. _Order:

Order
=====

Restricts the coupling order of the process calculation at the
**squared**-amplitude level.
For example, the process 1 -1 -> 2 -2, i.e. :math:`d\bar{d}\to u\bar{u}`,
could have orders ``{QCD: 2, EW: 0``}, ``{QCD: 1, EW: 1}`` and ``{QCD: 0,
EW: 2}``. There can also be further entries with different names, that are
model specific (e.g. for EFT couplings).
Half-integer orders are so far supported only by Comix, e.g. ``{EW: 4.5, NP: 0.5}``.

To set coupling orders at the amplitude level, e.g. to get more predictable
Feynman diagram output, you may use the ``Amplitude_Order`` setting.

The word "Any" can be used as a wildcard, but might lead to problems when
external matrix elements (e.g. loops) are used which require an exact
specification of the order.

Note that for decay chains this setting applies to the full process,
see :ref:`Decay` and :ref:`DecayOS`.

.. _Max_Order:

Max_Order
=========

Maximum coupling order allowed.  Same syntax as in :ref:`Order`.

.. _Min_Order:

Min_Order
=========

Minimum coupling order allowed.  Same syntax as in :ref:`Order`.

.. _Amplitude_Order:

Amplitude_Order
===============

Restricts the coupling order of the process calculation at the (non-squared)
amplitude level. For example, the process 1 -1 -> 2 -2 could have
amplitude orders of ``{QCD: 2, EW: 0``} and ``{QCD: 0, EW: 2}``.

See :ref:`Order` for the syntax and additional information.

.. _Min_Amplitude_Order:

Min_Amplitude_Order
===================

Minimum coupling order allowed at the amplitude level.  See :ref:`Amplitude_Order`.

.. _Max_Amplitude_Order:

Max_Amplitude_Order
===================

Maximum coupling order allowed at the amplitude level.  See :ref:`Amplitude_Order`.


.. _Min_N_Quarks:

Min_N_Quarks
============

Limits the minimum number of quarks in the process to the given value.

.. _Max_N_Quarks:

Max_N_Quarks
============

Limits the maximum number of quarks in the process to the given value.

.. _Min_N_TChannels:

Min_N_TChannels
===============

Limits the minimum number of t-channel propagators in the process to
the given value.

.. _Max_N_TChannels:

Max_N_TChannels
===============

Limits the maximum number of t-channel propagators in the process to
the given value.

.. _Print_Graphs:

Print_Graphs
============

Writes out Feynman graphs in LaTeX format. The parameter specifies a
directory name in which the diagram information is stored. This
directory is created automatically by Sherpa. The LaTeX source files
can be compiled using the command

.. code-block:: shell-session

   $ ./plot_graphs <graphs directory>

which creates an html page in the graphs directory that can be viewed
in a web browser.

.. _Name_Suffix:

Name_Suffix
===========

Defines a unique name suffix for the process.

.. _Integration_Error:

Integration_Error
=================

Sets a process-specific relative integration error target.
An example to specify an error target of 2% for
2->3 and 2->4 processes would be:

.. code-block:: yaml

   - 93 93 -> 93 93 93{2}:
       2->3-4:
         Integration_Error: 0.02

.. _Max_Epsilon:

Max_Epsilon
===========

Sets epsilon for the maximum weight reduction in (partially) unweighted
event generation, see :ref:`EVENT_GENERATION_MODE`. Events are unweighted
against a reduced maximum :math:`w_\text{max}` instead of the largest
weight. With ``PartiallyUnweighted``, events above it carry the weight
:math:`w/w_\text{max}`. :math:`w_\text{max}` is the smallest value for
which the weights above it sum to at most a fraction epsilon of all weights:

.. math::

   \sum_{|w_i|>w_\text{max}} |w_i| \le \epsilon \sum_i |w_i|

The :math:`w_i` are the weights of the integration points of each partonic
subprocess, including the enhancement of :ref:`Enhance_Function`.
``Max_Epsilon`` can be chosen between 0 (fully unweighted) and 1 (fully
weighted). The default is 0.001. If all weights have the same sign and no
enhancement is used, ``Max_Epsilon`` can be read as the maximal fraction
of the cross section carried by overweighted events.

.. _NLO_Mode:

NLO_Mode
========

This setting specifies whether and in which mode an NLO calculation
should be performed. Possible values are:

``None``
  perform a leading-order calculation (this is the default)

``Fixed_Order``
  perform a fixed-order next-to-leading order calculation

``MC@NLO``
  perform an MC\@NLO-type matching of a fixed-order next-to-leading order
  calculation to the resummation of the parton shower

The usual multiplicity identifier applies to this switch as well.
Note that using a value other than ``None`` implies ``NLO_Part: BVIRS`` for
the relevant multiplicities.
For fixed-order NLO calculations (``NLO_Mode: Fixed_Order``), this can be
overridden by setting ``NLO_Part`` explicitly, see :ref:`NLO_Part`.

Note that Sherpa includes only a very limited selection of one-loop
corrections. For processes not included external codes can be
interfaced.

.. _NLO_Part:

NLO_Part
========

In case of fixed-order NLO calculations this switch specifies which
pieces of a NLO calculation are computed, also see :ref:`NLO_Mode`.
Possible choices are

``B``
  born term

``V``
  virtual (one-loop) correction

``I``
  integrated subtraction terms

``RS``
  real correction, regularized using Catani-Seymour subtraction terms

Different pieces can be combined in one processes setup. Only pieces
with the same number of final state particles and the same order in
alpha_S and alpha can be treated as one process, otherwise they will
be automatically split up.

.. _NLO_Order:

NLO_Order
=========

Specifies the relative order of the NLO correction wrt. the considered
Born process. For example, ``NLO_Order: {QCD: 1, EW: 0}`` specifies
a QCD correction while ``NLO_Order: {QCD: 0, EW: 1}`` specifies an
EW correction.

.. _Subdivide_Virtual:

Subdivide_Virtual
=================

Allows to split the virtual contribution to the total cross section
into pieces.  Currently supported options when run with
`BlackHat <https://projects.hepforge.org/blackhat>`_ are
:option:`LeadingColor` and :option:`FullMinusLeadingColor`. For
high-multiplicity calculations these settings allow to adjust the
relative number of points in the sampling to reduce the overall
computation time.

.. _ME_Generator:

ME_Generator
============

Set a process specific nametag for the desired tree-ME generator, see
:ref:`ME_GENERATORS`.

.. _RS_ME_Generator:

RS_ME_Generator
===============

Set a process specific nametag for the desired ME generator used for
the real minus subtraction part of NLO calculations. See also
:ref:`ME_GENERATORS`.

.. _Loop_Generator:

Loop_Generator
==============

Set a process specific nametag for the desired loop-ME generator. The
only Sherpa-native option is ``Internal`` with a few hard coded loop
matrix elements. Other loop matrix elements are provided by external
libraries.

.. _Pilot_Loop_Generator:

Pilot_Loop_Generator
====================

Set a process specific nametag for the loop-ME generator used to
calculate the weights of pilot events, see :ref:`EVENT_GENERATION_MODE`.
If it is much faster than the :ref:`Loop_Generator`, significant
speed-ups can be achieved in (partially) unweighted event generation.
For example, a pilot loop generator with analytic expressions such as
MCFM can be used together with OpenLoops as the actual
:ref:`Loop_Generator`, such that for example EW virtual corrections
can be calculated for the accepted events, which are not available
with MCFM.

The phase-space integration also uses the pilot loop generator, such
that the unweighting is done with respect to the pilot weights. Once
an event is accepted, it is recalculated with the
:ref:`Loop_Generator`, and the event weight is corrected by the ratio
of the two results. The better the pilot loop generator approximates
the actual one, the narrower is therefore the resulting weight
distribution. Note that the cross section reported after the
integration refers to the pilot loop generator, while the one reported
during event generation refers to the :ref:`Loop_Generator`, as do
the event weights.

The pilot loop generator is not used for weighted event generation.

.. _Associated_Contributions:

Associated_Contributions
========================

Set a process specific list of associated contributions to be computed.
Valid values are ``EW`` (approximate EW corrections),
``LO1`` (first subleading leading-order correction),
``LO2`` (second subleading leading-order correction),
``LO3`` (third subleading leading-order correction).
They can be combined, e.g. ``{[EW, LO1, LO2, LO3]}``.
Please note, the associated contributions will not be
added to the nominal event weight but instead are available to
be included in the on-the-fly calculation of alternative event
weights, cf. :ref:`EWVirt`.


.. _Integrator:

Integrator
==========

Sets a process-specific integrator, see :ref:`int_INTEGRATOR`.

.. _PSI_ItMin:

PSI_ItMin
=========

Sets the minimal number of points per optimization step, see :ref:`PSI`.

.. _PSI_ItMax:

PSI_ItMax
=========

Sets the maximal number of points per optimization step, see :ref:`PSI`.

.. _RS_PSI_ItMin:

RS_PSI_ItMin
============

Sets the minimal number of points per optimization step in real-minus-subtraction
parts of fixed-order and MC\@NLO calculations, see :ref:`PSI`.

.. _RS_PSI_ItMax:

RS_PSI_ItMax
============

Sets the maximal number of points per optimization step in real-minus-subtraction
parts of fixed-order and MC\@NLO calculations, see :ref:`PSI`.

.. _Special Group:

Special Group
=============

.. note::

   Needs update to Sherpa 3.x YAML syntax.

Allows to split up individual flavour processes within a process group for
integrating them separately. This can help improve the integration/unweighting
efficiency. Note: Only works with Comix so far.
Example for usage:

.. code-block:: yaml

   Process 93 93 -> 11 -11 93
   Special Group(0-1,4)
   [...]
   End process
   Process 93 93 -> 11 -11 93
   Special Group(2-3,5-7)
   [...]
   End process

The numbers for each individual process can be found using a script in
the AddOns directory: :file:`AddOns/ShowProcessIds.sh Process/Comix.zip`

.. _Event biasing:

Event biasing
=============

In the default event generation mode, events will be distributed "naturally"
in the phase space according to their differential cross sections.
But sometimes it is useful, to statistically enhance the event generation for
rare phase space regions or processes/multiplicities. This is possible with
the following options in Sherpa. The generation of more events in a rare
region will then be compensated through event weights to yield the correct
differential cross section. These options can be applied both in weighted and
unweighted event generation.

.. contents::
   :local:

.. _Enhance_Factor:

Enhance_Factor
--------------

Factor with which the given *process/multiplicity* should be statistically
biased. In the following example, the Z+1j process is generated 10 times more
often than naturally, compared to the Z+0j process. Each Z+1j event will thus
receive a weight of 1/10 to compensate for the bias.

.. code-block:: yaml

   - 93 93 -> 11 -11 93{1}:
       2->3:
         Enhance_Factor: 10.0

.. _RS_Enhance_Factor:

RS_Enhance_Factor
-----------------

Sets an enhance factor (see :ref:`Enhance_Factor`) for the RS-piece of an MC\@NLO process.

.. _Enhance_Function:

Enhance_Function
----------------

Specifies a phase-space dependent biasing of parton-level events (before
showering). The given parton-level observable defines a multiplicative
enhancement on top of the normal matrix element shape. Example:

.. code-block:: yaml

   - 93 93 -> 11 -11 93{1}:
     2->3:
       Enhance_Function: VAR{PPerp2(p[2]+p[3])/400}

In this example, Z+1-jet events with :math:`p_\perp(Z)\leq 20` GeV and Z+0-jet
events will come with no enhancement, while other Z+1-jet events will be
enhanced with :math:`(p_\perp(Z)/20)^2`.
Note: if you would define the enhancement function without the normalisation
to :math:`1/20^2`, the Z+1-jet would come with a significant overall enhancement
compared to the unenhanced Z+0-jet process, which would have a strong impact
on the statistical uncertainty in the Z+0-jet region.

Optionally, a range can be specified over which the multiplicative biasing
should be applied. The matching at the range boundaries will be smooth, i.e.
the effective enhancement is frozen to its value at the boundaries. Example:

.. code-block:: yaml

   - 93 93 -> 11 -11 93{1}:
     2->3:
       Enhance_Function: VAR{PPerp2(p[2]+p[3])/400}|1.0|100.0

This implements again an enhancement with :math:`(p_\perp(Z)/20)^2` but only
in the range of 20-200 GeV. As you can see, you have to take into account
the normalisation, here the factor :math:`1/20`, also in the range specification.

.. _Enhance_Observable:

Enhance_Observable
------------------

Specifies a phase-space dependent biasing of parton-level events (before
showering). Events will be statistically flat in the given observable and
range. An example would be:

.. code-block:: yaml

   - 93 93 -> 11 -11 93{1}:
     2->3:
       Enhance_Observable: VAR{log10(PPerp(p[2]+p[3]))}|1|3

Here, the 1-jet process is flattened with respect to the logarithmic
transverse momentum of the lepton pair in the limits 1.0 (10 GeV) to
3.0 (1 TeV).  For the calculation of the observable one can use any
function available in the algebra interpreter (see :ref:`Interpreter`).

The matching at the range boundaries will be smooth, i.e. the effective
enhancement is frozen to its value at the boundaries.

This can have unwanted side effects for the statistical uncertainty when used
in a multi-jet merged sample, because the flattening is applied in each
multiplicity separately, and also affects the relative selection weights of
each sub-sample (e.g. 2-jet vs. 3-jet).

.. note::

   The convergence of the Monte Carlo integration can be worse if enhance
   functions/observables are employed and therefore the integration can
   take significantly longer. The reason is that the default phase space
   mapping, which is constructed according to diagrammatic information
   from hard matrix elements, is not suited for event generation
   including enhancement. It must first be adapted, which, depending on
   the enhance function and the final state multiplicity, can be an
   intricate task.

   If Sherpa cannot achieve an integration error target due to the use
   of enhance functions, it might be appropriate to locally redefine this
   error target, see :ref:`Integration_Error`.

.. _Parton-level event files:

Parton-level events from external sources
=========================================

Instead of generating parton-level events internally,
Sherpa can also obtain them from an external source.
This source can be a set of pre-generated event files,
produced for example
by the parton-level event generator Pepper :cite:`Bothmann:2023gew`,
or even by a separate parton-level Sherpa run
using ``EVENT_OUTPUT: "HDF5[events]"`` (see :ref:`HDF5`).
Alternatively, the source can be an in-memory stream supplied at run time
transparently by an external parton-level event generator library;
the only option currently for this is Pepper,
for this use case interfaced as an external library.
Either route can speed up event generation significantly,
because the parton-level part of the pipeline is typically
the most expensive one, in particular when generating unweighted events
and/or at high jet multiplicities :cite:`Bothmann:2022thx`.

The two corresponding settings,
:ref:`Event_Files` and :ref:`Event_Source`,
are aliases that select the same underlying reader machinery
and accept the same ``<Type>[<args>]`` syntax.
The split exists only for documentation clarity:
use ``Event_Files`` when the parton-level events live in files on disk,
and ``Event_Source`` when they are produced on-the-fly
by an external library hooked into the current run.

.. note::

   ``PRINT_MPI_XS: true`` cannot currently be used
   when using parton-level events from external sources.
   Use ``PRINT_MPI_XS: false`` in MPI configurations
   when using :ref:`Event_Files` or :ref:`Event_Source`.

.. note::

   Weighted parton-level events can only be unweighted
   if their source provides their maximum weight.
   For LHEH5 files, this is signalled by a ``weightingStrategy`` of
   ±1 or ±2, as for ``IDWTUP`` in the Les Houches Accord,
   while the maximum weight is not provided for ±4.
   Otherwise, use ``EVENT_GENERATION_MODE: Weighted`` when reading them in.
   Unweighted events of ±3 whose weights differ from the common one,
   because they were unweighted with respect to an enhanced weight
   (e.g. using an enhance function),
   are unweighted again with respect to that enhanced weight,
   such that the enhancement is retained,
   as for the events generated by Sherpa itself.

.. contents::
   :local:

.. _Event_Files:

Event_Files
-----------

Specification of the type and the path
to a single or to several parton-level event files
with the syntax ``<Type>[path_1,path_2,...]``.
The only supported type so far is ``HDF5``,
which reads LHEH5 files of format version 2.1.0 or later.
Here is an example for reading in parton-level events
for the first jet multiplicity
in Drell-Yan production
from two input files:

.. code-block:: yaml

   - 93 93 -> 11 -11 93{1}:
       2->3:
         Event_Files: HDF5[events.j1.1.hdf5,events.j1.2.hdf5]

.. _Event_Source:

Event_Source
------------

Use ``Event_Source`` to draw parton-level events
from an external generator hooked into the current run
rather than from files on disk.
The only supported source so far is ``Pepper`` :cite:`Bothmann:2023gew`,
which Sherpa drives through an in-memory pipeline:
Pepper fills a buffer of unweighted parton-level events,
Sherpa consumes them, and the next buffer is refilled in the background
while events are being read.
This in particular allows to offload the bottleneck of parton-level
event generation to accelerators such as GPU via Pepper,
which can be compiled for various such back-ends.
Sherpa must be configured against an installation of Pepper
that exposes the public C++ interface
(``-DSHERPA_ENABLE_HDF5=ON`` and a Pepper build discoverable via ``CMAKE_PREFIX_PATH``).

The general syntax is

.. code-block:: yaml

   Event_Source: Pepper

Sherpa derives the Pepper process specification
from the flavours of the current process
and forwards it to Pepper automatically.
Two cases are distinguished:

- If both initial-state flavours
  are Sherpa's "jet" container (``93``, i.e. proton beams),
  Sherpa emits one of Pepper's compound process names
  (``ppjj``, ``ppee``, ``ppev``, ``ppvv``, ``pptt``, ...),
  with one trailing ``j`` appended for each outgoing jet (``93``).
  For example, ``93 93 -> 11 -11 93 93`` becomes ``ppeejj``.
  Compound names map to Pepper's bundled process-data files
  that already sum over the contributing partonic channels.

- Otherwise, Sherpa emits a partonic-channel specification
  such as ``u ub -> e- e+ g``,
  built directly from the signed PDG codes of ``m_flavs``.

If the derived final state cannot be mapped onto one of Pepper's
supported compound names,
Sherpa aborts with a descriptive error.
Contact the Pepper authors if you are interested
in running not-yet supported processes through Pepper.

The bracketed form ``Event_Source: Pepper[<cache_size>]`` is reserved
for overriding the in-memory buffer size for this process only:
``<cache_size>`` must be a positive integer giving the number of events
kept per buffer, and takes precedence over the top-level
:option:`PEPPER_CACHE_SIZE` (see below) for this process.
This is particularly useful in multi-jet merging setups, where the
optimal cache size is smaller for larger jet multiplicities.
(Otherwise, long-running fills can block the FIFO fill queue
unnecessarily long, reducing overall throughput.
Fill times are reported at the beginning of the event generation;
a rule of thumb for setting ``<cache_size>``,
or the global :option:`PEPPER_CACHE_SIZE`,
is to keep those fill times at a few seconds each).

For a Drell-Yan + 1 jet sample backed by Pepper,
the run card simply reads:

.. code-block:: yaml

   - 93 93 -> 11 -11 93{1}:
       2->3:
         Event_Source: Pepper

Sherpa keeps the two sides in sync automatically:
the beam energy, the PDF set and member,
the EW input scheme and its parameters,
the heavy-particle pole masses and widths,
and the lepton-pair invariant-mass cuts implied by
:option:`SELECTOR` ``Mass`` entries
are all forwarded to Pepper at startup.
:ref:`Max_N_Quarks` is forwarded per process,
so that a limit set for one jet multiplicity
applies to that multiplicity alone,
just as it does on the Sherpa side.
Pepper counts quark pairs rather than quarks,
so the value is halved on the way;
if Pepper's own ``main.n_max_quark_pairs`` is stricter,
that setting still wins.
Sherpa's ``SCALES`` choice is also best-effort aligned
with Pepper's hard-coded :math:`\mu^2` setters
(see Pepper's ``main.mu2``);
with the ``METS`` scale setter, its core scale is used,
and Sherpa's ``Default`` and ``TTBar`` core scales
map onto Pepper's ``Sherpa_default_hh`` and ``Sherpa_ttbar``;
mismatches do not change physics
(Sherpa reweights every event to its own scale),
but reduce the overall unweighting efficiency.

The cuts that regularise the QCD final state
are forwarded as well, so that Pepper generates
the same jet phase space that Sherpa asks for.
Two sources are taken into account:

- the CKKW merging scale of a multi-jet merged setup,
  together with the jet criterion that defines
  when an emission counts as a jet.
  Pepper only implements :math:`k_T` clustering in :math:`(y,\phi)`,
  so a merged run has to set
  ``JET_CRITERION: FASTJET[A:kt,R:<R>,Y:<Y>]``;
  Sherpa aborts otherwise
  rather than let the two jet definitions disagree silently.
  As for the criterion itself, ``R`` defaults to 0.4,
  and a missing ``Y``, or ``Y:100``, means no rapidity cut.
  The keys are case-sensitive.

- the jet-finder selectors :option:`FastjetFinder`,
  :option:`NJetFinder` and :option:`FastjetSelector`,
  i.e. what regularises jets
  that are part of the core process already,
  as for :math:`jj`\ +jets, where the merging criterion
  does not act on the core process.
  Their ``PTMin``/``ETMin``, ``DR``/``R``
  and ``YMax``/``EtaMax`` settings translate into
  Pepper's per-parton :math:`p_T`, :math:`\Delta R`
  and rapidity cuts.

A sample can be regularised by either or both of them,
in which case the loosest of the implied cuts is passed on:
Sherpa applies its own selectors to every event Pepper hands over,
so cutting harder than Sherpa on the Pepper side
would silently remove phase space,
while cutting softer only costs unweighting efficiency.
For the same reason, a run card that does not restrict
the jet rapidity at all is translated into the kinematic limit
rather than into Pepper's much tighter default.
If neither source is present (e.g. a jetless Drell-Yan run),
Pepper's own cut settings are left untouched.

.. note::

   The loosest-wins rule can cost unweighting efficiency
   when asymmetric jet cuts are used,
   as is common in dijet setups to increase efficiency
   (e.g. one :option:`FastjetFinder` asking for one jet above 20 GeV
   and a second one asking for two jets above 10 GeV).
   Pepper applies a single :math:`p_T` threshold to every parton,
   so it receives the softer of the two (10 GeV here)
   and generates configurations that Sherpa's selectors
   subsequently reject.
   The physics is unaffected -- it is the tighter,
   phase-space-cutting choice that would be wrong --
   but a noticeable fraction of the generated events can be lost.
   If this matters for your setup,
   please contact the Pepper authors
   with a feature request for asymmetric jet cuts.

The following additional top-level settings tune the Pepper backend
shared by all processes that use `Event_Source: Pepper`:

:option:`PEPPER_CACHE_SIZE`
   Number of events kept in each in-memory buffer.
   Pepper fills one buffer of this size at a time,
   so larger values amortise the per-batch overhead
   at the cost of higher memory use.
   This is a global default; it can be overridden per process
   (e.g. per multiplicity in a multi-jet merging setup) by passing
   the desired cache size as ``Event_Source: Pepper[<cache_size>]``.
   Default: ``10000``.

:option:`PEPPER_ASYNC_FILL`
   If ``true``, the next buffer is filled on a worker thread
   while Sherpa consumes events from the current buffer.
   This can hide Pepper's fill latency,
   in particular when Pepper runs on a GPU.
   At most one fill is ever in flight per reader,
   so Pepper itself is never re-entered concurrently.
   Default: ``false``.

.. _SKIP_ME_FOR_READ_EVENTS:

Skipping the matrix-element evaluation
--------------------------------------

Each event read in from an external source is reweighted
to Sherpa's own scale choice,
which involves evaluating its matrix element twice:
once at the scales stored with the event
and once at Sherpa's scales.
For leading-order events, the squared amplitude cancels in this ratio,
and only the running couplings and the PDFs change the weight.
Setting

.. code-block:: yaml

   COMIX:
     SKIP_ME_FOR_READ_EVENTS: true

lets Comix skip the evaluation of the squared amplitude for such events
and apply only the coupling factors.
The event weights are unchanged,
but event generation can be much faster,
in particular at high jet multiplicities,
where evaluating the colour-summed amplitude is expensive.
Default: ``false``.

The evaluation is only skipped when this leaves the weight unchanged,
i.e. for leading-order processes of a single coupling order,
with no K-factor or with the one used in CKKW merging.
Otherwise, the matrix element is evaluated as usual.

.. note::

   With this setting enabled, the ``EXTRA__MEWeight`` entry
   of read-in events no longer holds the matrix-element weight
   and must not be used.
