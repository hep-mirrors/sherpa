.. _YFS_ACRAIC:

Soft-photon resummation with ACRAIC
===================================

.. contents::
   :local:

These setups resum soft photons in the YFS approach, with the hard-photon
corrections matched at amplitude level (ACRAIC). There is one run card per
type of process, and each lists only the settings that its process needs on
top of the defaults.

====================================  ==========================================
Run card                              Process
====================================  ==========================================
``Sherpa.mumu.yaml``                  :math:`e^+e^-\to\mu^+\mu^-`,
                                      :math:`O(\alpha)`, no external libraries
``Sherpa.mumu.NNLO.yaml``             :math:`e^+e^-\to\mu^+\mu^-`,
                                      :math:`O(\alpha^2)`, uncertainty weights
``Sherpa.ee.yaml``                    Bhabha scattering
``Sherpa.yy.yaml``                    :math:`e^+e^-\to\gamma\gamma`
``Sherpa.mumuy.yaml``                 :math:`e^+e^-\to\mu^+\mu^-\gamma`, with a
                                      resolved photon in the Born process
``Sherpa.WW.yaml``                    :math:`e^+e^-\to W^+W^-\to` four leptons
``Sherpa.jets.yaml``                  :math:`e^+e^-\to` jets, merged, with
                                      parton shower and hadronisation
``Sherpa.DIS.yaml``                   :math:`e^-p\to e^-+X`, LO with parton shower
``Sherpa.DIS.MCatNLO.yaml``           :math:`e^-p\to e^-+X`, MC\@NLO in QCD
``Sherpa.mue.yaml``                   :math:`\mu^+e^-\to\mu^+e^-` on electrons at
                                      rest
====================================  ==========================================

The setup for muon pairs at second order shows most of the options:

.. literalinclude:: ./examples/YFS/ACRAIC/Sherpa.mumu.NNLO.yaml
   :language: yaml

Things to notice:

* ``YFS: MODE`` selects which charged particles radiate. Use ``ISRFSR`` if
  both the initial and the final state are charged, and ``ISR`` if the final
  state is neutral (``Sherpa.yy.yaml``) or if its radiation is left to the
  parton shower (``Sherpa.jets.yaml``).

* The particles that radiate must be massive.

* ``V`` in ``NLO_Part`` adds the one-loop corrections. They come from the
  ``Loop_Generator``, or from ACRAIC itself with ``YFS: ACRAIC_Virtual:
  acraic``, which then needs no ``Loop_Generator``. In electron-proton
  scattering the one-loop correction to the electron line is part of ``R``.

* ``NLO_Mode: YFS`` adds the hard-photon corrections. ``NNLO_Part``
  adds the second order: ``RR`` the amplitudes with two photons, which
  ``ACRAIC: ORDER: 2`` needs, and ``RV`` the one-loop amplitudes with one
  photon.

* The cross section printed after the integration does not yet include these
  corrections. The one printed at the end of the run does.

* In electron-proton scattering only the electron line radiates.

* ``Sherpa.DIS.MCatNLO.yaml`` uses Amegic, which writes process libraries.
  Start it once on a single core, run ``./makelibs``, and only then start the
  MPI run.

* ``Sherpa.mue.yaml`` has photonic corrections only. ``YFS: DYSON_VP:
  complete`` adds the vacuum polarisation. It needs Sherpa to be configured
  with ``-DSHERPA_ENABLE_ALPHAQEDHAD=ON``.
