# SPINDLE++ changes after the review

## Third round: the "Illegal flavour combination" messages

`Cluster_To_Hadrons::Hadrons` looked up a cluster's single hadrons with
`Single_Transitions::operator[]`, which reports every miss as an error. A
diquark–antidiquark cluster such as [ud_0b, ud_0] has no single hadron, so
every draw for it printed the message. The original tarball did the same; the
J redraw pass runs the draws a second time for exactly these clusters, so the
message came about twice as often.

The lookup now uses the silent `Known`. Nothing else changes: the miss
returned NULL before as well, and the cluster went on to its baryon pairs or
its lightest pair. The mock's `operator[]` now counts misses as production's
reports them, and `weight_test` checks that a [ud_0, ud_0bar] cluster draws
without one.

## Second round: after the Sherpa comparison

The Sherpa runs showed 25% of light clusters becoming a single lightest hadron
(`decay_light` bin 3) and 30% of C -> h C' decays needing a packet-free last
resort (`J_miss_hc`). Both came from the first-round J conservation.

- **C' takes its J from its own geometry.** Taking it from the parent, with
  the hadron and C' in a relative S-wave, handed the large J of heavy clusters
  down to light clusters that cannot hold it. The relative orbital angular
  momentum of h and C', which is not modelled, now carries the difference.
  `ConserveJ` and its helpers, `Spin_Density::Projections` and the
  `J_miss_hc` histogram are gone.
- **J redraw fallback.** A light cluster whose J no state reaches with an
  outcome has J redrawn with l, as in the original code, before it can fall to
  the lightest hadron. The new histogram `J_redraw` counts it (0 kept,
  1 redrawn, 2 neither). In the toy harness the lightest route drops from
  11.6% to 1 in 40,000 clusters (the original code: 1 in 39,562), and J is
  redrawn for 5% of light clusters.
- **Untuned multiplets off by default.** `MULTI_WEIGHT_10111` and
  `MULTI_WEIGHT_10113` now default to 0.
- Tests: `hadron_cluster_test` checks that C' takes J from its own l' and S';
  `weight_test` checks the redraw; `selection_test` checks that the two
  multiplets are off by default.
- Notes updated; `test/.identical_ref` re-recorded.
- `Spindle_runcard.yaml` lists every SPINDLE key with its default; the changed ones are marked.

## First round

These changes are numbered by the review's findings (1–5, P1–P12). The notes
`spindle_algorithms.tex`, `cluster_oam.tex` and `spindle_dev_manual.tex` were
updated to match; the class reference and the parameter table were regenerated.

## Build and tests

- `make check` passes, and all 15 test programs pass when run by hand. Note that
  `make check` still does not run the test programs.
- `hygiene.sh`, `method_length.sh` (no method over 30 code or 40 total lines),
  `check_decls.sh` and `compile_all.sh` (34 of 34) all pass.
- New tests: `selection_test` (isospin, G-parity, Bose, C-parity, anchors) and
  `recoil_test` (recoil donors).
- Extended tests: `hadron_cluster_test` (J conservation in C -> h C', spins in
  the cluster frame), `azimuth_test` (decay azimuth from the superposition),
  `weight_test` (decay draw at fixed J) and `spin_test` (3P0 slots in each
  parton's frame).
- `test/.identical_ref` was re-recorded with `--force` because the output is
  meant to move.
- `Main/Spindle.C` is still not compiled by the harness. It was syntax-checked
  against a temporary extended mock, but it has not been built or run against
  Sherpa.

## The five serious problems

1. **Antibaryon parity and C on particle–antiparticle pairs.**
   `Multiplet_Table::Parity(entry, flavour)` gives an antibaryon a parity
   opposite to its baryon's, and `AllowedLS` now takes both intrinsic parities.
   Clusters made of an antiquark and an antidiquark get `P = -(-1)^l`.
   For an h h̄ pair, (L', S') is filtered by `C = (-1)^(L'+S')`.
   Result: 1-- -> p p̄ now goes only through 3S1 and 3D1.
2. **Rejected splits restore spins.** `System_Payer` saves each parton's
   `Spin_State` and restores it.
3. **Defaults.** `STRANGE_FRACTION` is now 0.7 and `BARYON_FRACTION` 0.4. The
   mock was changed to match, and the mock's `Singlet_Baryon_modifier` was set
   to production's 1.0.
4. *(Rebuilding the mock was not asked for.)*
5. **Recoil donors.** For a blob made by a hadron decay, the decay's other
   colourless, active and undecayed products (`Formation/Recoil_Donors`) can
   take recoil:
   - in the singlet rescue, used only after the blob's own particles;
   - in the single-hadron recoil.

   On success, each moved donor enters the fragmentation blob: the original as
   an incoming particle marked decayed, and a copy as an outgoing particle. A
   failed attempt undoes this.

## P1–P12

- **P1/P2 – channel weight.** The weight is now
  `f_w / n_s * q* / (8 pi M^2) * sum |H|^2`, with no `1/(2J+1)`.
  `n_s = (2j1+1)(2j2+1)` for 3P0 channels, whose recoupling already counts the
  spins, and `n_s = 1` otherwise.
- **P3 – J conservation.**
  - The decay draw keeps the cluster's J and redraws only l.
  - In C -> h C', J' comes from the parent's J, with the hadron and C' in a
    relative S-wave:
    - the parent's state is rotated onto the C' triad;
    - (J', m_h) are drawn;
    - C' is left in the conditioned state.
  - If the C' packet cannot hold any J', the code tries again with M_S' free.
    If that also fails, l' and m' are taken without the packet's constraints.
    This happens in about 7% of decays in the toy LEP events.
  - The outcome is counted in the histogram `J_miss_hc`.
- **P4 – superposition.** At the drawn l, the cluster's state is the packet's
  coherent superposition over m, coupled to J (`Cluster_Spin::StateAmplitudes`).
  - Decay angles (theta, phi) are drawn jointly from `|f_lam|^2`.
  - Hadron density matrices use complex amplitudes.
  - A single hadron gets `rho = |J><J|`.
- **P5 – selection rules** (`Tools/Isospin`):
  - Bose symmetry for identical hadrons.
  - Isospin assigned from quark content. Cluster isospin components are
    treated incoherently, and each (L', S') keeps the allowed fraction of its
    isospin content.
  - G-parity for light q q̄ clusters decaying to non-strange mesons.
  - Generalised Bose symmetry within an isospin multiplet.
  - Isospin and G checks for single hadrons. This tells b1 from a1 for charged
    clusters.
- **P6** – Whether a meson counts as S-wave is decided from its multiplet entry
  (L = 0, ground radial state).
- **P7** – C -> h C' spins use the end's direction in the cluster rest frame.
  That direction is mapped to each particle's canonical frame; for a massless
  end, its momentum is used.
- **P8** – A gluon emitter no longer has a helicity-0 state.
- **P9 – meson classification and anchors.**
  - Mesons are classified by n_L and J using the PDG table, adding 10qq1 0++
    and more.
  - Multiplets are named `M_R<n_r>_L<L>_S<S>_J<J>`.
  - New anchor 10113 (b1, h1, K1).
  - The anchor list now lives in one place, `Multiplet_Table::Anchors()`.
  - An anchor that is in the particle table but builds nothing is an error, and
    `selection_test` checks for it.
  - 0++ nonets use `Mixing_0++`.
  - The baryon anchors 102112 and 202112 have **not** been checked against
    Sherpa's kf table.
- **P10 – baryon modifiers.**
  - `Singlet_Baryon_modifier` now multiplies the weight and applies only to
    baryons with a spin-0 light diquark (Λ, Λ1, Λ_Q), no longer to Σ_Q.
  - Heavy-baryon and heavy–strange modifiers are applied once, in
    `Multiplet_Constructor`, and removed from `Double_Transitions::PairWeight`.
- **P11 – renamed setting.** `Singlet_Suppression` / `SINGLET_MODIFIER` is now
  `Singlet_Weight` / `SINGLET_WEIGHT`, still with value 2.0. **Run cards that
  set `SINGLET_MODIFIER` must be updated.**
- **P12 – 3P0 pair state.** Each parton's slot of the 3P0 pair state is
  Wigner-rotated to that parton's canonical frame.

## Consequences to know about

- With a single l, `|psi|^2` is inversion-symmetric. A hadron therefore no
  longer leaves preferentially on its constituent's side (the old pinned
  azimuth). With the default minimum-uncertainty packet, clusters are
  J3 eigenstates and their decay azimuth is flat.
- Toy LEP harness:
  - before these changes: 40.2 hadrons per event, 14.8 baryons per event;
  - now: 41.2 hadrons per event, 11.1 baryons per event, V/P 0.55;
  - ⟨x_E⟩ of B hadrons is 0.201. The pinned azimuth gave about 0.005 more,
    with a statistical uncertainty of 0.003.
- A colour singlet that sits alone in a blob not made by a hadron decay still
  cannot hadronise below its lightest hadron pair. Fix 5 covers only blobs made
  by hadron decays, as requested.
