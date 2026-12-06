# TODO

## Done
- [x] LewisStructures.py — Lewis-structure construction and ASCII drawing
      from a formula string ("ICl2^-", "SO4^2-", "HNO3", "XeF4", ...):
      textbook algorithm (OpenStax ch. 8) — valence-electron count from
      ValenceElectrons.json (main-group, per-call overrides), star
      skeleton around the least-electronegative non-H element, terminal
      octets, lone-pair -> multiple-bond promotion for a deficient
      central octet, formal-charge minimisation for period-3+ central
      atoms, oxyacid H placement resolved by trying terminal-first vs
      central-first candidates and keeping the smaller total formal
      charge (CH2O vs H2SO4 both come out right); ASCII renderer with
      lone-pair dots, single/double/triple bond glyphs, formal-charge
      superscripts, VSEPR class + geometry, resonance and
      hypervalent/electron-deficient notes; monatomic ions supported;
      drawLewisStructure fails hard (LewisStructureError) for odd
      electrons, chain topologies, transition metals and octet
      violations, while printLewisStructure prints a friendly
      unsupported-species note instead of raising. With
      Tests/test_LewisStructures.py (71 tests)
- [x] MolarMass.py — particleCount: protons and electrons in a species
      (protons = sum of atomic numbers over the formula, electrons =
      protons - charge, so charged molecules/polyatomic ions work:
      SO4^2- = 48 protons, 50 electrons); returns a ParticleCount
      dataclass (formula, protons, electrons, charge); hydrates, the free
      electron "e-" and per-call atomicNumbers overrides for custom
      isotopes (D) supported; fail-hard on unknown elements and charges
      exceeding the proton count. The hydrate segment parser now keeps
      each part's charge (mass results unchanged). 19 new tests in
      Tests/test_MolarMass.py
- [x] ElectronConfig.py — ion support on top of the neutral ground states:
      electronConfiguration now accepts ion strings in the package charge
      notation ("Fe^2+", "Fe^{3+}", "Cl-") parsed via ChemFormula; cations
      lose electrons from the outside in, one period group at a time
      (highest n, then highest l within a group), so ns empties before
      (n-1)d for transition metals and the 4f/5f valence electrons leave
      before the (n+1)p core (Eu^3+ = [Xe]4f^6, Fe^3+ = 3d^5, Pb^2+ keeps
      its 6s^2 pair); anions gain electrons in Aufbau order into the first
      subshells with free capacity (Cl- = argon configuration). Fail-hard
      checks for charges beyond the electron count or subshell capacity;
      noble-gas shorthand notation is still a planned extension. Ion tests
      brought the suite from 67 to 110 tests in Tests/test_ElectronConfig.py
- [x] ElectronConfig.py — ground-state electron configurations of neutral
      atoms: electronConfiguration accepts an element symbol (case-sensitive)
      or atomic number (1-118) and returns the full configuration in filling
      order ("1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^6" for Fe), filling by the
      Aufbau/Madelung order and applying the 20 experimentally observed
      ground-state exceptions (Cr, Cu, Nb, Mo, Ru, Rh, Pd, Ag, La, Ce, Gd,
      Pt, Au, Ac, Th, Pa, U, Np, Cm, Lr) with emptied subshells omitted;
      ElementSymbols.json (symbol -> Z) backs the lookup; fail-hard
      ElectronConfigError with case/number hints on bad input; ions and
      noble-gas shorthand notation are planned extensions. With
      Tests/test_ElectronConfig.py (67 tests)
- [x] Solubility.py — salt solubility classification per the OpenStax
      Chemistry 2e solubility guidelines (Table 4.1): splits a neutral
      salt formula into cation + anion by charge balancing against
      SolubilityIons.json, applies the rules from SolubilityRules.json
      in order (group 1/NH4+ cation rule first, then the matching anion
      rule with its exception cations), answers the "which of these N
      salts are (very) soluble?" exercise via saltSolubility /
      classifySalts / solubleSalts / insolubleSalts / solubilityReport,
      hydrate support, createCustomIon for unknown ions, and
      Tests/test_Solubility.py (58 tests)
- [x] OrganicStructures.py — compound name -> structure drawing: OPSIN
      (via py2opsin, needs Java) parses IUPAC/common names of all organic
      families (alkanes, alkenes, alkynes, aromatics, alcohols/ethers,
      aldehydes/ketones, carboxylic acids/esters, amines/amides) and RDKit
      renders PNG/SVG (inline in Jupyter via StructureDrawing) plus a
      custom ASCII skeletal renderer rasterized from the RDKit 2D
      coordinates; also nameToSmiles and nameToFormula, fail-hard
      NameParseError on unparsable names, with Tests/test_OrganicStructures.py
      (64 tests)
- [x] Stoichiometry.py — gravimetric analysis: mass percent of an analyte in
      a sample from the mass of an insoluble precipitate formed with an
      excess reagent (moles precipitate -> moles analyte via a configurable
      stoichiometric ratio, default 1:1), with a formatted three-line report
      string (sample weight / mass percent / analyte mass), a physically
      impossible-result check (analyte mass > sample mass), hydrate support
      and atomicMasses overrides via MolarMass.py; documented restriction:
      the precipitate must be fully insoluble and the reagent in excess.
      With Tests/test_Stoichiometry.py (17 tests)
- [x] Titration.py — pH of mixing acid/base solutions (with TitrationSpecies.json)
- [x] GasLaws.py — ideal gas law, combined gas law, Dalton's law, density/molar
      mass, rms speed, Graham's law, van der Waals equation
      (with VanderwaalsConstants.json), plus Tests/test_GasLaws.py (28 tests)
- [x] Zensical documentation site (zensical.toml + docs/): subject pages for
      all GasLaws and Titration functions; DOCUMENTATION.md skeleton fixed
- [x] CoordinationComplex.py — crystal-field spin-state analysis (high/low
      spin, orbital occupation, unpaired electrons, spin-only magnetic
      moment, ASCII splitting diagram) with Ligands.json (spectrochemical
      series) and TransitionMetals.json, custom ligands/metals, and
      Tests/test_CoordinationComplex.py (59 tests)
- [x] Redox.py — redox reaction balancing: formula parser with charges,
      half-reaction balancing (balance non-H/O, O with H2O, H with H+,
      charge with e-), combining half-reactions with electron
      bookkeeping, acidic->basic conversion, and one-step skeleton
      balancing via exact integer nullspace (H2O / H+ / OH- inserted
      automatically), with Tests/test_Redox.py (57 tests)
- [x] Electrochemistry.py — redox agent strength ranking: given a list of
      species (atoms/ions), rankReducingAgents / rankOxidizingAgents classify
      each one against StandardReductionPotentials.json (48 couples, E°
      values from the OpenStax Chemistry 2e appendix "Standard Electrode
      (Half-Cell) Potentials", electron counts and display half-reactions
      derived by balancing) and rank the species that can act in the
      requested role by their standard reduction potential (more negative
      E° = stronger reducing agent, more positive = stronger oxidizing
      agent), reporting the rest with a one-sentence reason (oxidized form
      of a known couple / unknown); multi-couple species (Fe^2+, Sn^2+,
      H2O2) rank via the couple in which the role is actually played;
      createCustomCouple registers session couples (validated by
      balancing, direction-checked, duplicates rejected) and
      loadCoupleDatabase accepts replacement databases. With
      Tests/test_Electrochemistry.py (41 tests)
- [x] MolarMass.py — molar mass in g/mol from a formula string
      ("C8H10N4O2", "Pu(NO3)2"), reusing the Redox formula parser, with
      AtomicMasses.json (IUPAC 2021 standard atomic weights; longest-lived
      isotope mass numbers for the elements without a standard weight),
      hydrate support (CuSO4·5H2O / . / *), a per-element
      molarMassBreakdown, and per-call atomicMasses overrides for
      isotopes; also fixed a Redox parser bug where a parenthesised/
      bracketed group without an explicit multiplier was counted zero
      times ([Cu(NH3)4]SO4), with Tests/test_MolarMass.py (30 tests)

## Next candidates
- [ ] ElectronConfig.py — noble-gas shorthand output (e.g. "[Ar] 4s^2 3d^6")
- [ ] OrganicStructures.py — trivial-name alias database (e.g.
      OrganicTrivialNames.json consulted before OPSIN): OPSIN only knows
      systematic names + a curated retained-name list, so drug/trivial names
      like "cocaine", "aspirin", "Benzoylmethylecgonine" (trivial parent
      "ecgonine" unrecognized) fail — and "cocaine" can even silently parse
      to garbage (C#C) when the tokenizer chops it into element symbols.
      (The flaky py2opsin temp-file PermissionError retry guard is done.)
- [ ] Oxidation-state assignment: compute oxidation numbers per element in a
      species (needed to report electronsTransferred for skeleton-balanced
      equations and as groundwork for electrochemistry)
- [ ] Gas stoichiometry helper: reaction stoichiometry -> gas volumes at given
      T/P (ties into Chapter 4 limiting reagents + Chapter 8)
- [ ] Thermochemistry (Chapter 9): calorimetry (q = m*c*dT), enthalpy of
      reaction from formation enthalpies, Hess's law; needs a
      FormationEnthalpies.json database
- [ ] Electromagnetic radiation (Chapter 6): photon energy/wavelength/frequency
      conversions, de Broglie wavelength, Bohr model energy levels
- [ ] Periodic trends reference (Chapter 6/7): data table + lookup for
      electronegativity, atomic radius, ionization energy
- [ ] Colligative properties (Chapter 11): boiling point elevation, freezing
      point depression, osmotic pressure; needs a MolalFreezingBoilingConstants.json
- [ ] Kinetics (Chapter 12): integrated rate laws for zero/first/second order,
      Arrhenius equation, half-life
- [ ] Electrochemistry (Chapter 17), building on the StandardReductionPotentials
      couples in Electrochemistry.py: standard cell potentials
      (E°cell = E°cathode - E°anode) from half-reactions, spontaneity
      checks, equilibrium constants from cell potential, Nernst equation
- [ ] Package everything into a single importable package (guideline 9)
