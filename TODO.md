# TODO

## Done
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

## Next candidates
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
- [ ] Electrochemistry (Chapter 17): standard cell potentials from a
      StandardReductionPotentials.json, Nernst equation, equilibrium constants
      from cell potential
- [ ] Package everything into a single importable package (guideline 9)
- [ ] Move the standalone test runner to pytest once pytest is installed
