# ChemScripts

Python helpers for working through exercises in [*Chemistry 2e*](https://openstax.org/details/books/chemistry-2e) (OpenStax). The goal is a small library of trustworthy, textbook-aligned calculators: you supply the quantities from a problem, the library does the routine mechanical work — and refuses to give you an answer it cannot stand behind.

## Installation

Requires Python 3.11 or newer. Runtime dependencies: `rdkit` (molecular structure handling) and `py2opsin` (IUPAC name parsing), which pip installs automatically. `py2opsin` additionally needs a **Java runtime (JRE 8+)** on your `PATH` — it drives the OPSIN jar through the `java` command — so IUPAC-name functionality requires Java to be installed; everything else works without it.

```bash
pip install .
```

For development, an editable install works too:

```bash
pip install -e .
```

## Quick example

```python
>>> from chemscripts import molarMass, combinedGasLaw
>>> molarMass("H2O")
18.015
>>> combinedGasLaw(initialPressureAtm=2.0, initialVolumeLiters=2.5,
...                initialTemperatureK=300, finalVolumeLiters=1.25,
...                finalTemperatureK=450)  # solve for final pressure (atm)
6.0
```

Every function is documented in its docstring; worked, textbook-style examples for each subject live in `Examples.ipynb` and on the documentation site.

## Capabilities

Each subject lives in its own module, all re-exported from the top-level `chemscripts` package:

- **Formula handling** (`ChemFormula`) — parse chemical formulas, including hydrates and parentheses; the foundation most other modules build on.
- **Molar mass & particle counting** (`MolarMass`) — molar masses with a per-element breakdown, and proton/electron counts for atoms and ions.
- **Gas laws** (`GasLaws`) — ideal gas law, combined gas law, partial pressures (Dalton's law), gas density ↔ molar mass, Graham's effusion, RMS speed, and van der Waals corrections for real gases.
- **Solutions & titration** (`Titration`) — pH of solutions of strong/weak acids, bases and salts, and pH after mixing/titration steps.
- **Redox** (`Redox`) — balance half-reactions and full skeleton equations in acidic, basic or neutral medium, and check whether a given redox equation is balanced.
- **Electrochemistry** (`Electrochemistry`) — standard reduction potentials, and ranking oxidizing/reducing agent strength from the couple database.
- **Solubility** (`Solubility`) — classify salts as soluble/insoluble using the standard solubility rules, with per-rule reports.
- **Gravimetric analysis** (`Stoichiometry`) — end-to-end gravimetric analysis calculations.
- **Electron configurations** (`ElectronConfig`) — ground-state configurations of neutral atoms and simple ions.
- **Lewis structures** (`LewisStructures`) — build and draw Lewis structures (ASCII output) for supported species.
- **Coordination chemistry** (`CoordinationComplex`) — d-electron counts, high-spin/low-spin analysis from the spectrochemical series, complex charge and geometry handling.
- **Organic structures** (`OrganicStructures`) — IUPAC names to molecular formulas, SMILES, and 2-D ASCII structure drawings.
- **Physical constants** (`Constants`) — the constants the curriculum actually uses, under memorable names (`GasConstant_atm`, `MolarVolumeSTP`, ...).

Bundled JSON databases (atomic masses, ligands, titration species, van der Waals constants, transition metals, solubility ions, reduction potentials) ship inside the package, so an installed copy behaves identically to a checkout.

## Design notes

- **Fail hard.** A silently wrong answer is worse than an error. Functions validate their inputs and raise descriptive exceptions (`MolarMassError`, `RedoxBalanceError`, `SolubilityError`, ...) instead of returning dubious results. Check the exception, not the output, when something looks off.
- **Extensible registries.** Where species knowledge matters, a JSON database of common cases is bundled (see `TitrationSpecies.json`), and every module offers a `createCustom...` function so you can register your own species, ligands, gases, ions, couples, and use them anywhere the built-ins are accepted.
- **No unit zoo.** Each function documents the exact units it expects and returns (e.g. liters in, atm out). Convert before calling; the library will not guess.
- **Chapters 18 and 21** of *Chemistry 2e* are intentionally out of scope.

## Documentation, examples and tests

- Zensical documentation site under `docs/`, with one page per subject (setup instructions in `DOCUMENTATION.md`).
- `Examples.ipynb` — a runnable notebook of textbook-style problems solved with the library.
- Pytest suite under `Tests/`; run it with `python -m pytest -n auto -q`.

## AI-generated code — please read

This project is **vibe-coded**: it is developed almost entirely with the Mistral Vibe coding agent running the **GLM 5.3 Flash** model. That means:

- The code was written by an AI and reviewed by a human, but it is **not professionally audited**.
- Every attempt is made to back calculations with tests and textbook sources, but **you should verify results independently** before relying on them — especially for graded work, lab calculations, or anything with real-world consequences.
- If a result looks wrong, trust your instincts over the library, and please [open an issue](https://github.com/BenjaminEwe/ChemScripts/issues) describing the discrepancy.

Use at your own risk.
