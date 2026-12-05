"""
Stoichiometry.py
================

Mass-based stoichiometry helpers for OpenStax Chemistry 2e (Chapter 4:
reactions and stoichiometry, gravimetric analysis in particular).

Provides:

- ``gravimetricAnalysis``   mass percent of an analyte in a sample from the
                            mass of an insoluble precipitate formed when the
                            sample is treated with an excess reagent.

All masses are in grams, amounts in moles, molar masses in g/mol (the
convention used throughout this package; see ``MolarMass.py``).

Assumptions & restrictions
--------------------------
* The precipitate is assumed to be **fully insoluble** (Ksp effectively 0):
  every mole of the analyte ion present ends up in the precipitate.  This is
  the standard textbook assumption for gravimetric analysis; real sparingly
  soluble salts would make the reported percentage a lower bound.
* The precipitating reagent is in **excess**, so the analyte is the limiting
  species and is completely consumed.  Only the sample and precipitate
  masses enter the calculation; the reagent amount is not needed.
* The dried precipitate is the pure, anhydrous compound given by
  ``precipitateFormula``.

Every function fails hard with a descriptive error when given physically
impossible or inconsistent input, per the project rules.
"""

from math import isfinite

from MolarMass import molarMass


# =============================================================
# Shared input validation
# =============================================================

def _validatePositiveMass(value: float, argumentName: str) -> float:
    """Validate a strictly positive finite mass in grams."""

    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ValueError(
            f"{argumentName} must be a number in grams, got {value!r}."
        )

    value = float(value)

    if not isfinite(value):
        raise ValueError(
            f"{argumentName} must be finite, got {value!r}."
        )

    if value <= 0.0:
        raise ValueError(
            f"{argumentName} must be strictly positive in grams; "
            f"got {value!r}."
        )

    return value


# =============================================================
# Gravimetric analysis
# =============================================================

def gravimetricAnalysis(
    sampleMass: float,
    precipitateMass: float,
    analyteFormula: str,
    precipitateFormula: str,
    molesAnalytePerMolePrecipitate: float = 1.0,
    *,
    atomicMasses: dict[str, float] | None = None,
) -> dict:
    """
    Compute the mass percent of an analyte in a sample by gravimetric analysis.

    The sample is dissolved and treated with an excess of a precipitating
    reagent.  The analyte is converted quantitatively into an insoluble
    precipitate, which is filtered, dried and weighed.  From the precipitate
    mass the amount of analyte in the sample (and its mass percentage) is
    recovered via molar masses and the precipitate stoichiometry.

    !!! note "Restriction"
        The precipitate is assumed to be *fully insoluble*: the calculation
        is only valid when the analyte is transferred completely into the
        solid (Ksp effectively zero, standard textbook gravimetric
        assumption).  The reagent must be in excess.

    Example (the classic sulfate determination):

        MgSO4(aq) + Ba(NO3)2(aq) -> BaSO4(s) + Mg(NO3)2(aq)

        A 0.45 g sample containing some MgSO4 is dissolved in water with
        excess Ba(NO3)2; 0.6 g of BaSO4 precipitates.  One mole of MgSO4
        gives one mole of BaSO4, so ``molesAnalytePerMolePrecipitate = 1``:

        >>> result = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")
        >>> print(result["report"])    # doctest: +SKIP
        Sample weight: 0.45 g
        Percent of sample that is MgSO4: 68.77%
        Weight of the sample that is actually MgSO4: 0.309 g

    Args:
        sampleMass: Mass of the original sample in grams (strictly positive).
        precipitateMass: Mass of the dried precipitate in grams (strictly
            positive).
        analyteFormula: Formula of the species being quantified, e.g.
            ``"MgSO4"``.  Must contain the analyte in the same form as it
            appears in the precipitate stoichiometry (for hydrate analysis,
            pass the hydrate formula, e.g. ``"MgSO4·6H2O"``).
        precipitateFormula: Formula of the pure, dried precipitate, e.g.
            ``"BaSO4"``.
        molesAnalytePerMolePrecipitate: Moles of analyte that produce one
            mole of precipitate.  Default ``1.0`` (one analyte unit per
            precipitate unit).  For example, dissolving Al2(SO4)3 and
            precipitating all sulfate as BaSO4 gives 3 mol BaSO4 per mol
            Al2(SO4)3, so pass ``1.0 / 3.0`` when ``analyteFormula`` is
            ``"Al2(SO4)3"``.
        atomicMasses: Optional mapping element symbol -> atomic mass in
            g/mol overriding ``AtomicMasses.json`` (forwarded to
            ``MolarMass.molarMass``), e.g. ``{"D": 2.014}``.

    Returns:
        Dictionary with the fields:

        - ``sampleMassGrams``: the sample mass as given.
        - ``precipitateMassGrams``: the precipitate mass as given.
        - ``molesPrecipitate``: moles of precipitate formed.
        - ``molesAnalyte``: moles of analyte in the sample.
        - ``analyteMassGrams``: mass of the sample that is actually the
          analyte.
        - ``massPercent``: the mass percentage of the sample that is the
          analyte (0-100 scale, or more if the input is inconsistent).
        - ``report``: a human-readable multi-line summary string in the
          form::

              Sample weight: 0.45 g
              Percent of sample that is MgSO4: 68.77%
              Weight of the sample that is actually MgSO4: 0.309 g

    Raises:
        ValueError: if any mass is not a strictly positive finite number,
            if the stoichiometric ratio is not a positive finite number,
            or if the computed analyte mass exceeds the sample mass (which
            is physically impossible and signals inconsistent input).
        MolarMassError: if either formula cannot be parsed or contains an
            element with no known atomic mass.
    """

    sampleMass = _validatePositiveMass(sampleMass, "sampleMass")
    precipitateMass = _validatePositiveMass(
        precipitateMass, "precipitateMass"
    )

    ratio = molesAnalytePerMolePrecipitate
    if not isinstance(ratio, (int, float)) or isinstance(ratio, bool):
        raise ValueError(
            "molesAnalytePerMolePrecipitate must be a number, got "
            f"{ratio!r}."
        )
    ratio = float(ratio)
    if not isfinite(ratio) or ratio <= 0.0:
        raise ValueError(
            "molesAnalytePerMolePrecipitate must be a strictly positive "
            f"finite number, got {ratio!r}.  It is the moles of analyte "
            "that produce one mole of precipitate (1.0 for MgSO4 -> BaSO4, "
            "1/3 for Al2(SO4)3 -> 3 BaSO4)."
        )

    if not isinstance(analyteFormula, str) or not analyteFormula.strip():
        raise ValueError(
            f"analyteFormula must be a non-empty formula string, got "
            f"{analyteFormula!r}."
        )
    if not isinstance(precipitateFormula, str) or not precipitateFormula.strip():
        raise ValueError(
            f"precipitateFormula must be a non-empty formula string, got "
            f"{precipitateFormula!r}."
        )

    analyteMolarMass = molarMass(analyteFormula, atomicMasses=atomicMasses)
    precipitateMolarMass = molarMass(
        precipitateFormula, atomicMasses=atomicMasses
    )

    molesPrecipitate = precipitateMass / precipitateMolarMass
    molesAnalyte = molesPrecipitate * ratio
    analyteMass = molesAnalyte * analyteMolarMass

    if analyteMass > sampleMass:
        raise ValueError(
            f"Inconsistent input: the precipitate implies "
            f"{analyteMass:.6g} g of {analyteFormula}, which is more than "
            f"the whole sample ({sampleMass:.6g} g).  Check the precipitate "
            "mass, the formulas, and molesAnalytePerMolePrecipitate (a "
            "value that is too large overestimates the analyte)."
        )

    massPercent = 100.0 * analyteMass / sampleMass

    report = (
        f"Sample weight: {sampleMass:.6g} g\n"
        f"Percent of sample that is {analyteFormula}: "
        f"{massPercent:.4g}%\n"
        f"Weight of the sample that is actually {analyteFormula}: "
        f"{analyteMass:.6g} g"
    )

    return {
        "sampleMassGrams": sampleMass,
        "precipitateMassGrams": precipitateMass,
        "molesPrecipitate": molesPrecipitate,
        "molesAnalyte": molesAnalyte,
        "analyteMassGrams": analyteMass,
        "massPercent": massPercent,
        "report": report,
    }
