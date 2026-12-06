
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import Literal

from .DatabaseLoader import loadJsonDatabase, validateNewRegistryKey


# =============================================================
# Data structures
# =============================================================

@dataclass(frozen=True)
class SpeciesStrength:
    kind: Literal["acid", "base"]
    isStrong: bool = False
    dissociationConstant: float | None = None


@dataclass(frozen=True)
class SolutionInput:
    speciesName: str
    concentrationMolPerL: float
    volumeMl: float


# =============================================================
# Species database loader
# =============================================================

def _buildSpeciesEntry(
    key: str, definition: dict
) -> "SpeciesStrength":
    """Validate one raw species definition and build a SpeciesStrength."""

    kind = definition.get("kind")
    isStrong = definition.get("isStrong", False)
    dissociationConstant = definition.get("dissociationConstant")

    if kind not in ("acid", "base"):
        raise ValueError(
            f"Invalid kind for '{key}': {kind}"
        )

    if not isinstance(isStrong, bool):
        raise ValueError(
            f"isStrong must be boolean for '{key}'."
        )

    if isStrong:
        if dissociationConstant is not None:
            raise ValueError(
                f"Strong species '{key}' must not define "
                "a dissociation constant."
            )
    else:
        if (
            not isinstance(dissociationConstant, (int, float))
            or isinstance(dissociationConstant, bool)
            or not isfinite(dissociationConstant)
            or dissociationConstant <= 0.0
        ):
            raise ValueError(
                f"Weak species '{key}' requires a positive "
                "finite dissociationConstant."
            )

    return SpeciesStrength(
        kind=kind,
        isStrong=isStrong,
        dissociationConstant=dissociationConstant,
    )


def loadSpeciesDatabase(
    filePath: str | Path | None = None,
) -> dict[str, SpeciesStrength]:
    """
    Load chemical species definitions from a JSON file.

    Defaults to TitrationSpecies.json in the same directory as this module.
    """

    return loadJsonDatabase(
        filePath,
        defaultFilePath=Path(__file__).parent / "TitrationSpecies.json",
        label="species",
        buildEntry=_buildSpeciesEntry,
        normalizeKey=str.lower,
    )


# Load the default database once when the module is imported.
knownSpeciesStrengths = loadSpeciesDatabase()


def createCustomSpecies(
    speciesName: str,
    kind: Literal["acid", "base"],
    isStrong: bool,
    dissociationConstant: float | None = None,
) -> SpeciesStrength:
    """Create and register a species for use during this Python session."""

    key = validateNewRegistryKey(
        knownSpeciesStrengths, speciesName, label="Species", normalizeKey=str.lower
    )

    if kind not in ("acid", "base"):
        raise ValueError(f"Invalid kind for '{key}': {kind}")

    if not isinstance(isStrong, bool):
        raise ValueError("isStrong must be boolean.")

    if isStrong:
        if dissociationConstant is not None:
            raise ValueError(
                f"Strong species '{key}' must not define "
                "a dissociation constant."
            )
    elif (
        not isinstance(dissociationConstant, (int, float))
        or isinstance(dissociationConstant, bool)
        or not isfinite(dissociationConstant)
        or dissociationConstant <= 0.0
    ):
        raise ValueError(
            f"Weak species '{key}' requires a positive finite "
            "dissociationConstant."
        )

    species = SpeciesStrength(
        kind=kind,
        isStrong=isStrong,
        dissociationConstant=(
            float(dissociationConstant)
            if dissociationConstant is not None
            else None
        ),
    )
    knownSpeciesStrengths[key] = species
    return species


# =============================================================
# Numerical root finder
# =============================================================

def _bisectRoot(
    residualFunc,
    lowPh: float,
    highPh: float,
    iterations: int = 160,
) -> float:

    lowResidual = residualFunc(10.0 ** (-lowPh))
    highResidual = residualFunc(10.0 ** (-highPh))

    if lowResidual * highResidual > 0.0:
        raise ValueError("Root is not bracketed.")

    for _ in range(iterations):

        midPh = 0.5 * (lowPh + highPh)
        midResidual = residualFunc(10.0 ** (-midPh))

        if abs(highPh - lowPh) < 1e-12:
            return midPh

        if lowResidual * midResidual <= 0.0:
            highPh = midPh
            highResidual = midResidual
        else:
            lowPh = midPh
            lowResidual = midResidual

    return 0.5 * (lowPh + highPh)


# =============================================================
# pH calculation
# =============================================================

def computeResultingPh(
    firstSolution: SolutionInput,
    secondSolution: SolutionInput,
    speciesDatabase: dict[str, SpeciesStrength] = knownSpeciesStrengths,
    waterIonProduct: float = 1.0e-14,
) -> float:

    solutions = (firstSolution, secondSolution)

    if not isfinite(waterIonProduct) or waterIonProduct <= 0.0:
        raise ValueError("Water ion product must be positive and finite.")

    for solution in solutions:
        if not isfinite(solution.concentrationMolPerL):
            raise ValueError("Concentration must be finite.")

        if not isfinite(solution.volumeMl):
            raise ValueError("Volume must be finite.")

        if solution.concentrationMolPerL < 0.0:
            raise ValueError("Concentration cannot be negative.")

        if solution.volumeMl < 0.0:
            raise ValueError("Volume cannot be negative.")

    firstKey = firstSolution.speciesName.strip().lower()
    secondKey = secondSolution.speciesName.strip().lower()

    if firstKey not in speciesDatabase:
        raise KeyError(f"Unknown species: '{firstSolution.speciesName}'")

    if secondKey not in speciesDatabase:
        raise KeyError(f"Unknown species: '{secondSolution.speciesName}'")

    totalVolumeLiters = sum(
        solution.volumeMl / 1000.0
        for solution in solutions
    )

    if totalVolumeLiters <= 0.0:
        raise ValueError("Total volume must be greater than zero.")

    strongAcidConc = 0.0
    weakAcidConc = 0.0
    strongBaseConc = 0.0
    weakBaseConc = 0.0

    weakAcidKa = None
    weakBaseKb = None

    for solution, key in zip(solutions, (firstKey, secondKey)):

        info = speciesDatabase[key]

        analyticalConc = (
            solution.concentrationMolPerL
            * (solution.volumeMl / 1000.0)
            / totalVolumeLiters
        )

        if info.isStrong:

            if info.kind == "acid":
                strongAcidConc += analyticalConc
            else:
                strongBaseConc += analyticalConc

        else:

            if info.dissociationConstant is None:
                raise ValueError(
                    f"Weak {info.kind} requires a dissociationConstant."
                )

            if info.kind == "acid":

                if (
                    weakAcidKa is not None
                    and weakAcidKa != info.dissociationConstant
                ):
                    raise ValueError(
                        "Mixing two distinct weak acids is not supported."
                    )

                weakAcidKa = info.dissociationConstant
                weakAcidConc += analyticalConc

            else:

                if (
                    weakBaseKb is not None
                    and weakBaseKb != info.dissociationConstant
                ):
                    raise ValueError(
                        "Mixing two distinct weak bases is not supported."
                    )

                weakBaseKb = info.dissociationConstant
                weakBaseConc += analyticalConc

    # ---------------------------------------------------------
    # Charge balance
    # ---------------------------------------------------------

    def chargeBalanceResidual(hydrogenConc: float) -> float:

        hydroxideConc = waterIonProduct / hydrogenConc

        weakAcidAnionConc = 0.0

        if weakAcidKa is not None:
            weakAcidAnionConc = (
                weakAcidConc
                * weakAcidKa
                / (hydrogenConc + weakAcidKa)
            )

        weakBaseCationConc = 0.0

        if weakBaseKb is not None:
            conjugateAcidKa = waterIonProduct / weakBaseKb

            weakBaseCationConc = (
                weakBaseConc
                * hydrogenConc
                / (hydrogenConc + conjugateAcidKa)
            )

        positiveCharge = (
            hydrogenConc
            + weakBaseCationConc
            + strongBaseConc
        )

        negativeCharge = (
            hydroxideConc
            + weakAcidAnionConc
            + strongAcidConc
        )

        return positiveCharge - negativeCharge

    # ---------------------------------------------------------
    # Find root
    # ---------------------------------------------------------

    lowPh = -2.0
    highPh = 16.0

    lowResidual = chargeBalanceResidual(10.0 ** (-lowPh))
    highResidual = chargeBalanceResidual(10.0 ** (-highPh))

    while lowResidual < 0.0:
        lowPh -= 2.0

        if lowPh < -100.0:
            raise ArithmeticError("Could not bracket the pH root.")

        lowResidual = chargeBalanceResidual(10.0 ** (-lowPh))

    while highResidual > 0.0:
        highPh += 2.0

        if highPh > 100.0:
            raise ArithmeticError("Could not bracket the pH root.")

        highResidual = chargeBalanceResidual(10.0 ** (-highPh))

    resultingPh = _bisectRoot(
        chargeBalanceResidual,
        lowPh,
        highPh,
    )

    return round(resultingPh, 4)


# =============================================================
# Example
# =============================================================

if __name__ == "__main__":

    aceticAcidSol = SolutionInput(
        speciesName="CH3COOH",
        concentrationMolPerL=0.10,
        volumeMl=50.0,
    )

    halfEquivalenceNaoh = SolutionInput(
        speciesName="NaOH",
        concentrationMolPerL=0.10,
        volumeMl=25.0,
    )

    fullEquivalenceNaoh = SolutionInput(
        speciesName="NaOH",
        concentrationMolPerL=0.10,
        volumeMl=50.0,
    )

    print(
        "Half equivalence:",
        computeResultingPh(aceticAcidSol, halfEquivalenceNaoh),
    )

    print(
        "Full equivalence:",
        computeResultingPh(aceticAcidSol, fullEquivalenceNaoh),
    )