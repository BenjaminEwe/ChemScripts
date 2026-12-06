"""
GasLaws.py
==========

Calculators for Chapter 8 of OpenStax Chemistry 2e: gases.

Conventions
-----------
* Pressure inputs/outputs are in atmospheres (atm) unless stated otherwise.
* Volume inputs/outputs are in liters (L) unless stated otherwise.
* Temperature inputs/outputs are in kelvin (K), never degrees Celsius.
* Amounts of substance are in moles (mol).
* Molar masses are in grams per mole (g/mol).

Every function fails hard with a descriptive error when given
physically impossible or inconsistent input, per the project rules.
"""

from math import sqrt
from pathlib import Path as _Path

# Shared numeric input validation (also used by Stoichiometry and the
# database loaders).
from .Validation import validateNumber, validatePositive, validateNonNegative  # noqa: F401
from .DatabaseLoader import loadJsonDatabase, validateNewRegistryKey
from .Constants import GasConstant_atm as GAS_CONSTANT_LATM
from .Constants import GasConstant_kPa as GAS_CONSTANT_J
from json import load as _jsonLoad
from pathlib import Path as _Path


# =============================================================
# Physical constants
# =============================================================

# Gas constants come from chemscripts.Constants (single source of
# truth): GAS_CONSTANT_LATM is R in L*atm/(mol*K), GAS_CONSTANT_J is R
# in J/(mol*K) (numerically equal to kPa*L/(mol*K)).

# Standard temperature and pressure
STP_TEMPERATURE_K = 273.15
STP_PRESSURE_ATM = 1.0

# Absolute zero guard: temperatures must exceed this.
MIN_TEMPERATURE_K = 0.0


# =============================================================
# Shared input validation
# =============================================================

def _validateTemperature(valueK: float, argumentName: str) -> float:
    """Validate a temperature given in kelvin."""

    valueK = validateNumber(valueK, argumentName, "kelvin")

    if valueK <= MIN_TEMPERATURE_K:
        raise ValueError(
            f"{argumentName} must be strictly greater than 0 K "
            f"(absolute zero); got {valueK!r}. Temperatures in degrees "
            "Celsius are not accepted, convert first with + 273.15."
        )

    return valueK


# =============================================================
# Ideal gas law:  P * V = n * R * T
# =============================================================

def solveIdealGas(
    pressureAtm: float | None = None,
    volumeLiters: float | None = None,
    moles: float | None = None,
    temperatureK: float | None = None,
) -> float:
    """
    Solve the ideal gas law P*V = n*R*T for the one missing quantity.

    Exactly one of the four arguments must be None; that is the
    quantity solved for. All others must be given in the units
    documented at module level.

    Returns the missing quantity:
        pressure in atm, volume in L, moles in mol, or temperature in K.
    """

    arguments = {
        "pressureAtm": pressureAtm,
        "volumeLiters": volumeLiters,
        "moles": moles,
        "temperatureK": temperatureK,
    }

    missing = [name for name, value in arguments.items() if value is None]

    if len(missing) != 1:
        if not missing:
            raise ValueError(
                "solveIdealGas is over-determined: exactly one argument "
                "must be None so it can be solved for, but all four were "
                f"given: {arguments}."
            )
        raise ValueError(
            "solveIdealGas needs exactly one unknown: give three of "
            "pressureAtm, volumeLiters, moles, temperatureK and leave "
            f"one as None. None-valued arguments: {missing}."
        )

    unknown = missing[0]

    validated = dict(arguments)

    if unknown != "pressureAtm":
        validated["pressureAtm"] = validatePositive(
            pressureAtm, "pressureAtm", "atm"
        )

    if unknown != "volumeLiters":
        validated["volumeLiters"] = validatePositive(
            volumeLiters, "volumeLiters", "L"
        )

    if unknown != "moles":
        validated["moles"] = validatePositive(moles, "moles", "mol")

    if unknown != "temperatureK":
        validated["temperatureK"] = _validateTemperature(
            temperatureK, "temperatureK"
        )

    p = validated["pressureAtm"]
    v = validated["volumeLiters"]
    n = validated["moles"]
    t = validated["temperatureK"]

    if unknown == "pressureAtm":
        return n * GAS_CONSTANT_LATM * t / v
    if unknown == "volumeLiters":
        return n * GAS_CONSTANT_LATM * t / p
    if unknown == "moles":
        return p * v / (GAS_CONSTANT_LATM * t)
    return p * v / (n * GAS_CONSTANT_LATM)


# =============================================================
# Combined gas law:  (P1 * V1) / T1 = (P2 * V2) / T2
# =============================================================

def combinedGasLaw(
    initialPressureAtm: float | None = None,
    initialVolumeLiters: float | None = None,
    initialTemperatureK: float | None = None,
    finalPressureAtm: float | None = None,
    finalVolumeLiters: float | None = None,
    finalTemperatureK: float | None = None,
) -> float:
    """
    Solve the combined gas law for the one missing state variable.

    Of the six arguments exactly one must be None; that quantity is
    solved for. The other five must be supplied in the units documented
    at module level. Temperature is still absolute (kelvin).

    Returns the solved-for quantity (atm, L or K).
    """

    arguments = {
        "initialPressureAtm": initialPressureAtm,
        "initialVolumeLiters": initialVolumeLiters,
        "initialTemperatureK": initialTemperatureK,
        "finalPressureAtm": finalPressureAtm,
        "finalVolumeLiters": finalVolumeLiters,
        "finalTemperatureK": finalTemperatureK,
    }

    missing = [name for name, value in arguments.items() if value is None]

    if len(missing) != 1:
        if not missing:
            raise ValueError(
                "combinedGasLaw is over-determined: exactly one argument "
                "must be None. Given: {arguments}.".format(arguments=arguments)
            )
        raise ValueError(
            "combinedGasLaw needs exactly one unknown, but these are "
            f"still None: {missing}."
        )

    unknown = missing[0]

    # Mirror rule: a value and its matching final/initial partner are
    # both required unless one of them is the unknown itself.
    pairs = [
        ("initialPressureAtm", "finalPressureAtm"),
        ("initialVolumeLiters", "finalVolumeLiters"),
        ("initialTemperatureK", "finalTemperatureK"),
    ]

    for firstName, secondName in pairs:
        for givenName in (firstName, secondName):
            if unknown != givenName and arguments[givenName] is None:
                raise ValueError(
                    f"combinedGasLaw requires {givenName} unless it is "
                    f"the unknown; it is None and the unknown is "
                    f"'{unknown}'."
                )

    validated = dict(arguments)

    if unknown != "initialPressureAtm":
        validated["initialPressureAtm"] = validatePositive(
            initialPressureAtm, "initialPressureAtm", "atm"
        )
    if unknown != "finalPressureAtm":
        validated["finalPressureAtm"] = validatePositive(
            finalPressureAtm, "finalPressureAtm", "atm"
        )
    if unknown != "initialVolumeLiters":
        validated["initialVolumeLiters"] = validatePositive(
            initialVolumeLiters, "initialVolumeLiters", "L"
        )
    if unknown != "finalVolumeLiters":
        validated["finalVolumeLiters"] = validatePositive(
            finalVolumeLiters, "finalVolumeLiters", "L"
        )
    if unknown != "initialTemperatureK":
        validated["initialTemperatureK"] = _validateTemperature(
            initialTemperatureK, "initialTemperatureK"
        )
    if unknown != "finalTemperatureK":
        validated["finalTemperatureK"] = _validateTemperature(
            finalTemperatureK, "finalTemperatureK"
        )

    p1 = validated["initialPressureAtm"]
    v1 = validated["initialVolumeLiters"]
    t1 = validated["initialTemperatureK"]
    p2 = validated["finalPressureAtm"]
    v2 = validated["finalVolumeLiters"]
    t2 = validated["finalTemperatureK"]

    if unknown == "initialPressureAtm":
        return p2 * v2 * t1 / (v1 * t2)
    if unknown == "initialVolumeLiters":
        return p2 * v2 * t1 / (p1 * t2)
    if unknown == "initialTemperatureK":
        return p1 * v1 * t2 / (p2 * v2)
    if unknown == "finalPressureAtm":
        return p1 * v1 * t2 / (v2 * t1)
    if unknown == "finalVolumeLiters":
        return p1 * v1 * t2 / (p2 * t1)
    return p2 * v2 * t1 / (p1 * v1)


# =============================================================
# Dalton's law of partial pressures
# =============================================================

def totalPressureFromPartialPressures(
    partialPressuresAtm: list[float],
) -> float:
    """
    Sum partial pressures (atm) into the total pressure (atm).
    List must not be empty; each entry must be non-negative.
    """

    if not isinstance(partialPressuresAtm, (list, tuple)):
        raise ValueError(
            "partialPressuresAtm must be a list of partial pressures "
            f"in atm, got {type(partialPressuresAtm).__name__}."
        )

    if len(partialPressuresAtm) == 0:
        raise ValueError("partialPressuresAtm must contain at least one value.")

    cleaned = [
        validateNonNegative(value, f"partialPressuresAtm[{index}]", "atm")
        for index, value in enumerate(partialPressuresAtm)
    ]

    return sum(cleaned)


def partialPressureFromMoleFraction(
    moleFraction: float,
    totalPressureAtm: float,
) -> float:
    """
    Dalton's law: partial pressure = mole fraction * total pressure.

    Returns the partial pressure in atm.
    """

    moleFraction = validateNumber(moleFraction, "moleFraction")

    if not 0.0 <= moleFraction <= 1.0:
        raise ValueError(
            "moleFraction must be between 0 and 1 inclusive, "
            f"got {moleFraction!r}."
        )

    totalPressureAtm = validatePositive(totalPressureAtm, "totalPressureAtm", "atm")

    return moleFraction * totalPressureAtm


def partialPressuresFromMoles(
    molesOfEachGas: list[float],
    temperatureK: float,
    volumeLiters: float,
) -> list[float]:
    """
    Compute each gas's partial pressure (atm) from a list of mole
    amounts sharing one container: P_i = n_i * R * T / V.

    Returns partial pressures in atm, in the same order as the input.
    """

    if not isinstance(molesOfEachGas, (list, tuple)) or len(molesOfEachGas) == 0:
        raise ValueError(
            "molesOfEachGas must be a non-empty list of mole amounts."
        )

    temperatureK = _validateTemperature(temperatureK, "temperatureK")
    volumeLiters = validatePositive(volumeLiters, "volumeLiters", "L")

    cleaned = [
        validateNonNegative(value, f"molesOfEachGas[{index}]", "mol")
        for index, value in enumerate(molesOfEachGas)
    ]

    if sum(cleaned) <= 0.0:
        raise ValueError(
            "Total moles must be greater than zero, got "
            f"{sum(cleaned)!r}."
        )

    return [
        n * GAS_CONSTANT_LATM * temperatureK / volumeLiters
        for n in cleaned
    ]


def moleFractionsFromPartialPressures(
    partialPressuresAtm: list[float],
) -> list[float]:
    """
    Convert a list of partial pressures (atm) of a gas mixture into
    mole fractions (x_i = P_i / P_total). Sums to 1 up to rounding.
    """

    if not isinstance(partialPressuresAtm, (list, tuple)) or len(partialPressuresAtm) == 0:
        raise ValueError(
            "partialPressuresAtm must be a non-empty list of pressures in atm."
        )

    cleaned = [
        validateNonNegative(value, f"partialPressuresAtm[{index}]", "atm")
        for index, value in enumerate(partialPressuresAtm)
    ]

    total = sum(cleaned)

    if total <= 0.0:
        raise ValueError(
            "Total pressure must be greater than zero, got "
            f"{total!r}. All-zero partial pressures are not a gas mixture."
        )

    return [value / total for value in cleaned]


# =============================================================
# Gas density and molar mass
# =============================================================

def molarMassFromDensity(
    densityGramsPerLiter: float,
    pressureAtm: float,
    temperatureK: float,
) -> float:
    """
    From the ideal gas law, M = mRT/PV = dRT/P.

    Returns molar mass in g/mol.
    """

    densityGramsPerLiter = validatePositive(
        densityGramsPerLiter, "densityGramsPerLiter", "g/L"
    )
    pressureAtm = validatePositive(pressureAtm, "pressureAtm", "atm")
    temperatureK = _validateTemperature(temperatureK, "temperatureK")

    return densityGramsPerLiter * GAS_CONSTANT_LATM * temperatureK / pressureAtm


def densityFromMolarMass(
    molarMassGramsPerMole: float,
    pressureAtm: float,
    temperatureK: float,
) -> float:
    """
    From the ideal gas law, d = M*P / (R*T).

    Returns density in g/L.
    """

    molarMassGramsPerMole = validatePositive(
        molarMassGramsPerMole, "molarMassGramsPerMole", "g/mol"
    )
    pressureAtm = validatePositive(pressureAtm, "pressureAtm", "atm")
    temperatureK = _validateTemperature(temperatureK, "temperatureK")

    return molarMassGramsPerMole * pressureAtm / (GAS_CONSTANT_LATM * temperatureK)


# =============================================================
# Kinetic molecular theory: rms speed and Graham's law
# =============================================================

def rmsSpeed(
    molarMassGramsPerMole: float,
    temperatureK: float,
) -> float:
    """
    Root-mean-square molecular speed, v_rms = sqrt(3*R*T / M).

    Molar mass in g/mol, temperature in K. Returns speed in m/s.
    """

    molarMassGramsPerMole = validatePositive(
        molarMassGramsPerMole, "molarMassGramsPerMole", "g/mol"
    )
    temperatureK = _validateTemperature(temperatureK, "temperatureK")

    molarMassKgPerMole = molarMassGramsPerMole / 1000.0

    return sqrt(3.0 * GAS_CONSTANT_J * temperatureK / molarMassKgPerMole)


def effusionRateRatio(
    molarMassOfGas1: float,
    molarMassOfGas2: float,
) -> float:
    """
    Graham's law of effusion:

        rate1 / rate2 = sqrt(M2 / M1)

    Both molar masses in g/mol. Returns the ratio of effusion rates
    (gas 1 effuses this many times faster than gas 2).
    """

    molarMassOfGas1 = validatePositive(
        molarMassOfGas1, "molarMassOfGas1", "g/mol"
    )
    molarMassOfGas2 = validatePositive(
        molarMassOfGas2, "molarMassOfGas2", "g/mol"
    )

    return sqrt(molarMassOfGas2 / molarMassOfGas1)


# =============================================================
# Van der Waals equation of state
# =============================================================

_VANDERWAALS_FILE = _Path(__file__).parent / "VanderwaalsConstants.json"

_vanderwaalsNameToKey: dict[str, str] = {}


def _buildGasEntry(key: str, definition: dict) -> dict[str, float]:
    """Validate one raw van der Waals definition and build its entry."""

    a = definition.get("a")
    b = definition.get("b")

    validatePositive(a, f"Gas '{key}' constant 'a'", "atm*L^2/mol^2")
    validatePositive(b, f"Gas '{key}' constant 'b'", "L/mol")

    return {"a": float(a), "b": float(b)}


def loadVanderwaalsDatabase(
    filePath: str | _Path | None = None,
) -> dict[str, dict[str, float]]:
    """
    Load van der Waals constants from a JSON file.

    Defaults to VanderwaalsConstants.json next to this module. Returns
    a mapping from lower-case gas name to {'a': ..., 'b': ...} where

        a  ->  atm*L^2/mol^2   (attraction correction)
        b  ->  L/mol           (molecular volume correction)
    """

    return loadJsonDatabase(
        filePath,
        defaultFilePath=_VANDERWAALS_FILE,
        label="Van der Waals",
        buildEntry=_buildGasEntry,
        normalizeKey=str.lower,
    )


# Loaded once at import time.
knownVanderwaalsConstants = loadVanderwaalsDatabase()


def getVanderwaalsConstants(gasName: str) -> dict[str, float]:
    """
    Look up van der Waals constants (a in atm*L^2/mol^2,
    b in L/mol) for a gas by name, case-insensitive.

    Raises KeyError with the list of known gases on a miss.
    """

    if not isinstance(gasName, str):
        raise ValueError(f"gasName must be a string, got {gasName!r}.")

    key = gasName.strip().lower()

    if key not in knownVanderwaalsConstants:
        raise KeyError(
            f"Unknown gas '{gasName}'. Known gases: "
            f"{sorted(knownVanderwaalsConstants)}. Register a custom gas "
            "with createCustomGas()."
        )

    return dict(knownVanderwaalsConstants[key])


def createCustomGas(
    gasName: str,
    aAtmL2PerMol2: float,
    bLitersPerMol: float,
) -> dict[str, float]:
    """
    Register van der Waals constants for a custom gas for this session,
    mirroring createCustomSpecies() in Titration.py.

    a in atm*L^2/mol^2, b in L/mol.
    """

    key = validateNewRegistryKey(
        knownVanderwaalsConstants, gasName, label="Gas", normalizeKey=str.lower
    )

    validated = {}

    validated["a"] = validatePositive(
        aAtmL2PerMol2, f"Custom gas '{key}' constant 'a'", "atm*L^2/mol^2"
    )
    validated["b"] = validatePositive(
        bLitersPerMol, f"Custom gas '{key}' constant 'b'", "L/mol"
    )

    knownVanderwaalsConstants[key] = validated
    return dict(validated)


def vanDerWaalsPressure(
    moles: float,
    volumeLiters: float,
    temperatureK: float,
    aAtmL2PerMol2: float,
    bLitersPerMol: float,
) -> float:
    """
    Solve the van der Waals equation for pressure:

        (P + a*n^2/V^2) * (V - n*b) = n*R*T

        =>  P = n*R*T / (V - n*b)  -  a*n^2 / V^2

    a in atm*L^2/mol^2, b in L/mol. Returns pressure in atm.
    Raises ValueError if n*b >= V (no physical solution: the excluded
    molecular volume consumes the whole container).
    """

    moles = validatePositive(moles, "moles", "mol")
    volumeLiters = validatePositive(volumeLiters, "volumeLiters", "L")
    temperatureK = _validateTemperature(temperatureK, "temperatureK")

    aAtmL2PerMol2 = validatePositive(
        aAtmL2PerMol2, "aAtmL2PerMol2", "atm*L^2/mol^2"
    )
    bLitersPerMol = validatePositive(bLitersPerMol, "bLitersPerMol", "L/mol")

    excludedVolume = moles * float(bLitersPerMol)

    if excludedVolume >= volumeLiters:
        raise ValueError(
            "No physical van der Waals solution: the excluded molecular "
            f"volume n*b = {excludedVolume!r} L is not smaller than the "
            f"container volume V = {volumeLiters!r} L. "
            f"(n = {moles!r} mol, b = {bLitersPerMol!r} L/mol.)"
        )

    attractionTerm = (
        float(aAtmL2PerMol2) * moles * moles / (volumeLiters * volumeLiters)
    )

    return moles * GAS_CONSTANT_LATM * temperatureK / (volumeLiters - excludedVolume) - attractionTerm


def vanDerWaalsPressureByGasName(
    gasName: str,
    moles: float,
    volumeLiters: float,
    temperatureK: float,
) -> float:
    """
    vanDerWaalsPressure() with the constants looked up by gas name.
    Returns pressure in atm.
    """

    constants = getVanderwaalsConstants(gasName)

    return vanDerWaalsPressure(
        moles=moles,
        volumeLiters=volumeLiters,
        temperatureK=temperatureK,
        aAtmL2PerMol2=constants["a"],
        bLitersPerMol=constants["b"],
    )
