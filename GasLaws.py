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

from math import isfinite, sqrt
from json import load as _jsonLoad
from pathlib import Path as _Path


# =============================================================
# Physical constants
# =============================================================

# Gas constant in L*atm/(mol*K)
GAS_CONSTANT_LATM = 0.082057

# Gas constant in J/(mol*K)
GAS_CONSTANT_J = 8.31446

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

    if not isinstance(valueK, (int, float)) or isinstance(valueK, bool):
        raise ValueError(
            f"{argumentName} must be a number in kelvin, got {valueK!r}."
        )

    valueK = float(valueK)

    if not isfinite(valueK):
        raise ValueError(f"{argumentName} must be finite, got {valueK!r}.")

    if valueK <= MIN_TEMPERATURE_K:
        raise ValueError(
            f"{argumentName} must be strictly greater than 0 K "
            f"(absolute zero); got {valueK!r}. Temperatures in degrees "
            "Celsius are not accepted, convert first with + 273.15."
        )

    return valueK


def _validatePositive(value: float, argumentName: str, unit: str) -> float:
    """Validate a strictly positive finite quantity."""

    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ValueError(
            f"{argumentName} must be a number in {unit}, got {value!r}."
        )

    value = float(value)

    if not isfinite(value):
        raise ValueError(f"{argumentName} must be finite, got {value!r}.")

    if value <= 0.0:
        raise ValueError(
            f"{argumentName} must be strictly positive ({unit}); "
            f"got {value!r}."
        )

    return value


def _validateNonNegative(value: float, argumentName: str, unit: str) -> float:
    """Validate a finite non-negative quantity."""

    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ValueError(
            f"{argumentName} must be a number in {unit}, got {value!r}."
        )

    value = float(value)

    if not isfinite(value):
        raise ValueError(f"{argumentName} must be finite, got {value!r}.")

    if value < 0.0:
        raise ValueError(
            f"{argumentName} cannot be negative ({unit}); got {value!r}."
        )

    return value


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
        validated["pressureAtm"] = _validatePositive(
            pressureAtm, "pressureAtm", "atm"
        )

    if unknown != "volumeLiters":
        validated["volumeLiters"] = _validatePositive(
            volumeLiters, "volumeLiters", "L"
        )

    if unknown != "moles":
        validated["moles"] = _validatePositive(moles, "moles", "mol")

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
        validated["initialPressureAtm"] = _validatePositive(
            initialPressureAtm, "initialPressureAtm", "atm"
        )
    if unknown != "finalPressureAtm":
        validated["finalPressureAtm"] = _validatePositive(
            finalPressureAtm, "finalPressureAtm", "atm"
        )
    if unknown != "initialVolumeLiters":
        validated["initialVolumeLiters"] = _validatePositive(
            initialVolumeLiters, "initialVolumeLiters", "L"
        )
    if unknown != "finalVolumeLiters":
        validated["finalVolumeLiters"] = _validatePositive(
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
        _validateNonNegative(value, f"partialPressuresAtm[{index}]", "atm")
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

    if not isinstance(moleFraction, (int, float)) or isinstance(moleFraction, bool):
        raise ValueError(f"moleFraction must be a number, got {moleFraction!r}.")

    moleFraction = float(moleFraction)

    if not isfinite(moleFraction) or not 0.0 <= moleFraction <= 1.0:
        raise ValueError(
            "moleFraction must be between 0 and 1 inclusive, "
            f"got {moleFraction!r}."
        )

    totalPressureAtm = _validatePositive(totalPressureAtm, "totalPressureAtm", "atm")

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
    volumeLiters = _validatePositive(volumeLiters, "volumeLiters", "L")

    cleaned = [
        _validateNonNegative(value, f"molesOfEachGas[{index}]", "mol")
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
        _validateNonNegative(value, f"partialPressuresAtm[{index}]", "atm")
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

    densityGramsPerLiter = _validatePositive(
        densityGramsPerLiter, "densityGramsPerLiter", "g/L"
    )
    pressureAtm = _validatePositive(pressureAtm, "pressureAtm", "atm")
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

    molarMassGramsPerMole = _validatePositive(
        molarMassGramsPerMole, "molarMassGramsPerMole", "g/mol"
    )
    pressureAtm = _validatePositive(pressureAtm, "pressureAtm", "atm")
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

    molarMassGramsPerMole = _validatePositive(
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

    molarMassOfGas1 = _validatePositive(
        molarMassOfGas1, "molarMassOfGas1", "g/mol"
    )
    molarMassOfGas2 = _validatePositive(
        molarMassOfGas2, "molarMassOfGas2", "g/mol"
    )

    return sqrt(molarMassOfGas2 / molarMassOfGas1)


# =============================================================
# Van der Waals equation of state
# =============================================================

_VANDERWAALS_FILE = _Path(__file__).parent / "VanderwaalsConstants.json"

_vanderwaalsNameToKey: dict[str, str] = {}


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

    if filePath is None:
        filePath = _VANDERWAALS_FILE

    filePath = _Path(filePath)

    if not filePath.is_file():
        raise FileNotFoundError(f"Van der Waals database not found: {filePath}")

    with filePath.open("r", encoding="utf-8") as file:
        rawDatabase = _jsonLoad(file)

    if not isinstance(rawDatabase, dict):
        raise ValueError("Van der Waals database must be a JSON object.")

    database: dict[str, dict[str, float]] = {}

    for gasName, definition in rawDatabase.items():

        key = gasName.strip().lower()

        if not key:
            raise ValueError("Gas names cannot be empty.")

        if key in database:
            raise ValueError(f"Duplicate gas in database: {key}")

        if not isinstance(definition, dict):
            raise ValueError(f"Invalid definition for gas '{key}'.")

        a = definition.get("a")
        b = definition.get("b")

        for name, value, unit in (
            ("a", a, "atm*L^2/mol^2"),
            ("b", b, "L/mol"),
        ):
            if (
                not isinstance(value, (int, float))
                or isinstance(value, bool)
                or not isfinite(value)
                or value <= 0.0
            ):
                raise ValueError(
                    f"Gas '{key}' requires a positive finite '{name}' "
                    f"({unit}); got {value!r}."
                )

        database[key] = {"a": float(a), "b": float(b)}

    return database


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

    if not isinstance(gasName, str):
        raise ValueError(f"gasName must be a string, got {gasName!r}.")

    key = gasName.strip().lower()

    if not key:
        raise ValueError("Gas names cannot be empty.")

    if key in knownVanderwaalsConstants:
        raise ValueError(f"Gas already exists: {key}")

    validated = {}

    for name, value, unit in (
        ("a", aAtmL2PerMol2, "atm*L^2/mol^2"),
        ("b", bLitersPerMol, "L/mol"),
    ):
        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not isfinite(value)
            or value <= 0.0
        ):
            raise ValueError(
                f"Custom gas '{key}' requires a positive finite {name} "
                f"({unit}); got {value!r}."
            )
        validated[name] = float(value)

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

    moles = _validatePositive(moles, "moles", "mol")
    volumeLiters = _validatePositive(volumeLiters, "volumeLiters", "L")
    temperatureK = _validateTemperature(temperatureK, "temperatureK")

    for name, value, unit in (
        ("aAtmL2PerMol2", aAtmL2PerMol2, "atm*L^2/mol^2"),
        ("bLitersPerMol", bLitersPerMol, "L/mol"),
    ):
        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not isfinite(value)
            or value <= 0.0
        ):
            raise ValueError(
                f"{name} must be a positive finite number ({unit}); "
                f"got {value!r}."
            )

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
