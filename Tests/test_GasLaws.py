"""
Tests for GasLaws.py (Chapter 8 of OpenStax Chemistry 2e).

Runs standalone with `python Tests/test_GasLaws.py` or collects under
pytest. Expected values are computed independently inside each test
from the textbook formulas, plus a few worked answers from the book
called out in comments.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from GasLaws import (  # noqa: E402
    GAS_CONSTANT_J,
    GAS_CONSTANT_LATM,
    combinedGasLaw,
    createCustomGas,
    densityFromMolarMass,
    effusionRateRatio,
    getVanderwaalsConstants,
    knownVanderwaalsConstants,
    molarMassFromDensity,
    moleFractionsFromPartialPressures,
    partialPressureFromMoleFraction,
    partialPressuresFromMoles,
    rmsSpeed,
    solveIdealGas,
    totalPressureFromPartialPressures,
    vanDerWaalsPressure,
    vanDerWaalsPressureByGasName,
)


TOL = 1e-9


def _close(actual: float, expected: float, tolerance: float = TOL) -> None:
    assert actual != 0 or expected == 0, "actual was 0"
    relativeError = abs(actual - expected) / abs(expected)
    assert relativeError <= tolerance, (
        f"expected {expected!r}, got {actual!r} "
        f"(relative error {relativeError:.3e} > {tolerance:.1e})"
    )


# =============================================================
# Ideal gas law
# =============================================================

def testIdealGasSolveVolume():
    # OpenStax Example 8.5: a balloon with 0.562 mol He at 25 degC and
    # 1.44 atm -> 9.55 L (book value, checked to rounding).
    volume = solveIdealGas(
        pressureAtm=1.44, moles=0.562, temperatureK=298.15
    )
    _close(volume, 0.562 * GAS_CONSTANT_LATM * 298.15 / 1.44)
    assert abs(volume - 9.55) < 0.01, f"book value 9.55 L, got {volume!r}"


def testIdealGasSolvePressure():
    pressure = solveIdealGas(
        volumeLiters=10.0, moles=1.0, temperatureK=273.15
    )
    _close(pressure, 1.0 * GAS_CONSTANT_LATM * 273.15 / 10.0)


def testIdealGasSolveMoles():
    # OpenStax Example 8.6 style: how many moles at 1.00 atm, 25.0 L,
    # 300 K? Independent expectation computed by hand.
    expected = 1.00 * 25.0 / (GAS_CONSTANT_LATM * 300.0)
    _close(solveIdealGas(pressureAtm=1.0, volumeLiters=25.0, temperatureK=300.0), expected)


def testIdealGasSolveTemperature():
    expected = 1.5 * 8.0 / (2.0 * GAS_CONSTANT_LATM)
    _close(solveIdealGas(pressureAtm=1.5, volumeLiters=8.0, moles=2.0), expected)


def testIdealGasRoundTrip():
    # Solving for any variable then plugging back must reproduce inputs.
    p = solveIdealGas(volumeLiters=3.3, moles=0.4, temperatureK=350.0)
    _close(solveIdealGas(pressureAtm=p, volumeLiters=3.3, temperatureK=350.0), 0.4)


def testIdealGasRejectsOverAndUnderDetermined():
    for badCall in (
        lambda: solveIdealGas(1.0, 2.0, 3.0, 4.0),  # nothing to solve
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=2.0),  # too few
    ):
        try:
            badCall()
        except ValueError as error:
            assert "None" in str(error), str(error)
        else:
            raise AssertionError("solveIdealGas accepted a bad argument set")


def testIdealGasRejectsNonPhysicalInputs():
    for badCall in (
        lambda: solveIdealGas(pressureAtm=-1.0, volumeLiters=2.0, temperatureK=300.0),
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=0.0, temperatureK=300.0),
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=2.0, moles=-2.0),
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=2.0, temperatureK=0.0),
        lambda: solveIdealGas(pressureAtm=float("nan"), volumeLiters=2.0, temperatureK=300.0),
    ):
        try:
            badCall()
        except ValueError:
            pass
        else:
            raise AssertionError("solveIdealGas accepted non-physical input")


# =============================================================
# Combined gas law
# =============================================================

def testCombinedGasLawSolveFinalVolume():
    # A balloon: 1.00 atm, 5.0 L, 298 K -> 0.800 atm, unknown V, 250 K.
    expected = (1.00 * 5.0 * 250.0) / (0.800 * 298.0)
    _close(
        combinedGasLaw(
            initialPressureAtm=1.00,
            initialVolumeLiters=5.0,
            initialTemperatureK=298.0,
            finalPressureAtm=0.800,
            finalTemperatureK=250.0,
        ),
        expected,
    )


def testCombinedGasLawSolveInitialPressure():
    # P1 = P2*V2*T1/(V1*T2), from P1*V1/T1 = P2*V2/T2.
    expected = (0.950 * 2.10 * 310.0) / (4.20 * 290.0)
    _close(
        combinedGasLaw(
            initialVolumeLiters=4.20,
            initialTemperatureK=310.0,
            finalPressureAtm=0.950,
            finalVolumeLiters=2.10,
            finalTemperatureK=290.0,
        ),
        expected,
    )


def testCombinedGasLawRequiresPairedInputs():
    try:
        combinedGasLaw(
            initialPressureAtm=1.0,
            initialVolumeLiters=5.0,
            finalPressureAtm=2.0,
            finalTemperatureK=300.0,
        )
    except ValueError as error:
        assert "initialTemperatureK" in str(error), str(error)
    else:
        raise AssertionError("combinedGasLaw accepted unpaired missing input")


# =============================================================
# Dalton's law
# =============================================================

def testTotalPressureFromPartials():
    # OpenStax Example 8.11 style: 0.200 atm N2 + 0.050 atm O2.
    _close(totalPressureFromPartialPressures([0.200, 0.050]), 0.250)


def testPartialPressureFromMoleFraction():
    # Mole fraction 0.80 He in a 1.20 atm mixture.
    _close(partialPressureFromMoleFraction(0.80, 1.20), 0.96)


def testPartialPressuresFromMoles():
    # 1 mol N2 and 3 mol H2 in 10.0 L at 300 K: each partial = n*R*T/V.
    partials = partialPressuresFromMoles(
        [1.0, 3.0], temperatureK=300.0, volumeLiters=10.0
    )
    _close(partials[0], 1.0 * GAS_CONSTANT_LATM * 300.0 / 10.0)
    _close(partials[1], 3.0 * GAS_CONSTANT_LATM * 300.0 / 10.0)
    _close(sum(partials), solveIdealGas(moles=4.0, volumeLiters=10.0, temperatureK=300.0))


def testMoleFractionsFromPartialsSumToOne():
    fractions = moleFractionsFromPartialPressures([0.200, 0.050, 0.750])
    _close(sum(fractions), 1.0)
    _close(fractions[0], 0.2)
    _close(fractions[2], 0.75)


def testDaltonRejectsBadInput():
    for badCall in (
        lambda: totalPressureFromPartialPressures([]),
        lambda: totalPressureFromPartialPressures([-0.1, 0.5]),
        lambda: partialPressureFromMoleFraction(1.5, 1.0),
        lambda: partialPressuresFromMoles([], 300.0, 10.0),
        lambda: partialPressuresFromMoles([0.0, 0.0], 300.0, 10.0),
    ):
        try:
            badCall()
        except ValueError:
            pass
        else:
            raise AssertionError(f"accepted bad input: {badCall}")


# =============================================================
# Density and molar mass
# =============================================================

def testMolarMassFromDensity():
    # OpenStax Example 8.8 style: a gas with d = 1.96 g/L at 1.00 atm
    # and 273.15 K should come out near 44 g/mol (CO2-like).
    molarMass = molarMassFromDensity(1.96, pressureAtm=1.00, temperatureK=273.15)
    assert abs(molarMass - 44.0) < 0.1, f"expected ~44 g/mol, got {molarMass!r}"


def testDensityRoundTrip():
    density = densityFromMolarMass(32.0, pressureAtm=1.5, temperatureK=310.0)
    _close(
        molarMassFromDensity(density, pressureAtm=1.5, temperatureK=310.0),
        32.0,
    )


def testDensityOfAirLikeMixture():
    # Dry air ~28.97 g/mol at 1 atm, 20 degC -> ~1.20 g/L (textbook value).
    density = densityFromMolarMass(28.97, pressureAtm=1.0, temperatureK=293.15)
    assert abs(density - 1.20) < 0.01, f"expected ~1.20 g/L, got {density!r}"


# =============================================================
# Kinetic molecular theory
# =============================================================

def testRmsSpeedOfNitrogen():
    # N2 at 25 degC: ~515 m/s (OpenStax Example 8.13-style value).
    speed = rmsSpeed(28.014, 298.15)
    expected = (3.0 * GAS_CONSTANT_J * 298.15 / 0.028014) ** 0.5
    _close(speed, expected, tolerance=1e-4)
    assert abs(speed - 515.0) < 1.0, f"expected ~515 m/s, got {speed!r}"


def testRmsSpeedRanksGasesCorrectly():
    # Lighter gases move faster at the same temperature.
    assert rmsSpeed(4.0026, 300.0) > rmsSpeed(28.014, 300.0) > rmsSpeed(83.798, 300.0)


def testGrahamsLawHydrogenVsOxygen():
    # H2 (2.016 g/mol) effuses nearly 4 times faster than O2 (32.00 g/mol).
    ratio = effusionRateRatio(2.016, 32.00)
    _close(ratio, (32.00 / 2.016) ** 0.5)
    assert 3.98 < ratio < 4.0, f"expected ~3.98, got {ratio!r}"


def testGrahamsLawExactMasses():
    # With M2 = 4*M1 exactly, the ratio is exactly 2.
    _close(effusionRateRatio(1.0, 4.0), 2.0)


def testGrahamsLawUnknownGas():
    # OpenStax Example 8.14 style: an unknown gas effuses 0.64 times as
    # fast as O2 -> M = 32 / 0.64^2 ~ 78 g/mol. Invert Graham's law.
    ratio = effusionRateRatio(78.0, 32.00)
    assert abs(ratio - 0.64) < 0.005, f"expected ~0.64, got {ratio!r}"


# =============================================================
# Van der Waals equation
# =============================================================

def testVanDerWaalsApproachesIdealAtLowDensity():
    ideal = solveIdealGas(moles=0.01, volumeLiters=25.0, temperatureK=300.0)
    real = vanDerWaalsPressure(
        moles=0.01, volumeLiters=25.0, temperatureK=300.0,
        aAtmL2PerMol2=3.59, bLitersPerMol=0.0427,
    )
    assert abs(real - ideal) / ideal < 1e-4, (real, ideal)


def testVanDerWaalsCO2DeviatesFromIdeal():
    # OpenStax Example 8.15-style check: 1.00 mol CO2 in 1.00 L at 300 K.
    constants = getVanderwaalsConstants("co2")
    real = vanDerWaalsPressure(
        moles=1.0, volumeLiters=1.0, temperatureK=300.0,
        aAtmL2PerMol2=constants["a"], bLitersPerMol=constants["b"],
    )
    ideal = solveIdealGas(moles=1.0, volumeLiters=1.0, temperatureK=300.0)
    # Independent inline computation of the van der Waals pressure:
    expected = 1.0 * GAS_CONSTANT_LATM * 300.0 / (1.0 - 0.0427) - 3.59
    _close(real, expected)
    # Attraction dominates here: real pressure below ideal (book result).
    assert real < ideal, f"real {real!r} should be below ideal {ideal!r} for CO2 here"


def testVanDerWaalsByGasNameAndCustomGas():
    _close(
        vanDerWaalsPressureByGasName("N2", 1.0, 10.0, 273.15),
        vanDerWaalsPressure(
            1.0, 10.0, 273.15,
            aAtmL2PerMol2=1.39, bLitersPerMol=0.0391,
        ),
    )

    createCustomGas("myWeirdGas", aAtmL2PerMol2=1.0, bLitersPerMol=0.01)
    _close(
        vanDerWaalsPressureByGasName("MyWeirdGas", 2.0, 5.0, 400.0),
        2.0 * GAS_CONSTANT_LATM * 400.0 / (5.0 - 0.02) - 1.0 * 4.0 / 25.0,
    )

    try:
        createCustomGas("myweirdgas", 1.0, 0.01)
    except ValueError as error:
        assert "already exists" in str(error)
    else:
        raise AssertionError("createCustomGas allowed a duplicate")


def testVanDerWaalsRejectsImpossibleState():
    # n*b >= V has no physical solution.
    try:
        vanDerWaalsPressure(
            moles=10.0, volumeLiters=0.3, temperatureK=300.0,
            aAtmL2PerMol2=1.0, bLitersPerMol=0.0318,
        )
    except ValueError as error:
        assert "excluded molecular volume" in str(error)
    else:
        raise AssertionError("van der Waals accepted n*b >= V")


def testDatabasesAreSane():
    assert len(knownVanderwaalsConstants) >= 10
    for gas, constants in knownVanderwaalsConstants.items():
        assert 0.0 < constants["a"] < 100.0, gas
        assert 0.0 < constants["b"] < 1.0, gas


if __name__ == "__main__":
    tests = [
        (name, function)
        for name, function in sorted(globals().items())
        if name.startswith("test") and callable(function)
    ]

    failures = 0

    for name, function in tests:
        try:
            function()
            print(f"PASS  {name}")
        except AssertionError as error:
            failures += 1
            print(f"FAIL  {name}: {error}")

    print(f"\n{len(tests) - failures}/{len(tests)} tests passed.")

    sys.exit(1 if failures else 0)
