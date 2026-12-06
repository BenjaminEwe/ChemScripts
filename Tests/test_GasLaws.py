"""
Tests for GasLaws.py (Chapter 8 of OpenStax Chemistry 2e).

Collected and run with pytest (`python -m pytest`). Expected values are
computed independently inside each test from the textbook formulas, plus
a few worked answers from the book called out in comments.
"""

import pytest

from chemscripts.GasLaws import (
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


# =============================================================
# Ideal gas law
# =============================================================

def test_ideal_gas_solve_volume():
    # OpenStax Example 8.5: a balloon with 0.562 mol He at 25 degC and
    # 1.44 atm -> 9.55 L (book value, checked to rounding).
    volume = solveIdealGas(pressureAtm=1.44, moles=0.562, temperatureK=298.15)
    assert volume == pytest.approx(0.562 * GAS_CONSTANT_LATM * 298.15 / 1.44, rel=TOL)
    assert volume == pytest.approx(9.55, abs=0.01)


def test_ideal_gas_solve_pressure():
    pressure = solveIdealGas(volumeLiters=10.0, moles=1.0, temperatureK=273.15)
    assert pressure == pytest.approx(1.0 * GAS_CONSTANT_LATM * 273.15 / 10.0, rel=TOL)


def test_ideal_gas_solve_moles():
    # OpenStax Example 8.6 style: how many moles at 1.00 atm, 25.0 L,
    # 300 K? Independent expectation computed by hand.
    expected = 1.00 * 25.0 / (GAS_CONSTANT_LATM * 300.0)
    assert solveIdealGas(pressureAtm=1.0, volumeLiters=25.0, temperatureK=300.0) == pytest.approx(expected, rel=TOL)


def test_ideal_gas_solve_temperature():
    expected = 1.5 * 8.0 / (2.0 * GAS_CONSTANT_LATM)
    assert solveIdealGas(pressureAtm=1.5, volumeLiters=8.0, moles=2.0) == pytest.approx(expected, rel=TOL)


def test_ideal_gas_round_trip():
    # Solving for any variable then plugging back must reproduce inputs.
    pressure = solveIdealGas(volumeLiters=3.3, moles=0.4, temperatureK=350.0)
    assert solveIdealGas(pressureAtm=pressure, volumeLiters=3.3, temperatureK=350.0) == pytest.approx(0.4, rel=TOL)


def test_ideal_gas_rejects_over_and_under_determined():
    with pytest.raises(ValueError, match="over-determined"):
        solveIdealGas(1.0, 2.0, 3.0, 4.0)  # nothing to solve
    with pytest.raises(ValueError, match="needs exactly one unknown"):
        solveIdealGas(pressureAtm=1.0, volumeLiters=2.0)  # too few


def test_ideal_gas_rejects_non_physical_inputs():
    badCalls = [
        lambda: solveIdealGas(pressureAtm=-1.0, volumeLiters=2.0, temperatureK=300.0),
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=0.0, temperatureK=300.0),
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=2.0, moles=-2.0),
        lambda: solveIdealGas(pressureAtm=1.0, volumeLiters=2.0, temperatureK=0.0),
        lambda: solveIdealGas(pressureAtm=float("nan"), volumeLiters=2.0, temperatureK=300.0),
    ]
    for badCall in badCalls:
        with pytest.raises(ValueError):
            badCall()


# =============================================================
# Combined gas law
# =============================================================

def test_combined_gas_law_solve_final_volume():
    # A balloon: 1.00 atm, 5.0 L, 298 K -> 0.800 atm, unknown V, 250 K.
    expected = (1.00 * 5.0 * 250.0) / (0.800 * 298.0)
    result = combinedGasLaw(
        initialPressureAtm=1.00,
        initialVolumeLiters=5.0,
        initialTemperatureK=298.0,
        finalPressureAtm=0.800,
        finalTemperatureK=250.0,
    )
    assert result == pytest.approx(expected, rel=TOL)


def test_combined_gas_law_solve_initial_pressure():
    # P1 = P2*V2*T1/(V1*T2), from P1*V1/T1 = P2*V2/T2.
    expected = (0.950 * 2.10 * 310.0) / (4.20 * 290.0)
    result = combinedGasLaw(
        initialVolumeLiters=4.20,
        initialTemperatureK=310.0,
        finalPressureAtm=0.950,
        finalVolumeLiters=2.10,
        finalTemperatureK=290.0,
    )
    assert result == pytest.approx(expected, rel=TOL)


def test_combined_gas_law_requires_paired_inputs():
    with pytest.raises(ValueError, match="initialTemperatureK"):
        combinedGasLaw(
            initialPressureAtm=1.0,
            initialVolumeLiters=5.0,
            finalPressureAtm=2.0,
            finalTemperatureK=300.0,
        )


# =============================================================
# Dalton's law
# =============================================================

def test_total_pressure_from_partials():
    # OpenStax Example 8.11 style: 0.200 atm N2 + 0.050 atm O2.
    assert totalPressureFromPartialPressures([0.200, 0.050]) == pytest.approx(0.250, rel=TOL)


def test_partial_pressure_from_mole_fraction():
    # Mole fraction 0.80 He in a 1.20 atm mixture.
    assert partialPressureFromMoleFraction(0.80, 1.20) == pytest.approx(0.96, rel=TOL)


def test_partial_pressures_from_moles():
    # 1 mol N2 and 3 mol H2 in 10.0 L at 300 K: each partial = n*R*T/V.
    partials = partialPressuresFromMoles([1.0, 3.0], temperatureK=300.0, volumeLiters=10.0)
    assert partials[0] == pytest.approx(1.0 * GAS_CONSTANT_LATM * 300.0 / 10.0, rel=TOL)
    assert partials[1] == pytest.approx(3.0 * GAS_CONSTANT_LATM * 300.0 / 10.0, rel=TOL)
    assert sum(partials) == pytest.approx(
        solveIdealGas(moles=4.0, volumeLiters=10.0, temperatureK=300.0), rel=TOL
    )


def test_mole_fractions_from_partials_sum_to_one():
    fractions = moleFractionsFromPartialPressures([0.200, 0.050, 0.750])
    assert sum(fractions) == pytest.approx(1.0, rel=TOL)
    assert fractions[0] == pytest.approx(0.2, rel=TOL)
    assert fractions[2] == pytest.approx(0.75, rel=TOL)


def test_dalton_rejects_bad_input():
    badCalls = [
        lambda: totalPressureFromPartialPressures([]),
        lambda: totalPressureFromPartialPressures([-0.1, 0.5]),
        lambda: partialPressureFromMoleFraction(1.5, 1.0),
        lambda: partialPressuresFromMoles([], 300.0, 10.0),
        lambda: partialPressuresFromMoles([0.0, 0.0], 300.0, 10.0),
    ]
    for badCall in badCalls:
        with pytest.raises(ValueError):
            badCall()


# =============================================================
# Density and molar mass
# =============================================================

def test_molar_mass_from_density():
    # OpenStax Example 8.8 style: a gas with d = 1.96 g/L at 1.00 atm
    # and 273.15 K should come out near 44 g/mol (CO2-like).
    molarMass = molarMassFromDensity(1.96, pressureAtm=1.00, temperatureK=273.15)
    assert molarMass == pytest.approx(44.0, abs=0.1)


def test_density_round_trip():
    density = densityFromMolarMass(32.0, pressureAtm=1.5, temperatureK=310.0)
    assert molarMassFromDensity(density, pressureAtm=1.5, temperatureK=310.0) == pytest.approx(32.0, rel=TOL)


def test_density_of_air_like_mixture():
    # Dry air ~28.97 g/mol at 1 atm, 20 degC -> ~1.20 g/L (textbook value).
    density = densityFromMolarMass(28.97, pressureAtm=1.0, temperatureK=293.15)
    assert density == pytest.approx(1.20, abs=0.01)


# =============================================================
# Kinetic molecular theory
# =============================================================

def test_rms_speed_of_nitrogen():
    # N2 at 25 degC: ~515 m/s (OpenStax Example 8.13-style value).
    speed = rmsSpeed(28.014, 298.15)
    expected = (3.0 * GAS_CONSTANT_J * 298.15 / 0.028014) ** 0.5
    assert speed == pytest.approx(expected, rel=1e-4)
    assert speed == pytest.approx(515.0, abs=1.0)


def test_rms_speed_ranks_gases_correctly():
    # Lighter gases move faster at the same temperature.
    assert rmsSpeed(4.0026, 300.0) > rmsSpeed(28.014, 300.0) > rmsSpeed(83.798, 300.0)


def test_grahams_law_hydrogen_vs_oxygen():
    # H2 (2.016 g/mol) effuses nearly 4 times faster than O2 (32.00 g/mol).
    ratio = effusionRateRatio(2.016, 32.00)
    assert ratio == pytest.approx((32.00 / 2.016) ** 0.5, rel=TOL)
    assert ratio == pytest.approx(3.99, abs=0.01)


def test_grahams_law_exact_masses():
    # With M2 = 4*M1 exactly, the ratio is exactly 2.
    assert effusionRateRatio(1.0, 4.0) == pytest.approx(2.0, rel=TOL)


def test_grahams_law_unknown_gas():
    # OpenStax Example 8.14 style: an unknown gas effuses 0.64 times as
    # fast as O2 -> M = 32 / 0.64^2 ~ 78 g/mol. Invert Graham's law.
    ratio = effusionRateRatio(78.0, 32.00)
    assert ratio == pytest.approx(0.64, abs=0.005)


# =============================================================
# Van der Waals equation
# =============================================================

def test_van_der_waals_approaches_ideal_at_low_density():
    ideal = solveIdealGas(moles=0.01, volumeLiters=25.0, temperatureK=300.0)
    real = vanDerWaalsPressure(
        moles=0.01, volumeLiters=25.0, temperatureK=300.0,
        aAtmL2PerMol2=3.59, bLitersPerMol=0.0427,
    )
    assert real == pytest.approx(ideal, rel=1e-4)


def test_van_der_waals_co2_deviates_from_ideal():
    # OpenStax Example 8.15-style check: 1.00 mol CO2 in 1.00 L at 300 K.
    constants = getVanderwaalsConstants("co2")
    real = vanDerWaalsPressure(
        moles=1.0, volumeLiters=1.0, temperatureK=300.0,
        aAtmL2PerMol2=constants["a"], bLitersPerMol=constants["b"],
    )
    ideal = solveIdealGas(moles=1.0, volumeLiters=1.0, temperatureK=300.0)
    # Independent inline computation of the van der Waals pressure:
    expected = 1.0 * GAS_CONSTANT_LATM * 300.0 / (1.0 - 0.0427) - 3.59
    assert real == pytest.approx(expected, rel=TOL)
    # Attraction dominates here: real pressure below ideal (book result).
    assert real < ideal, f"real {real!r} should be below ideal {ideal!r} for CO2 here"


def test_van_der_waals_by_gas_name_and_custom_gas():
    assert vanDerWaalsPressureByGasName("N2", 1.0, 10.0, 273.15) == pytest.approx(
        vanDerWaalsPressure(
            1.0, 10.0, 273.15,
            aAtmL2PerMol2=1.39, bLitersPerMol=0.0391,
        ),
        rel=TOL,
    )

    createCustomGas("myWeirdGas", aAtmL2PerMol2=1.0, bLitersPerMol=0.01)
    assert vanDerWaalsPressureByGasName("MyWeirdGas", 2.0, 5.0, 400.0) == pytest.approx(
        2.0 * GAS_CONSTANT_LATM * 400.0 / (5.0 - 0.02) - 1.0 * 4.0 / 25.0,
        rel=TOL,
    )

    with pytest.raises(ValueError, match="already exists"):
        createCustomGas("myweirdgas", 1.0, 0.01)


def test_van_der_waals_rejects_impossible_state():
    # n*b >= V has no physical solution.
    with pytest.raises(ValueError, match="excluded molecular volume"):
        vanDerWaalsPressure(
            moles=10.0, volumeLiters=0.3, temperatureK=300.0,
            aAtmL2PerMol2=1.0, bLitersPerMol=0.0318,
        )


def test_databases_are_sane():
    assert len(knownVanderwaalsConstants) >= 10
    for gas, constants in knownVanderwaalsConstants.items():
        assert 0.0 < constants["a"] < 100.0, gas
        assert 0.0 < constants["b"] < 1.0, gas
