"""Tests for chemscripts.Constants."""

import math

from chemscripts import Constants, importConstants
from chemscripts.Constants import CONSTANTS


def testEveryConstantIsRegistered():
    moduleValues = {
        name: getattr(Constants, name)
        for name in dir(Constants)
        if name in CONSTANTS
    }
    assert len(CONSTANTS) == 15
    for name, (value, unit, definition) in CONSTANTS.items():
        assert moduleValues[name] == value
        assert isinstance(unit, str) and unit
        assert isinstance(definition, str) and definition


def testGasLawConstants():
    assert Constants.GasConstant_atm == 0.082057
    assert Constants.GasConstant_kPa == 8.31446
    assert Constants.KelvinOffset == 273.15
    assert Constants.MolarVolumeSTP == 22.414


def testExactSIConstants():
    assert Constants.AvogadroNumber == 6.02214076e23
    assert Constants.ElementaryCharge == 1.602176634e-19
    assert Constants.PlanckConstant == 6.62607015e-34
    assert Constants.BoltzmannConstant == 1.380649e-23
    assert Constants.SpeedOfLight == 2.99792458e8


def testDerivedConstantsAreSelfConsistent():
    # Faraday constant is the charge of one mole of electrons.
    assert math.isclose(
        Constants.FaradayConstant,
        Constants.AvogadroNumber * Constants.ElementaryCharge,
        rel_tol=1e-8,
    )
    # Boltzmann constant is the gas constant per particle (the gas
    # constant here is rounded to 6 significant figures).
    assert math.isclose(
        Constants.BoltzmannConstant,
        Constants.GasConstant_kPa / Constants.AvogadroNumber,
        rel_tol=1e-6,
    )
    # Rydberg energy: Ry = h * c * R_H with R_H = 1.0973731568160e7 1/m.
    assert math.isclose(
        Constants.RydbergEnergy,
        Constants.PlanckConstant * Constants.SpeedOfLight * 1.0973731568160e7,
        rel_tol=1e-10,
    )
    # Molar volume at STP agrees with the gas constants.
    assert math.isclose(
        Constants.MolarVolumeSTP,
        Constants.GasConstant_atm * Constants.KelvinOffset,
        rel_tol=1e-5,
    )


def testImportConstantsReturnsAllConstants():
    returned = importConstants()
    assert set(returned) == set(CONSTANTS)
    for name, (value, unit, definition) in CONSTANTS.items():
        assert returned[name] == value


def testImportConstantsPrintsValueAndDefinition(capsys):
    importConstants()
    out = capsys.readouterr().out
    for name, (value, unit, definition) in CONSTANTS.items():
        assert f"{name} = {value} {unit}" in out
        assert definition in out


def testImportableThroughPackageNamespace():
    assert importConstants is Constants.importConstants
    assert Constants.AvogadroNumber == Constants.CONSTANTS["AvogadroNumber"][0]
