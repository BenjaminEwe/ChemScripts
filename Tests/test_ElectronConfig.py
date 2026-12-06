"""
Tests for chemscripts/ElectronConfig.py — ground-state electron
configurations of neutral atoms.
"""

import json
import os

import pytest

from chemscripts import ELEMENT_SYMBOLS, ElectronConfigError, electronConfiguration


# =============================================================
# Reference configurations (OpenStax Chemistry 2e, Chapter 6)
# =============================================================

@pytest.mark.parametrize(
    "element, expected",
    [
        ("H", "1s^1"),
        ("He", "1s^2"),
        ("Li", "1s^2 2s^1"),
        ("Ne", "1s^2 2s^2 2p^6"),
        ("Na", "1s^2 2s^2 2p^6 3s^1"),
        ("Ar", "1s^2 2s^2 2p^6 3s^2 3p^6"),
        ("K", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^1"),
        ("Ca", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2"),
        ("Fe", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^6"),
        ("Zn", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10"),
        ("Ga", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^1"),
        ("Kr", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6"),
        # Madelung filling order reaches into the f block correctly
        ("Eu", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 6s^2 4f^7"),
        ("Yb", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 6s^2 4f^14"),
        ("Rn", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6"),
        # Aufbau exceptions
        ("Cr", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^5"),
        ("Cu", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^10"),
        ("Nb", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^1 4d^4"),
        ("Mo", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^1 4d^5"),
        ("Ru", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^1 4d^7"),
        ("Rh", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^1 4d^8"),
        ("Pd", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 4d^10"),  # empty 5s omitted
        ("Ag", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^1 4d^10"),
        ("La", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 6s^2 5d^1"),
        ("Ce", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^1 5d^1"),
        ("Gd", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^7 5d^1"),
        ("Pt", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^1 4f^14 5d^9"),
        ("Au", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^1 4f^14 5d^10"),
        ("Ac", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 6d^1"),
        ("Th", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 6d^2"),
        ("Pa", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 5f^2 6d^1"),
        ("U", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
              "6s^2 4f^14 5d^10 6p^6 7s^2 5f^3 6d^1"),
        ("Np", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 5f^4 6d^1"),
        ("Cm", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 5f^7 6d^1"),
        ("Lr", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 5f^14 7p^1"),  # empty 6d omitted
        ("Og", "1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^10 4p^6 5s^2 4d^10 5p^6 "
               "6s^2 4f^14 5d^10 6p^6 7s^2 5f^14 6d^10 7p^6"),
    ],
)
def testKnownConfigurations(element, expected):
    assert electronConfiguration(element) == expected


# =============================================================
# Input forms
# =============================================================

@pytest.mark.parametrize(
    "atomicNumber, symbol",
    [(1, "H"), (8, "O"), (26, "Fe"), (47, "Ag"), (92, "U"), (118, "Og")],
)
def testAtomicNumberMatchesSymbol(atomicNumber, symbol):
    assert electronConfiguration(atomicNumber) == electronConfiguration(symbol)


def testBoolIsRejected():
    with pytest.raises(ElectronConfigError, match="bool"):
        electronConfiguration(True)


@pytest.mark.parametrize("bad", [0, -1, 119, 500])
def testAtomicNumberOutOfRange(bad):
    with pytest.raises(ElectronConfigError, match="between 1 and 118"):
        electronConfiguration(bad)


@pytest.mark.parametrize("bad", ["fe", "FE", "h", "Xx", "", "  ", "H2", "26"])
def testUnknownSymbolFailsHard(bad):
    with pytest.raises(ElectronConfigError):
        electronConfiguration(bad)


def testWrongCaseErrorSuggestsCorrectSymbol():
    with pytest.raises(ElectronConfigError, match=r"case-sensitive: 'Fe'"):
        electronConfiguration("fe")


def testNumericStringErrorHintsAtIntInput():
    with pytest.raises(ElectronConfigError, match="pass it as an int"):
        electronConfiguration("26")


def testUnknownSymbolErrorSaysUnknown():
    with pytest.raises(ElectronConfigError, match="Unknown element symbol"):
        electronConfiguration("Xx")


@pytest.mark.parametrize("bad", [None, 3.5, ["Fe"], {"Fe": 26}])
def testNonSymbolNonIntTypesRejected(bad):
    with pytest.raises(ElectronConfigError, match="element symbol"):
        electronConfiguration(bad)


# =============================================================
# Invariants across the whole periodic table
# =============================================================

def testElementDatabaseHasAll118Elements():
    assert len(ELEMENT_SYMBOLS) == 118
    assert len(set(ELEMENT_SYMBOLS.values())) == 118


def testElementDatabaseMatchesJsonFile():
    dataFile = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "chemscripts",
        "ElementSymbols.json",
    )
    with open(dataFile, encoding="utf-8") as fh:
        onDisk = json.load(fh)
    assert ELEMENT_SYMBOLS == onDisk


def testEveryConfigurationSumsToAtomicNumber():
    for symbol, atomicNumber in ELEMENT_SYMBOLS.items():
        configuration = electronConfiguration(symbol)
        total = 0
        for term in configuration.split():
            superscript = term.split("^")
            assert len(superscript) == 2, f"malformed term {term!r} for {symbol}"
            nL, count = superscript
            assert nL[0].isdigit() and nL[1] in "spdf", (
                f"malformed subshell in {term!r} for {symbol}"
            )
            total += int(count)
        assert total == atomicNumber, (
            f"{symbol} (Z={atomicNumber}): '{configuration}' holds {total} electrons"
        )


def testEveryConfigurationIsSortedByFillingOrder():
    fillOrder = [
        "1s", "2s", "2p", "3s", "3p", "4s", "3d", "4p", "5s", "4d", "5p",
        "6s", "4f", "5d", "6p", "7s", "5f", "6d", "7p",
    ]
    rank = {label: index for index, label in enumerate(fillOrder)}
    for symbol in ELEMENT_SYMBOLS:
        labels = [term.split("^")[0] for term in electronConfiguration(symbol).split()]
        positions = [rank[label] for label in labels]
        assert positions == sorted(positions), (
            f"{symbol} not in filling order: {labels}"
        )


def testCapacitySumOfFillingOrderCovers118Electrons():
    # 2(2l + 1) per subshell, in the module's private table
    from chemscripts.ElectronConfig import _FILL_ORDER

    capacities = {label: cap for label, (_n, _l, cap) in
                  ((f"{n}{l}", (n, l, cap)) for n, l, cap in _FILL_ORDER)}
    assert capacities == {
        "1s": 2, "2s": 2, "2p": 6, "3s": 2, "3p": 6, "4s": 2, "3d": 10,
        "4p": 6, "5s": 2, "4d": 10, "5p": 6, "6s": 2, "4f": 14, "5d": 10,
        "6p": 6, "7s": 2, "5f": 14, "6d": 10, "7p": 6,
    }
    assert sum(capacities.values()) == 118
