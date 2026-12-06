"""
Tests for Redox.py (redox balancing; OpenStax Chemistry 2e Chapters 4
and 17).

Expected balances are taken from the textbook / standard half-reaction
tables and are additionally re-verified here through the public helpers
(``isAtomBalanced`` / ``isChargeBalanced``) and explicit dictionary
comparisons.  Run with ``python -m pytest``.
"""

import pytest

from chemscripts.ChemFormula import FormulaParseError, parseFormula
from chemscripts.Redox import (
    BalancedEquation,
    HalfReaction,
    RedoxBalanceError,
    balanceHalfReaction,
    balanceSkeletonEquation,
    combineHalfReactions,
)


# =============================================================
# Formula parsing
# =============================================================

def test_parse_simple_neutral():
    info = parseFormula("H2O")
    assert info.formula == "H2O"
    assert info.elements == {"H": 2, "O": 1}
    assert info.charge == 0


def test_parse_ions_with_caret():
    info = parseFormula("MnO4^-")
    assert info.elements == {"Mn": 1, "O": 4}
    assert info.charge == -1

    info = parseFormula("Fe^2+")
    assert info.elements == {"Fe": 1}
    assert info.charge == 2

    info = parseFormula("Cr2O7^2-")
    assert info.elements == {"Cr": 2, "O": 7}
    assert info.charge == -2

    info = parseFormula("Fe(CN)6^4-")
    assert info.elements == {"Fe": 1, "C": 6, "N": 6}
    assert info.charge == -4


def test_parse_braced_charge_and_canonicalisation():
    # Brace notation parses to the same canonical form as plain caret.
    assert parseFormula("Fe^{3+}").formula == parseFormula("Fe^3+").formula
    assert parseFormula("Fe^{3+}").charge == 3
    assert parseFormula("SO4^{2-}").formula == "SO4^2-"


def test_parse_bare_trailing_sign():
    # A bare sign directly after an element or ')' means magnitude 1.
    info = parseFormula("H+")
    assert info.formula == "H^+"
    assert info.charge == 1

    info = parseFormula("OH-")
    assert info.formula == "OH^-"
    assert info.charge == -1

    info = parseFormula("Ca(OH)2")
    assert info.elements == {"Ca": 1, "O": 2, "H": 2}
    assert info.charge == 0


def test_parse_electron():
    info = parseFormula("e^-")
    assert info.formula == "e^-"
    assert info.elements == {}
    assert info.charge == -1
    assert info.isElectron()

    assert parseFormula("e-").isElectron()


def test_parse_ambiguous_digit_before_sign_rejected():
    # 'Fe2+' could mean Fe^2+ or the molecule Fe2 with charge +1.
    with pytest.raises(FormulaParseError, match="mbiguous"):
        parseFormula("Fe2+")


def test_parse_invalid_inputs_fail_hard():
    bad = [
        "", "   ", "2H2O",          # leading coefficient
        "H2O(l)",                   # state suffix
        "Ca(OH",                    # unbalanced parenthesis
        "Ca)OH(",                   # stray closer
        "H^0+",                     # zero charge
        "H^2++",                    # malformed charge
        "NaCl@",                    # invalid character
        "e^2-",                     # electron with wrong charge
    ]
    for species in bad:
        with pytest.raises(FormulaParseError):
            parseFormula(species)


def test_parse_whitespace_is_stripped():
    assert parseFormula("  MnO4^-  ").formula == "MnO4^-"


def test_parse_group_without_explicit_multiplier_counts_once():
    # Regression: a parenthesised/bracketed group with no trailing
    # multiplier used to be counted zero times instead of once.
    info = parseFormula("[Cu(NH3)4]SO4")
    assert info.elements == {"Cu": 1, "N": 4, "H": 12, "S": 1, "O": 4}
    assert parseFormula("(CH3)2O").elements == {"C": 2, "H": 6, "O": 1}


# =============================================================
# Half-reaction balancing
# =============================================================

def test_half_reaction_permanganate_reduction_acidic():
    # Textbook: MnO4^- + 8H+ + 5e^- -> Mn^2+ + 4H2O
    half = balanceHalfReaction("MnO4^-", "Mn^2+", "acidic")
    assert half.left == {"MnO4^-": 1, "H^+": 8, "e^-": 5}
    assert half.right == {"Mn^2+": 1, "H2O": 4}
    assert half.electronsTransferred == 5
    assert half.isReduction
    assert half.medium == "acidic"
    assert str(half) == "MnO4^- + 8H^+ + 5e^- -> Mn^2+ + 4H2O"


def test_half_reaction_dichromate_reduction_acidic():
    # Textbook: Cr2O7^2- + 14H+ + 6e^- -> 2Cr^3+ + 7H2O
    half = balanceHalfReaction("Cr2O7^2-", "Cr^3+", "acidic")
    assert half.left == {"Cr2O7^2-": 1, "H^+": 14, "e^-": 6}
    assert half.right == {"Cr^3+": 2, "H2O": 7}
    assert half.electronsTransferred == 6


def test_half_reaction_iron_oxidation():
    half = balanceHalfReaction("Fe^2+", "Fe^3+", "acidic")
    assert half.left == {"Fe^2+": 1}
    assert half.right == {"Fe^3+": 1, "e^-": 1}
    assert half.electronsTransferred == 1
    assert not half.isReduction


def test_half_reaction_oxalate_oxidation():
    # C2O4^2- -> 2CO2 + 2e^-
    half = balanceHalfReaction("C2O4^2-", "CO2", "acidic")
    assert half.left == {"C2O4^2-": 1}
    assert half.right == {"CO2": 2, "e^-": 2}
    assert half.electronsTransferred == 2


def test_half_reaction_sulfite_oxidation():
    # SO3^2- + H2O -> SO4^2- + 2H+ + 2e^-
    half = balanceHalfReaction("SO3^2-", "SO4^2-", "acidic")
    assert half.left == {"SO3^2-": 1, "H2O": 1}
    assert half.right == {"SO4^2-": 1, "H^+": 2, "e^-": 2}
    assert half.electronsTransferred == 2


def test_half_reaction_hydrogen_peroxide_reduction():
    # H2O2 + 2H+ + 2e^- -> 2H2O
    half = balanceHalfReaction("H2O2", "H2O", "acidic")
    assert half.left == {"H2O2": 1, "H^+": 2, "e^-": 2}
    assert half.right == {"H2O": 2}


def test_half_reaction_basic_medium_direct():
    # Textbook (basic): MnO4^- + 2H2O + 3e^- -> MnO2 + 4OH^-
    half = balanceHalfReaction("MnO4^-", "MnO2", "basic")
    assert half.left == {"MnO4^-": 1, "e^-": 3, "H2O": 2}
    assert half.right == {"MnO2": 1, "OH^-": 4}
    assert half.electronsTransferred == 3
    assert half.medium == "basic"


def test_to_basic_conversion():
    # Acidic permanganate -> basic permanganate:
    # MnO4^- + 8H+ + 5e^- -> Mn^2+ + 4H2O
    # becomes MnO4^- + 4H2O + 5e^- -> Mn^2+ + 8OH^-
    acidic = balanceHalfReaction("MnO4^-", "Mn^2+", "acidic")
    basic = acidic.toBasic()
    assert basic.medium == "basic"
    assert basic.left == {"MnO4^-": 1, "e^-": 5, "H2O": 4}
    assert basic.right == {"Mn^2+": 1, "OH^-": 8}
    # Electrons and direction are unchanged by the conversion.
    assert basic.electronsTransferred == acidic.electronsTransferred
    assert basic.isReduction == acidic.isReduction


def test_to_basic_is_idempotent():
    half = balanceHalfReaction("MnO4^-", "MnO2", "basic")
    again = half.toBasic()
    assert again.left == half.left
    assert again.right == half.right


def test_half_reaction_invalid_medium():
    with pytest.raises(RedoxBalanceError, match="medium"):
        balanceHalfReaction("MnO4^-", "Mn^2+", "neutral")


def test_half_reaction_species_without_common_backbone():
    with pytest.raises(RedoxBalanceError, match="not a valid half-reaction"):
        balanceHalfReaction("NaCl", "Na+")


def test_half_reaction_inconsistent_ratios():
    # Fe2(SO4)3 -> FeSO4 cannot be scaled by a single pair of multipliers.
    with pytest.raises(RedoxBalanceError, match="inconsistent ratios"):
        balanceHalfReaction("Fe2(SO4)3", "FeSO4")


def test_half_reaction_without_electron_transfer_rejected():
    with pytest.raises(RedoxBalanceError, match="not a redox half-reaction"):
        balanceHalfReaction("Fe^3+", "Fe^3+")


def test_half_reaction_rejects_electron_argument():
    with pytest.raises(RedoxBalanceError, match="electron"):
        balanceHalfReaction("MnO4^-", "e^-")


# =============================================================
# Combining half-reactions
# =============================================================

def test_combine_permanganate_and_iron():
    # Textbook: MnO4^- + 5Fe^2+ + 8H+ -> Mn^2+ + 5Fe^3+ + 4H2O
    eq = combineHalfReactions(
        ("MnO4^-", "Mn^2+"), ("Fe^2+", "Fe^3+"), "acidic"
    )
    assert eq.left == {"MnO4^-": 1, "Fe^2+": 5, "H^+": 8}
    assert eq.right == {"Mn^2+": 1, "Fe^3+": 5, "H2O": 4}
    assert eq.electronsTransferred == 5
    assert eq.isAtomBalanced()
    assert eq.isChargeBalanced()


def test_combine_dichromate_and_iron():
    # Textbook: Cr2O7^2- + 6Fe^2+ + 14H+ -> 2Cr^3+ + 6Fe^3+ + 7H2O
    eq = combineHalfReactions(
        ("Cr2O7^2-", "Cr^3+"), ("Fe^2+", "Fe^3+"), "acidic"
    )
    assert eq.left == {"Cr2O7^2-": 1, "Fe^2+": 6, "H^+": 14}
    assert eq.right == {"Cr^3+": 2, "Fe^3+": 6, "H2O": 7}
    assert eq.electronsTransferred == 6


def test_combine_with_water_cancellation():
    # H2O and H+ must cancel across the two half-reactions:
    # O2 + 4H+ + 4e^- -> 2H2O and H2 -> 2H+ + 2e^-
    # gives O2 + 2H2 -> 2H2O with 4 electrons transferred.
    eq = combineHalfReactions(("O2", "H2O"), ("H2", "H+"), "acidic")
    assert eq.left == {"O2": 1, "H2": 2}
    assert eq.right == {"H2O": 2}
    assert eq.electronsTransferred == 4


def test_combine_permanganate_and_iodide_in_basic():
    # Textbook (basic):
    # 2MnO4^- + I^- + H2O -> 2MnO2 + IO3^- + 2OH^-
    red = balanceHalfReaction("MnO4^-", "MnO2", "basic")
    ox = balanceHalfReaction("I^-", "IO3^-", "basic")
    eq = combineHalfReactions(red, ox)
    assert eq.left == {"MnO4^-": 2, "I^-": 1, "H2O": 1}
    assert eq.right == {"MnO2": 2, "IO3^-": 1, "OH^-": 2}
    assert eq.electronsTransferred == 6
    assert eq.medium == "basic"


def test_combine_mismatched_media_rejected():
    red = balanceHalfReaction("MnO4^-", "Mn^2+", "acidic")
    ox = balanceHalfReaction("Fe^2+", "Fe^3+", "acidic").toBasic()
    with pytest.raises(RedoxBalanceError, match="[Mm]edium mismatch"):
        combineHalfReactions(red, ox)


def test_combine_two_reductions_rejected():
    red1 = balanceHalfReaction("MnO4^-", "Mn^2+", "acidic")
    red2 = balanceHalfReaction("O2", "H2O", "acidic")
    with pytest.raises(RedoxBalanceError, match="same side"):
        combineHalfReactions(red1, red2)


def test_combine_tuple_pair_requires_medium():
    with pytest.raises(RedoxBalanceError, match="medium"):
        combineHalfReactions(("MnO4^-", "Mn^2+"), ("Fe^2+", "Fe^3+"))


def test_combine_invalid_argument_type():
    red = balanceHalfReaction("MnO4^-", "Mn^2+", "acidic")
    with pytest.raises(RedoxBalanceError, match="oxidation"):
        combineHalfReactions(red, "Fe^2+ -> Fe^3+")


# =============================================================
# Skeleton equation balancing
# =============================================================

def test_skeleton_permanganate_iron_acidic():
    eq = balanceSkeletonEquation("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+")
    assert eq.left == {"MnO4^-": 1, "Fe^2+": 5, "H^+": 8}
    assert eq.right == {"Mn^2+": 1, "Fe^3+": 5, "H2O": 4}
    assert eq.medium == "acidic"
    assert eq.isAtomBalanced()
    assert eq.isChargeBalanced()


def test_skeleton_permanganate_iron_basic():
    eq = balanceSkeletonEquation(
        "MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "basic"
    )
    assert eq.left == {"MnO4^-": 1, "Fe^2+": 5, "H2O": 4}
    assert eq.right == {"Mn^2+": 1, "Fe^3+": 5, "OH^-": 8}
    assert eq.medium == "basic"


def test_skeleton_permanganate_iodide_both_media():
    acidic = balanceSkeletonEquation("MnO4^- + I^- -> MnO2 + IO3^-")
    assert acidic.left == {"MnO4^-": 2, "I^-": 1, "H^+": 2}
    assert acidic.right == {"MnO2": 2, "IO3^-": 1, "H2O": 1}

    basic = balanceSkeletonEquation(
        "MnO4^- + I^- -> MnO2 + IO3^-", "basic"
    )
    assert basic.left == {"MnO4^-": 2, "I^-": 1, "H2O": 1}
    assert basic.right == {"MnO2": 2, "IO3^-": 1, "OH^-": 2}


def test_skeleton_dichromate_iron():
    eq = balanceSkeletonEquation("Cr2O7^2- + Fe^2+ -> Cr^3+ + Fe^3+")
    assert str(eq) == (
        "Cr2O7^2- + 6Fe^2+ + 14H^+ -> 2Cr^3+ + 6Fe^3+ + 7H2O"
    )


def test_skeleton_already_lists_hplus_and_water():
    # Listed H+ / H2O are balanced as regular species.
    eq = balanceSkeletonEquation(
        "Cr2O7^2- + Fe^2+ + H+ -> Cr^3+ + Fe^3+ + H2O"
    )
    assert eq.left == {"Cr2O7^2-": 1, "Fe^2+": 6, "H^+": 14}
    assert eq.right == {"Cr^3+": 2, "Fe^3+": 6, "H2O": 7}


def test_skeleton_combustion_without_redox_couples():
    # The solver also handles equations that need no H+/OH- at all.
    eq = balanceSkeletonEquation("C2H6O + O2 -> CO2 + H2O")
    assert eq.left == {"C2H6O": 1, "O2": 3}
    assert eq.right == {"CO2": 2, "H2O": 3}


def test_skeleton_simple_electron_transfer():
    eq = balanceSkeletonEquation("Zn + Cu^2+ -> Zn^2+ + Cu")
    assert eq.left == {"Zn": 1, "Cu^2+": 1}
    assert eq.right == {"Zn^2+": 1, "Cu": 1}


def test_skeleton_disproportionation_in_basic():
    # Textbook: 3Cl2 + 6OH^- -> 5Cl^- + ClO3^- + 3H2O
    eq = balanceSkeletonEquation("Cl2 -> Cl^- + ClO3^-", "basic")
    assert eq.left == {"Cl2": 3, "OH^-": 6}
    assert eq.right == {"Cl^-": 5, "ClO3^-": 1, "H2O": 3}


def test_skeleton_copper_and_nitric_acid():
    # Textbook: Cu + 4H+ + 2NO3^- -> Cu^2+ + 2NO2 + 2H2O
    eq = balanceSkeletonEquation("Cu + NO3^- -> Cu^2+ + NO2")
    assert eq.left == {"Cu": 1, "NO3^-": 2, "H^+": 4}
    assert eq.right == {"Cu^2+": 1, "NO2": 2, "H2O": 2}


def test_skeleton_zinc_nitrate_ammonium_basic():
    # Classic basic-medium reduction of nitrate to ammonium:
    # 4Zn + NO3^- + 7H2O -> 4Zn^2+ + NH4^+ + 10OH^-
    eq = balanceSkeletonEquation("Zn + NO3^- -> Zn^2+ + NH4^+", "basic")
    assert eq.left == {"Zn": 4, "NO3^-": 1, "H2O": 7}
    assert eq.right == {"Zn^2+": 4, "NH4^+": 1, "OH^-": 10}


def test_skeleton_alternative_arrow_notation():
    assert str(balanceSkeletonEquation("H2 + O2 = H2O")) == "2H2 + O2 -> 2H2O"
    assert (
        str(balanceSkeletonEquation("H2 + O2 \u2192 H2O")) == "2H2 + O2 -> 2H2O"
    )


def test_skeleton_electrons_rejected():
    with pytest.raises(RedoxBalanceError, match="electron"):
        balanceSkeletonEquation("Zn -> Zn^2+ + e^-")


def test_skeleton_species_on_both_sides_rejected():
    with pytest.raises(RedoxBalanceError, match="both sides"):
        balanceSkeletonEquation("Cu + Cu^2+ -> Cu^2+ + Cu")


def test_skeleton_element_on_one_side_only():
    with pytest.raises(RedoxBalanceError, match="only on the left side"):
        balanceSkeletonEquation("NaCl -> Na+")


def test_skeleton_wrong_direction_detected():
    # This skeleton asks Mn^2+ to be oxidised while Fe^2+ is the only
    # other species; balancing is only possible with the species swapped
    # across the arrow, which must be refused.
    with pytest.raises(RedoxBalanceError, match="other side"):
        balanceSkeletonEquation("Mn^2+ + Fe^2+ -> MnO4^- + Fe^3+")


def test_skeleton_incomplete_redox_couple():
    # MnO4^- -> Mn^2+ needs electrons; Na+ cannot supply them.
    with pytest.raises(RedoxBalanceError):
        balanceSkeletonEquation("MnO4^- + Na+ -> Mn^2+ + Na+")


def test_skeleton_underdetermined_system():
    # Two independent balances fit; the solver must refuse to guess.
    with pytest.raises(RedoxBalanceError, match="unique balance"):
        balanceSkeletonEquation("H2 + O2 -> H2O + H2O2")


def test_skeleton_invalid_arrow():
    with pytest.raises(RedoxBalanceError, match="two sides"):
        balanceSkeletonEquation("H2 + O2 H2O")


def test_skeleton_invalid_medium():
    with pytest.raises(RedoxBalanceError, match="medium"):
        balanceSkeletonEquation("H2 + O2 -> H2O", "vinegar")


# =============================================================
# Cross-checks between the two methods
# =============================================================

@pytest.mark.parametrize(
    "equation,medium",
    [
        ("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "acidic"),
        ("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "basic"),
        ("Cr2O7^2- + Fe^2+ -> Cr^3+ + Fe^3+", "acidic"),
        ("MnO4^- + I^- -> MnO2 + IO3^-", "acidic"),
        ("MnO4^- + I^- -> MnO2 + IO3^-", "basic"),
        ("MnO4^- + C2O4^2- -> Mn^2+ + CO2", "acidic"),
        ("SO3^2- + MnO4^- -> SO4^2- + Mn^2+", "acidic"),
    ],
)
def test_skeleton_matches_half_reaction_method(equation, medium):
    """Both routes must give the identical balanced equation."""

    viaSkeleton = balanceSkeletonEquation(equation, medium)
    assert viaSkeleton.isAtomBalanced()
    assert viaSkeleton.isChargeBalanced()

    # Recompute via explicit half-reactions chosen by hand for each
    # equation and compare the rendered equations.
    halfReactionPairs = {
        ("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "acidic"):
            (("MnO4^-", "Mn^2+"), ("Fe^2+", "Fe^3+")),
        ("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "basic"):
            (("MnO4^-", "Mn^2+"), ("Fe^2+", "Fe^3+")),
        ("Cr2O7^2- + Fe^2+ -> Cr^3+ + Fe^3+", "acidic"):
            (("Cr2O7^2-", "Cr^3+"), ("Fe^2+", "Fe^3+")),
        ("MnO4^- + I^- -> MnO2 + IO3^-", "acidic"):
            (("MnO4^-", "MnO2"), ("I^-", "IO3^-")),
        ("MnO4^- + I^- -> MnO2 + IO3^-", "basic"):
            (("MnO4^-", "MnO2"), ("I^-", "IO3^-")),
        ("MnO4^- + C2O4^2- -> Mn^2+ + CO2", "acidic"):
            (("MnO4^-", "Mn^2+"), ("C2O4^2-", "CO2")),
        ("SO3^2- + MnO4^- -> SO4^2- + Mn^2+", "acidic"):
            (("MnO4^-", "Mn^2+"), ("SO3^2-", "SO4^2-")),
    }[(equation, medium)]

    red, ox = halfReactionPairs
    viaHalves = combineHalfReactions(
        balanceHalfReaction(red[0], red[1], medium),
        balanceHalfReaction(ox[0], ox[1], medium),
    )

    # Compare as canonical coefficient tables (the two APIs may order
    # species differently when rendering, but the balances must be
    # identical).
    def canonical(side: dict[str, int]) -> list[tuple[str, int]]:
        return sorted(side.items())

    assert canonical(viaSkeleton.left) == canonical(viaHalves.left)
    assert canonical(viaSkeleton.right) == canonical(viaHalves.right)


def test_dataclasses_round_trip():
    eq = balanceSkeletonEquation("Zn + Cu^2+ -> Zn^2+ + Cu")
    assert isinstance(eq, BalancedEquation)
    half = balanceHalfReaction("Fe^2+", "Fe^3+")
    assert isinstance(half, HalfReaction)
    # Rendering round-trips through the parser.
    reparsed = parseFormula("MnO4^-")
    assert reparsed.formula == "MnO4^-"
