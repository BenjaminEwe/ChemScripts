"""
Tests for the shared infrastructure modules (ChemFormula, Validation,
DatabaseLoader).

ChemFormula is exercised end-to-end through Redox and MolarMass; here we
test its public surface directly, plus the pieces of Validation and
DatabaseLoader that the subject modules depend on.

The parser cases were chosen from Redox.py's original test suite; expected
values are computed by hand.
"""

import json

import pytest

from chemscripts.ChemFormula import FormulaInfo, FormulaParseError, parseFormula
from chemscripts.DatabaseLoader import loadJsonDatabase, validateNewRegistryKey
from chemscripts.Validation import validateNonNegative, validateNumber, validatePositive


# =============================================================
# ChemFormula
# =============================================================


class TestParseFormula:
    def test_simple_molecule(self):
        info = parseFormula("H2O")
        assert info.elements == {"H": 2, "O": 1}
        assert info.charge == 0
        assert info.formula == "H2O"

    def test_nested_groups(self):
        info = parseFormula("Fe(CN)6")
        assert info.elements == {"Fe": 1, "C": 6, "N": 6}

    def test_brackets(self):
        info = parseFormula("[Cu(NH3)4]SO4")
        assert info.elements == {
            "Cu": 1, "N": 4, "H": 12, "S": 1, "O": 4,
        }

    def test_caret_charge(self):
        info = parseFormula("SO4^2-")
        assert info.charge == -2
        assert info.formula == "SO4^2-"  # canonical form

    def test_charge_notation_variants_canonicalize(self):
        assert parseFormula("Fe^{3+}").formula == parseFormula("Fe^3+").formula

    def test_bare_sign_magnitude_one(self):
        assert parseFormula("OH-").charge == -1
        assert parseFormula("H+").charge == 1

    def test_bare_sign_after_digit_rejected_even_valid_looking(self):
        # 'NH4+' is ambiguous by design; write 'NH4^+' instead.
        with pytest.raises(FormulaParseError, match="mbiguous"):
            parseFormula("NH4+")

    def test_ambiguous_bare_sign_rejected(self):
        with pytest.raises(FormulaParseError, match="mbiguous"):
            parseFormula("Fe2+")

    def test_electron(self):
        info = parseFormula("e-")
        assert info.isElectron()
        assert info.elements == {}
        assert info.charge == -1

    def test_atom_count_helper(self):
        info = parseFormula("Cr2O7^2-")
        assert info.atomCount("Cr") == 2
        assert info.atomCount("Xx") == 0

    def test_non_string_rejected(self):
        with pytest.raises(FormulaParseError, match="must be a string"):
            parseFormula(42)  # type: ignore[arg-type]

    def test_empty_rejected(self):
        with pytest.raises(FormulaParseError, match="empty"):
            parseFormula("   ")

    def test_unbalanced_parens_rejected(self):
        with pytest.raises(FormulaParseError, match="Unbalanced"):
            parseFormula("Ca(OH")

    def test_no_elements_rejected(self):
        with pytest.raises(FormulaParseError):
            parseFormula("12")

    def test_leading_zero_multiplier_rejected(self):
        with pytest.raises(FormulaParseError, match="leading zero"):
            parseFormula("H2O0.5")


# =============================================================
# Validation
# =============================================================


class TestValidateNumber:
    def test_accepts_int_and_float(self):
        assert validateNumber(3, "x") == 3.0
        assert validateNumber(-2.5, "x") == -2.5
        assert isinstance(validateNumber(3, "x"), float)

    def test_rejects_non_numbers(self):
        with pytest.raises(ValueError, match="must be a number"):
            validateNumber("1", "x")

    def test_rejects_bool(self):
        with pytest.raises(ValueError, match="must be a number"):
            validateNumber(True, "x")

    def test_rejects_nonfinite(self):
        with pytest.raises(ValueError, match="finite"):
            validateNumber(float("nan"), "x")
        with pytest.raises(ValueError, match="finite"):
            validateNumber(float("inf"), "x")


class TestValidatePositive:
    def test_accepts_positive(self):
        assert validatePositive(0.5, "p", "atm") == 0.5

    def test_rejects_zero_and_negative(self):
        with pytest.raises(ValueError, match="strictly positive"):
            validatePositive(0.0, "p", "atm")
        with pytest.raises(ValueError, match="strictly positive"):
            validatePositive(-1.0, "p", "atm")

    def test_message_names_argument_and_unit(self):
        with pytest.raises(ValueError, match="pressureAtm.*atm"):
            validatePositive(-1.0, "pressureAtm", "atm")

    def test_inherits_number_checks(self):
        with pytest.raises(ValueError, match="must be a number"):
            validatePositive(None, "p", "atm")  # type: ignore[arg-type]


class TestValidateNonNegative:
    def test_accepts_zero(self):
        assert validateNonNegative(0.0, "p", "atm") == 0.0

    def test_rejects_negative(self):
        with pytest.raises(ValueError, match="cannot be negative"):
            validateNonNegative(-1e-9, "p", "atm")


# =============================================================
# DatabaseLoader
# =============================================================


def _writeJson(tmp_path, name, content):
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return path


def _identityEntry(key, definition):
    return dict(definition)


class TestLoadJsonDatabase:
    def test_loads_and_builds_entries(self, tmp_path):
        path = _writeJson(
            tmp_path, "db.json", json.dumps({"a": {"v": 1}, "b": {"v": 2}})
        )
        database = loadJsonDatabase(
            path, defaultFilePath="unused.json", label="thing",
            buildEntry=_identityEntry,
        )
        assert database == {"a": {"v": 1}, "b": {"v": 2}}

    def test_default_path_used_when_none(self, tmp_path):
        default = _writeJson(tmp_path, "default.json", json.dumps({"x": {}}))
        database = loadJsonDatabase(
            None, defaultFilePath=default, label="thing",
            buildEntry=_identityEntry,
        )
        assert database == {"x": {}}

    def test_missing_file_raises_file_not_found(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            loadJsonDatabase(
                tmp_path / "nope.json", defaultFilePath="unused.json",
                label="thing", buildEntry=_identityEntry,
            )

    def test_non_object_top_level_rejected(self, tmp_path):
        path = _writeJson(tmp_path, "db.json", json.dumps([1, 2]))
        with pytest.raises(ValueError, match="JSON object"):
            loadJsonDatabase(
                path, defaultFilePath="unused.json", label="thing",
                buildEntry=_identityEntry,
            )

    def test_empty_name_rejected(self, tmp_path):
        path = _writeJson(tmp_path, "db.json", json.dumps({"  ": {}}))
        with pytest.raises(ValueError, match="cannot be empty"):
            loadJsonDatabase(
                path, defaultFilePath="unused.json", label="thing",
                buildEntry=_identityEntry,
            )

    def test_duplicate_rejected_after_normalization(self, tmp_path):
        path = _writeJson(
            tmp_path, "db.json",
            json.dumps({"HCl": {"v": 1}, "hcl": {"v": 2}}),
        )
        with pytest.raises(ValueError, match="Duplicate thing"):
            loadJsonDatabase(
                path, defaultFilePath="unused.json", label="thing",
                buildEntry=_identityEntry, normalizeKey=str.lower,
            )

    def test_non_dict_definition_rejected(self, tmp_path):
        path = _writeJson(tmp_path, "db.json", json.dumps({"x": 3}))
        with pytest.raises(ValueError, match="Invalid definition"):
            loadJsonDatabase(
                path, defaultFilePath="unused.json", label="thing",
                buildEntry=_identityEntry,
            )

    def test_build_entry_error_propagates(self, tmp_path):
        path = _writeJson(tmp_path, "db.json", json.dumps({"x": {"v": -1}}))

        def entry(key, definition):
            if definition["v"] <= 0:
                raise ValueError(f"'{key}' needs a positive v.")
            return definition

        with pytest.raises(ValueError, match="needs a positive v"):
            loadJsonDatabase(
                path, defaultFilePath="unused.json", label="thing",
                buildEntry=entry,
            )


class TestValidateNewRegistryKey:
    def test_returns_stripped_key(self):
        assert validateNewRegistryKey({}, "  Na  ", label="Metal") == "Na"

    def test_applies_normalization(self):
        assert validateNewRegistryKey(
            {}, "Na", label="Metal", normalizeKey=str.lower
        ) == "na"

    def test_rejects_non_string(self):
        with pytest.raises(ValueError, match="must be a string"):
            validateNewRegistryKey({}, 5, label="Metal")  # type: ignore[arg-type]

    def test_rejects_empty(self):
        with pytest.raises(ValueError, match="cannot be empty"):
            validateNewRegistryKey({}, "   ", label="Metal")

    def test_rejects_duplicate(self):
        with pytest.raises(ValueError, match="already exists"):
            validateNewRegistryKey(
                {"na": None}, "Na", label="Metal", normalizeKey=str.lower
            )

    def test_does_not_insert(self):
        registry: dict = {}
        validateNewRegistryKey(registry, "Na", label="Metal")
        assert registry == {}
