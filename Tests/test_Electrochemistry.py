"""Tests for chemscripts.Electrochemistry (redox agent strength ranking)."""

from __future__ import annotations

import json

import pytest

from chemscripts import (
    REDOX_COUPLES,
    ElectrochemistryError,
    NonAgent,
    RankedAgent,
    RedoxCouple,
    createCustomCouple,
    loadCoupleDatabase,
    oxidizingAgents,
    rankOxidizingAgents,
    rankReducingAgents,
    reducingAgents,
)
from chemscripts.ChemFormula import FormulaParseError


# =============================================================
# Built-in database
# =============================================================

class TestBuiltinDatabase:
    def testRegistryIsNonEmpty(self):
        assert len(REDOX_COUPLES) >= 40

    def testRegistryEntriesAreRedoxCouples(self):
        for couple in REDOX_COUPLES.values():
            assert isinstance(couple, RedoxCouple)
            assert couple.electrons >= 1
            assert couple.halfReaction.count("->") == 1
            assert "e^-" in couple.halfReaction

    def testLoadCoupleDatabaseReloadsBuiltin(self):
        loaded = loadCoupleDatabase()
        assert loaded.keys() == REDOX_COUPLES.keys()

    def testKnownSpotValues(self):
        assert REDOX_COUPLES["K+/K"].potential == pytest.approx(-2.931)
        assert REDOX_COUPLES["Mg2+/Mg"].potential == pytest.approx(-2.372)
        assert REDOX_COUPLES["Pt2+/Pt"].potential == pytest.approx(1.20)
        assert REDOX_COUPLES["Ag+/Ag"].potential == pytest.approx(0.7996)
        assert REDOX_COUPLES["F2/F-"].potential == pytest.approx(2.866)
        assert REDOX_COUPLES["H+/H2"].potential == pytest.approx(0.0)

    def testDerivedElectronCounts(self):
        assert REDOX_COUPLES["MnO4-/Mn2+"].electrons == 5
        assert REDOX_COUPLES["Cr2O7^2-/Cr3+"].electrons == 6
        assert REDOX_COUPLES["O2/H2O"].electrons == 4
        assert REDOX_COUPLES["Ag+/Ag"].electrons == 1

    def testHalfReactionStrings(self):
        assert REDOX_COUPLES["Ag+/Ag"].halfReaction == "Ag^+ + e^- -> Ag"
        assert (
            REDOX_COUPLES["MnO4-/Mn2+"].halfReaction
            == "MnO4^- + 8H^+ + 5e^- -> Mn^2+ + 4H2O"
        )
        assert REDOX_COUPLES["Mg2+/Mg"].halfReaction == "Mg^2+ + 2e^- -> Mg"

    def testNotesPreserved(self):
        assert "2 M H2SO4" in REDOX_COUPLES["Co3+/Co2+"].note
        assert REDOX_COUPLES["Ag+/Ag"].note is None


# =============================================================
# rankReducingAgents — the textbook exercise
# =============================================================

class TestRankReducingAgents:
    def testTextbookExample(self):
        ranking = rankReducingAgents(["Pb^2+", "Mg", "K", "Mg^2+", "Pt"])

        # K (E° = -2.931) > Mg (E° = -2.372) > Pt (E° = +1.20); the two
        # ions are oxidized forms and cannot donate electrons.
        assert ranking.agents == ["K", "Mg", "Pt"]
        assert [a.potential for a in ranking.ranked] == pytest.approx(
            [-2.931, -2.372, 1.20]
        )
        assert ranking.strongest.species == "K"

        bySpecies = {n.species: n for n in ranking.notAgents}
        assert set(bySpecies) == {"Pb^2+", "Mg^2+"}
        for name in ("Pb^2+", "Mg^2+"):
            assert "oxidized form" in bySpecies[name].reason
            assert "oxidizing agent" in bySpecies[name].reason

    def testStrongestAndWeakestAlkaliMetals(self):
        ranking = rankReducingAgents(["Li", "Na", "K", "Rb"])
        assert ranking.agents == ["Li", "Rb", "K", "Na"]
        assert ranking.notAgents == []

    def testSpeciesSpellingVariantsAreIdentical(self):
        caret = rankOxidizingAgents(["Ag^+"])
        bareSign = rankOxidizingAgents(["Ag+"])
        assert caret.agents == bareSign.agents
        assert caret.ranked[0].potential == bareSign.ranked[0].potential

    def testDuplicatesCollapsed(self):
        ranking = rankReducingAgents(["K", "K+", "K"])
        assert ranking.agents == ["K"]
        assert len(ranking.ranked) == 1

    def testMultiCoupleSpeciesUsesEasiestOxidation(self):
        # Fe^2+ is the reduced form of Fe3+/Fe2+ (+0.771) and the oxidized
        # form of Fe2+/Fe (-0.447); as a reducing agent it is ranked via
        # the couple in which it donates electrons (Fe3+/Fe2+).
        ranking = rankReducingAgents(["Fe^2+"])
        assert ranking.agents == ["Fe^2+"]
        assert ranking.ranked[0].potential == pytest.approx(0.771)
        assert ranking.ranked[0].couple.coupleId == "Fe3+/Fe2+"

    def testTinIIReducesViaSn4Sn2(self):
        ranking = rankReducingAgents(["Sn^2+"])
        assert ranking.ranked[0].potential == pytest.approx(0.151)
        assert ranking.ranked[0].couple.coupleId == "Sn4+/Sn2+"

    def testHydrogenPeroxideAsWeakReducingAgent(self):
        # H2O2 donates electrons via O2/H2O2 (+0.695), not H2O2/H2O.
        ranking = rankReducingAgents(["H2O2"])
        assert ranking.ranked[0].potential == pytest.approx(0.695)
        assert ranking.ranked[0].couple.coupleId == "O2/H2O2"

    def testUnknownSpeciesGoesToNotAgents(self):
        ranking = rankReducingAgents(["Xe"])
        assert ranking.agents == []
        assert ranking.notAgents[0].species == "Xe"
        assert "no couple" in ranking.notAgents[0].reason

    def testEmptyListFails(self):
        with pytest.raises(ElectrochemistryError, match="empty"):
            rankReducingAgents([])

    def testStringInsteadOfListFails(self):
        with pytest.raises(ElectrochemistryError, match="list"):
            rankReducingAgents("K")

    def testElectronCannotBeRanked(self):
        with pytest.raises(ElectrochemistryError, match="electron"):
            rankReducingAgents(["K", "e^-"])

    def testMalformedSpeciesPropagatesParseError(self):
        with pytest.raises(FormulaParseError):
            rankReducingAgents(["K", "Fe3+"])  # ambiguous charge notation

    def testReportString(self):
        text = str(rankReducingAgents(["Pb^2+", "Mg", "K", "Mg^2+", "Pt"]))
        assert "Reducing agents, strongest first" in text
        assert "1. K" in text and "-2.931" in text
        assert "2. Mg" in text and "3. Pt" in text
        assert "Not reducing agents:" in text
        assert text.count("oxidizing agent, not a reducing agent") == 2

    def testStrongestPropertyFailsWhenNothingRanked(self):
        ranking = rankReducingAgents(["He"])
        with pytest.raises(ElectrochemistryError, match="No species"):
            ranking.strongest


# =============================================================
# rankOxidizingAgents — the mirror ranking
# =============================================================

class TestRankOxidizingAgents:
    def testHalogenOrder(self):
        ranking = rankOxidizingAgents(["I2", "Br2", "Cl2", "F2"])
        assert ranking.agents == ["F2", "Cl2", "Br2", "I2"]
        assert ranking.strongest.species == "F2"
        assert ranking.notAgents == []

    def testCommonLaboratoryOxidizers(self):
        ranking = rankOxidizingAgents(["MnO4^-", "Cr2O7^2-", "O2", "I2"])
        assert ranking.agents == ["MnO4^-", "Cr2O7^2-", "O2", "I2"]

    def testMetalsCannotBeOxidizingAgents(self):
        ranking = rankOxidizingAgents(["K", "Mg", "Zn"])
        assert ranking.agents == []
        bySpecies = {n.species: n for n in ranking.notAgents}
        assert set(bySpecies) == {"K", "Mg", "Zn"}
        assert "reducing agent, not an oxidizing agent" in bySpecies["K"].reason

    def testCopperSpecies(self):
        # Cu+ can both donate (Cu2+/Cu+, +0.153) and accept (Cu+/Cu,
        # +0.521) electrons.
        asReducer = rankReducingAgents(["Cu^+"])
        asOxidizer = rankOxidizingAgents(["Cu^+"])
        assert asReducer.ranked[0].potential == pytest.approx(0.153)
        assert asOxidizer.ranked[0].potential == pytest.approx(0.521)

    def testConvenienceWrappers(self):
        assert reducingAgents(["Pb^2+", "Mg", "K", "Mg^2+", "Pt"]) == [
            "K",
            "Mg",
            "Pt",
        ]
        assert oxidizingAgents(["I2", "Br2", "F2"]) == ["F2", "Br2", "I2"]


# =============================================================
# Custom couples and custom databases
# =============================================================

class TestCustomCouples:
    @pytest.fixture(autouse=True)
    def _restoreRegistry(self):
        """createCustomCouple mutates the session registry; undo it."""
        snapshot = dict(REDOX_COUPLES)
        yield
        REDOX_COUPLES.clear()
        REDOX_COUPLES.update(snapshot)

    def testCreateCustomCoupleRegistersAndRanks(self):
        # Hypothetical couple not in the built-in table.
        couple = createCustomCouple("XeO3", "Xe", 1.24)
        assert couple.coupleId == "XeO3/Xe"
        assert "XeO3/Xe" in REDOX_COUPLES

        ranking = rankReducingAgents(["Xe"])
        assert ranking.agents == ["Xe"]
        assert ranking.ranked[0].potential == pytest.approx(1.24)
        assert ranking.ranked[0].couple.coupleId == "XeO3/Xe"

    def testCreateCustomCoupleExplicitIdAndNote(self):
        couple = createCustomCouple(
            "Aa^2+", "Aa", -0.5, coupleId="Aa2+/Aa", note="test couple"
        )
        assert couple.coupleId == "Aa2+/Aa"
        assert couple.note == "test couple"

    def testDuplicateCoupleIdFails(self):
        # Same couple as built-in "Zn2+/Zn", different spelling of the id.
        with pytest.raises(ElectrochemistryError, match="already exists"):
            createCustomCouple("Zn^2+", "Zn", -0.7)

    def testDuplicateExplicitCoupleIdFails(self):
        with pytest.raises(ElectrochemistryError, match="already exists"):
            createCustomCouple("Ba^2+", "Ba", -2.9, coupleId="Zn2+/Zn")

    def testNonRedoxPairFails(self):
        with pytest.raises(ElectrochemistryError, match="not a valid"):
            createCustomCouple("Na^+", "Na^+", 0.0)

    def testSwappedOxidizedReducedFails(self):
        with pytest.raises(ElectrochemistryError, match="oxidation"):
            createCustomCouple("Zn", "Zn^2+", -0.7618)

    def testMalformedSpeciesFails(self):
        with pytest.raises(ElectrochemistryError, match="unparseable"):
            createCustomCouple("Zn2+", "Zn", -0.7618)

    def testBadPotentialFails(self):
        with pytest.raises(ElectrochemistryError, match="invalid potential"):
            createCustomCouple("Aa^2+", "Aa", "low")
        with pytest.raises(ElectrochemistryError, match="invalid potential"):
            createCustomCouple("Ab^2+", "Ab", True)


class TestCustomDatabaseFile:
    def _write(self, tmp_path, definitions):
        path = tmp_path / "couples.json"
        path.write_text(json.dumps(definitions), encoding="utf-8")
        return path

    def testLoadCustomDatabase(self, tmp_path):
        path = self._write(
            tmp_path,
            {
                "V2+/V": {"oxidized": "V^2+", "reduced": "V", "potential": -1.13},
            },
        )
        db = loadCoupleDatabase(path)
        assert db["V2+/V"].potential == pytest.approx(-1.13)
        assert db["V2+/V"].electrons == 2

        ranking = rankReducingAgents(["V"], couples=db)
        assert ranking.agents == ["V"]

    def testCustomDatabaseReplacesBuiltin(self, tmp_path):
        # A custom database is used exclusively: K is unknown there.
        path = self._write(
            tmp_path,
            {"Y3+/Y": {"oxidized": "Y^3+", "reduced": "Y", "potential": -2.37}},
        )
        ranking = rankReducingAgents(["K", "Y"], couples=loadCoupleDatabase(path))
        assert ranking.agents == ["Y"]
        assert ranking.notAgents[0].species == "K"

    def testMissingRequiredKeyFails(self, tmp_path):
        path = self._write(tmp_path, {"bad": {"oxidized": "V^2+", "reduced": "V"}})
        with pytest.raises(ElectrochemistryError, match="missing required key"):
            loadCoupleDatabase(path)

    def testUnknownKeyFails(self, tmp_path):
        path = self._write(
            tmp_path,
            {
                "bad": {
                    "oxidized": "V^2+",
                    "reduced": "V",
                    "potential": -1.13,
                    "colour": "silver",
                }
            },
        )
        with pytest.raises(ElectrochemistryError, match="unsupported keys"):
            loadCoupleDatabase(path)

    def testNonNumericPotentialFails(self, tmp_path):
        path = self._write(
            tmp_path,
            {"bad": {"oxidized": "V^2+", "reduced": "V", "potential": "high"}},
        )
        with pytest.raises(ElectrochemistryError, match="invalid potential"):
            loadCoupleDatabase(path)

    def testUnbalanceablePairFails(self, tmp_path):
        path = self._write(
            tmp_path,
            {"bad": {"oxidized": "Na^+", "reduced": "K", "potential": 0.5}},
        )
        with pytest.raises(ElectrochemistryError, match="not a valid reduction"):
            loadCoupleDatabase(path)

    def testInvalidCouplesArgumentFails(self):
        with pytest.raises(ElectrochemistryError, match="couples must be"):
            rankReducingAgents(["K"], couples=["K+/K"])
