"""
Electrochemistry.py — strength of oxidizing/reducing agents (OpenStax
Chemistry 2e, Chapter 17).

Provides:

- ``rankReducingAgents``     given a list of species (atoms/ions), rank the
                             ones that can act as reducing agents from
                             strongest to weakest using standard reduction
                             potentials, and report — with a reason — every
                             listed species that cannot act as a reducing
                             agent (e.g. ions that are already the oxidized
                             form of their couple, such as Mg^2+ or Pb^2+).
- ``rankOxidizingAgents``    the mirror-image ranking for oxidizing agents
                             (species that are the oxidized form of a couple,
                             ranked by descending standard reduction
                             potential).
- ``reducingAgents`` / ``oxidizingAgents``  convenience wrappers returning
                             only the ranked species names.
- ``createCustomCouple``     register a custom redox couple
                             (oxidized form, reduced form, E°) for the
                             current session, used instead of / in addition
                             to the built-in table.

How the ranking works
---------------------
Every species is classified against a database of **standard reduction
half-reactions** (``StandardReductionPotentials.json``, values from the
OpenStax Chemistry 2e appendix "Standard Electrode (Half-Cell) Potentials",
aqueous solution at 25 °C):

- A species is a **reducing agent** only if it appears as the *reduced*
  form of a known couple (it can donate electrons).  Its strength is the
  standard reduction potential E° of that couple: **the more negative E°,
  the stronger the reducing agent**.
- A species is an **oxidizing agent** only if it appears as the *oxidized*
  form of a known couple.  Its strength is the same E°: **the more positive
  E°, the stronger the oxidizing agent**.
- A species can appear in several couples (Fe^2+ is the reduced form of
  Fe^3+/Fe^2+ and the oxidized form of Fe^2+/Fe).  For a reducing-agent
  ranking its strength is the couple in which it is most easily oxidized
  (the *lowest* E°); for an oxidizing-agent ranking it is the *highest* E°.

All species strings are parsed with the shared parser in ``ChemFormula.py``
(``"Mg"``, ``"K^+"``, ``"MnO4^-"``, ...); spelling variants of the same
species (``"K+"`` vs ``"K^+"``) are recognized as identical.

Everything fails hard with a descriptive error on invalid input
(guideline 1).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite
from pathlib import Path

from .ChemFormula import parseFormula
from .DatabaseLoader import loadJsonDatabase, validateNewRegistryKey
from .Redox import RedoxBalanceError, balanceHalfReaction

__all__ = [
    "AgentRanking",
    "ElectrochemistryError",
    "NonAgent",
    "RankedAgent",
    "RedoxCouple",
    "createCustomCouple",
    "loadCoupleDatabase",
    "oxidizingAgents",
    "rankOxidizingAgents",
    "rankReducingAgents",
    "reducingAgents",
]

_COUPLE_DATABASE_PATH = Path(__file__).parent / "StandardReductionPotentials.json"

_ALLOWED_DEFINITION_KEYS = ("oxidized", "reduced", "potential", "note")


# =============================================================
# Errors
# =============================================================

class ElectrochemistryError(ValueError):
    """Raised on invalid input or invalid redox-couple data."""


# =============================================================
# Couple data structure + database
# =============================================================

@dataclass(frozen=True)
class RedoxCouple:
    """One standard reduction couple: oxidized form + n e^- -> reduced form.

    Attributes:
        oxidized:    canonical species string of the oxidized form
                     (the electron acceptor / oxidizing agent).
        reduced:     canonical species string of the reduced form
                     (the electron donor / reducing agent).
        electrons:   electrons transferred in the balanced half-reaction
                     as displayed.
        potential:   standard reduction potential E° in volts (aqueous,
                     25 °C) for the half-reaction as displayed.
        note:        optional caveat from the source table (medium
                     conditions etc.), or None.
        coupleId:    database key of the couple, e.g. ``"MnO4-/Mn2+"``.
        halfReaction: the balanced reduction half-reaction as a display
                     string in acidic form, e.g.
                     ``"MnO4^- + 8H^+ + 5e^- -> Mn^2+ + 4H2O"``.
    """

    oxidized: str
    reduced: str
    electrons: int
    potential: float
    note: str | None
    coupleId: str
    halfReaction: str


def _buildCouple(key: str, definition: dict) -> RedoxCouple:
    """Validate one raw JSON definition and build the RedoxCouple entry."""

    unknown = set(definition) - set(_ALLOWED_DEFINITION_KEYS)
    if unknown:
        raise ElectrochemistryError(
            f"Couple '{key}' has unsupported keys {sorted(unknown)}; allowed "
            f"keys are {list(_ALLOWED_DEFINITION_KEYS)}."
        )
    for required in ("oxidized", "reduced", "potential"):
        if required not in definition:
            raise ElectrochemistryError(
                f"Couple '{key}' is missing required key '{required}'."
            )

    potential = definition["potential"]
    if (
        not isinstance(potential, (int, float))
        or isinstance(potential, bool)
        or not isfinite(potential)
    ):
        raise ElectrochemistryError(
            f"Couple '{key}' has an invalid potential {potential!r}; it must "
            "be a finite number of volts."
        )

    note = definition.get("note")
    if note is not None and not isinstance(note, str):
        raise ElectrochemistryError(
            f"Couple '{key}' has a non-string note {note!r}."
        )

    try:
        oxidizedInfo = parseFormula(definition["oxidized"])
        reducedInfo = parseFormula(definition["reduced"])
    except Exception as error:
        raise ElectrochemistryError(
            f"Couple '{key}' has an unparseable species string: {error}"
        ) from error

    # Derive (and thereby verify) the balanced half-reaction and the
    # electron count.  The stored direction (oxidized -> reduced) must be
    # the reduction direction.
    try:
        half = balanceHalfReaction(oxidizedInfo.formula, reducedInfo.formula, "acidic")
    except RedoxBalanceError as error:
        raise ElectrochemistryError(
            f"Couple '{key}' ({oxidizedInfo.formula} / "
            f"{reducedInfo.formula}) is not a valid reduction half-reaction "
            f"pair: {error}"
        ) from error

    if not half.isReduction:
        raise ElectrochemistryError(
            f"Couple '{key}' stores '{reducedInfo.formula}' as the reduced "
            f"form, but balancing '{oxidizedInfo.formula} -> "
            f"{reducedInfo.formula}' places the electrons on the product "
            "side (an oxidation).  Swap the oxidized and reduced forms."
        )

    return RedoxCouple(
        oxidized=oxidizedInfo.formula,
        reduced=reducedInfo.formula,
        electrons=half.electronsTransferred,
        potential=float(potential),
        note=note,
        coupleId=key,
        halfReaction=str(half),
    )


def loadCoupleDatabase(filePath: str | Path | None = None) -> dict[str, RedoxCouple]:
    """
    Load a redox-couple database (JSON object keyed by couple id).

    Without arguments the built-in ``StandardReductionPotentials.json``
    (OpenStax Chemistry 2e appendix values) is loaded.  Each definition
    needs ``oxidized``, ``reduced`` and ``potential`` (volts, for the
    reduction as written) and may carry a ``note``; the electron count and
    the display half-reaction are derived by balancing the couple.

    Raises:
        ElectrochemistryError: on any invalid couple definition.
        FileNotFoundError: if the file does not exist.
    """

    return loadJsonDatabase(
        filePath,
        defaultFilePath=_COUPLE_DATABASE_PATH,
        label="redox couple",
        buildEntry=_buildCouple,
    )


#: The built-in couple registry used by default for every ranking call.
REDOX_COUPLES: dict[str, RedoxCouple] = loadCoupleDatabase()


def createCustomCouple(
    oxidized: str,
    reduced: str,
    potential: float,
    *,
    coupleId: str | None = None,
    note: str | None = None,
) -> RedoxCouple:
    """
    Create and register a custom redox couple for this Python session.

    The couple is validated the same way as database entries (the pair
    must balance as a reduction half-reaction) and is added to the default
    registry ``REDOX_COUPLES``, so subsequent ``rankReducingAgents`` /
    ``rankOxidizingAgents`` calls use it automatically.

    Args:
        oxidized:  species string of the oxidized form, e.g. ``"XeO3"``.
        reduced:   species string of the reduced form, e.g. ``"Xe"``.
        potential: standard reduction potential E° in volts for the
                   reduction ``oxidized -> reduced`` as balanced in acidic
                   medium.
        coupleId:  registry key; defaults to ``"<oxidized>/<reduced>"``
                   using the canonical species strings.
        note:      optional caveat (medium, source, ...).

    Returns:
        The registered RedoxCouple.

    Raises:
        ElectrochemistryError: if the species strings are malformed, the
            pair is not a valid reduction half-reaction, or the couple id
            is already registered.
    """

    if coupleId is None:
        try:
            coupleId = (
                f"{parseFormula(oxidized).formula}/{parseFormula(reduced).formula}"
            )
        except Exception as error:
            raise ElectrochemistryError(
                f"Cannot create the couple: unparseable species string "
                f"({error})"
            ) from error

    try:
        key = validateNewRegistryKey(REDOX_COUPLES, coupleId, label="Couple")
    except ValueError as error:
        raise ElectrochemistryError(str(error)) from error

    # A couple already registered under a different id (e.g. "Zn2+/Zn"
    # spelled "Zn^2+/Zn") must not be registered twice.
    try:
        oxidizedCanonical = parseFormula(oxidized).formula
        reducedCanonical = parseFormula(reduced).formula
    except Exception as error:
        raise ElectrochemistryError(
            f"Cannot create the couple: unparseable species string ({error})"
        ) from error
    for existing in REDOX_COUPLES.values():
        if (
            existing.oxidized == oxidizedCanonical
            and existing.reduced == reducedCanonical
        ):
            raise ElectrochemistryError(
                f"Couple already exists: '{existing.coupleId}' covers the "
                f"same pair {oxidizedCanonical} / {reducedCanonical}; rank "
                "with the built-in couple instead of re-registering it."
            )

    couple = _buildCouple(
        key,
        {
            "oxidized": oxidized,
            "reduced": reduced,
            "potential": potential,
            "note": note,
        },
    )
    REDOX_COUPLES[key] = couple
    return couple


# =============================================================
# Agent ranking
# =============================================================

def _resolveCouples(couples: dict[str, RedoxCouple] | None) -> dict[str, RedoxCouple]:
    if couples is None:
        return REDOX_COUPLES
    if not isinstance(couples, dict) or not all(
        isinstance(c, RedoxCouple) for c in couples.values()
    ):
        raise ElectrochemistryError(
            "couples must be None (use the built-in registry) or a dict "
            "mapping couple id -> RedoxCouple, as returned by "
            "loadCoupleDatabase()."
        )
    return couples


def _canonicalizeInput(species: list[str], role: str) -> list[str]:
    if isinstance(species, str) or not isinstance(species, (list, tuple)):
        raise ElectrochemistryError(
            f"species must be a list of species strings, got "
            f"{type(species).__name__}."
        )
    if not species:
        raise ElectrochemistryError(
            f"species list is empty; nothing to rank as {role} agents."
        )

    canonical: list[str] = []
    seen: set[str] = set()
    for token in species:
        info = parseFormula(token)  # FormulaParseError propagates (descriptive)
        if info.isElectron():
            raise ElectrochemistryError(
                f"'{token}' is a free electron and cannot be ranked as an "
                f"{role} agent."
            )
        if info.formula not in seen:
            seen.add(info.formula)
            canonical.append(info.formula)
    return canonical


@dataclass(frozen=True)
class RankedAgent:
    """One species ranked as an oxidizing/reducing agent.

    Attributes:
        species:   canonical species string.
        potential: standard reduction potential (V) of the couple that
                   decides its strength.
        couple:    the RedoxCouple used.
    """

    species: str
    potential: float
    couple: RedoxCouple


@dataclass(frozen=True)
class NonAgent:
    """A listed species that cannot act in the requested role.

    Attributes:
        species: canonical species string.
        reason:  one-sentence explanation (oxidized form of a known couple,
                 or unknown to the database).
    """

    species: str
    reason: str


@dataclass
class AgentRanking:
    """Result of ``rankReducingAgents`` / ``rankOxidizingAgents``.

    Attributes:
        kind:      "reducing" or "oxidizing".
        ranked:    the species that can act in the requested role,
                   strongest first (each with its deciding couple).
        notAgents: the remaining listed species with a reason why they
                   cannot act in the requested role.
    """

    kind: str
    ranked: list[RankedAgent] = field(default_factory=list)
    notAgents: list[NonAgent] = field(default_factory=list)

    @property
    def agents(self) -> list[str]:
        """The ranked species names only, strongest first."""
        return [agent.species for agent in self.ranked]

    @property
    def strongest(self) -> RankedAgent:
        """The strongest agent in the ranking."""
        if not self.ranked:
            raise ElectrochemistryError(
                f"No species in the list can act as {self.kind} agents."
            )
        return self.ranked[0]

    def __str__(self) -> str:
        direction = (
            "lowest E° first" if self.kind == "reducing" else "highest E° first"
        )
        lines = [
            f"{self.kind.capitalize()} agents, strongest first ({direction}):"
        ]
        for position, agent in enumerate(self.ranked, start=1):
            lines.append(
                f"  {position}. {agent.species:<10} E° = {agent.potential:+.3f} V"
                f"   ({agent.couple.halfReaction})"
            )
        if self.notAgents:
            lines.append(f"Not {self.kind} agents:")
            for nonAgent in self.notAgents:
                lines.append(f"  - {nonAgent.species}: {nonAgent.reason}")
        return "\n".join(lines)


def _rankAgents(
    species: list[str],
    kind: str,
    couples: dict[str, RedoxCouple] | None,
) -> AgentRanking:
    database = _resolveCouples(couples)

    # The role a species plays: as a reducing agent it must be the reduced
    # form of a couple; as an oxidizing agent the oxidized form.
    wantedForm, otherForm = (
        ("reduced", "oxidized") if kind == "reducing" else ("oxidized", "reduced")
    )

    wantedIndex: dict[str, list[RedoxCouple]] = {}
    otherIndex: dict[str, list[RedoxCouple]] = {}
    for couple in database.values():
        wantedIndex.setdefault(getattr(couple, wantedForm), []).append(couple)
        otherIndex.setdefault(getattr(couple, otherForm), []).append(couple)

    if kind == "reducing":
        def better(a: RedoxCouple, b: RedoxCouple) -> RedoxCouple:
            # Most easily oxidized = lowest reduction potential.
            return a if a.potential <= b.potential else b
    else:
        def better(a: RedoxCouple, b: RedoxCouple) -> RedoxCouple:
            # Strongest electron acceptor = highest reduction potential.
            return a if a.potential >= b.potential else b

    ranked: list[RankedAgent] = []
    notAgents: list[NonAgent] = []

    for canonical in _canonicalizeInput(species, kind):
        wantedCouples = wantedIndex.get(canonical)
        if wantedCouples:
            best = wantedCouples[0]
            for candidate in wantedCouples[1:]:
                best = better(best, candidate)
            ranked.append(
                RankedAgent(species=canonical, potential=best.potential, couple=best)
            )
            continue

        otherCouples = otherIndex.get(canonical)
        if otherCouples:
            ids = sorted(couple.coupleId for couple in otherCouples)
            if kind == "reducing":
                reason = (
                    f"it is the oxidized form of the couple(s) "
                    f"{', '.join(ids)}; it can only gain electrons, so it "
                    "acts as an oxidizing agent, not a reducing agent."
                )
            else:
                reason = (
                    f"it is the reduced form of the couple(s) "
                    f"{', '.join(ids)}; it can only donate electrons, so it "
                    "acts as a reducing agent, not an oxidizing agent."
                )
            notAgents.append(NonAgent(species=canonical, reason=reason))
            continue

        notAgents.append(
            NonAgent(
                species=canonical,
                reason=(
                    "no couple in the database contains it; register one "
                    "with createCustomCouple(...) if it should be ranked."
                ),
            )
        )

    if kind == "reducing":
        ranked.sort(key=lambda agent: (agent.potential, agent.species))
    else:
        ranked.sort(key=lambda agent: (-agent.potential, agent.species))

    return AgentRanking(kind=kind, ranked=ranked, notAgents=notAgents)


def rankReducingAgents(
    species: list[str],
    *,
    couples: dict[str, RedoxCouple] | None = None,
) -> AgentRanking:
    """
    Rank the given species by strength as **reducing agents**.

    A species is a reducing agent only if it is the *reduced* form of a
    known redox couple (it can donate electrons).  Strength is measured by
    the standard reduction potential E° of that couple: **the more negative
    E°, the stronger the reducing agent**.  Species that are only known as
    oxidized forms (e.g. ``Mg^2+``, ``Pb^2+``) or that are unknown to the
    database are reported in ``notAgents`` with a reason instead of being
    ranked.

    Args:
        species: species strings, e.g.
            ``["Pb^2+", "Mg", "K", "Mg^2+", "Pt"]``.  Duplicates are
            collapsed to their first occurrence.
        couples: optional replacement database (dict couple id ->
            RedoxCouple, as returned by ``loadCoupleDatabase``); by default
            the built-in table plus any ``createCustomCouple`` additions.

    Returns:
        AgentRanking with ``ranked`` (strongest first) and ``notAgents``;
        ``str(ranking)`` renders a formatted report.

    Raises:
        ElectrochemistryError: on an empty list, a non-list input, or a
            free electron among the species.
        FormulaParseError: on a malformed species string.
    """

    return _rankAgents(species, "reducing", couples)


def rankOxidizingAgents(
    species: list[str],
    *,
    couples: dict[str, RedoxCouple] | None = None,
) -> AgentRanking:
    """
    Rank the given species by strength as **oxidizing agents** (mirror
    image of :func:`rankReducingAgents`).

    A species is an oxidizing agent only if it is the *oxidized* form of a
    known redox couple; strength is the standard reduction potential E° of
    that couple: **the more positive E°, the stronger the oxidizing
    agent**.

    See :func:`rankReducingAgents` for the remaining parameters, the
    return value and the raised errors.
    """

    return _rankAgents(species, "oxidizing", couples)


def reducingAgents(
    species: list[str],
    *,
    couples: dict[str, RedoxCouple] | None = None,
) -> list[str]:
    """Convenience wrapper: only the species that act as reducing agents,
    strongest first (see :func:`rankReducingAgents`)."""

    return rankReducingAgents(species, couples=couples).agents


def oxidizingAgents(
    species: list[str],
    *,
    couples: dict[str, RedoxCouple] | None = None,
) -> list[str]:
    """Convenience wrapper: only the species that act as oxidizing agents,
    strongest first (see :func:`rankOxidizingAgents`)."""

    return rankOxidizingAgents(species, couples=couples).agents
