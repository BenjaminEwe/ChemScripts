"""
Solubility.py — classify ionic salts as soluble or insoluble using the
solubility guidelines of OpenStax Chemistry 2e, Table 4.1
("Solubility Guidelines for Ionic Compounds in Water").

Answers the typical exercise: *"Which of these N salts are (very)
soluble?"*  The textbook guidelines are binary (soluble / insoluble);
every salt the table calls soluble is soluble enough to count as
"(very) soluble" in such questions, so ``solubleSalts`` returns exactly
those.

Provides:

- ``saltSolubility``        classify one salt formula -> ``SaltSolubility``.
- ``classifySalts``         classify a list of salt formulas.
- ``solubleSalts``          the subset of a salt list that is soluble.
- ``insolubleSalts``        the subset that is insoluble.
- ``solubilityReport``      a formatted multi-line report for a salt list.
- ``createCustomIon``       add a custom cation/anion at runtime
                            (see guideline 2 in AGENTS.md).
- ``loadIonDatabase``       (re)load the ion database from a JSON file.
- ``loadRuleDatabase``      (re)load the rule database from a JSON file.
- ``SolubilityError``       descriptive error for unclassifiable input.

How it works
------------

1.  The salt formula (hydrate suffixes such as ``CuSO4·5H2O`` are
    stripped first) is split into a cation and an anion by charge
    balancing against the ion database ``SolubilityIons.json``.
2.  The rules in ``SolubilityRules.json`` are applied in file order:
    first the cation-based rule (group 1 cations and NH4+ are always
    soluble), then the first anion-based rule whose ion group matches
    (halides, fluorides, nitrates/acetates/..., sulfates, carbonates/
    phosphates/..., hydroxides).  Each anion rule lists its exception
    cations (and exception cation groups); an exception flips the
    outcome.

Everything fails hard with a descriptive error on invalid input
(guideline 1): a salt whose ions are not in the database raises
``SolubilityError`` suggesting ``createCustomIon``.

Notation is the same as ``ChemFormula.parseFormula``: charges are
written with a caret (``SO4^2-``, ``NH4^+``); a salt formula itself is
neutral (``PbCl2``, ``Ca(OH)2``, ``NH4NO3``).
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from math import gcd

from .ChemFormula import FormulaInfo, FormulaParseError, parseFormula
from .DatabaseLoader import loadJsonDatabase

__all__ = [
    "SaltSolubility",
    "SolubilityError",
    "SolubilityIon",
    "SolubilityRule",
    "classifySalts",
    "createCustomIon",
    "insolubleSalts",
    "loadIonDatabase",
    "loadRuleDatabase",
    "saltSolubility",
    "solubleSalts",
    "solubilityReport",
]


# =============================================================
# Errors
# =============================================================

class SolubilityError(ValueError):
    """Raised when a salt formula cannot be classified as soluble/insoluble."""


# =============================================================
# Data types
# =============================================================

@dataclass(frozen=True)
class SolubilityIon:
    """One ion of the solubility ion database.

    Attributes:
        formula: Canonical ion formula with caret charge notation
            (``SO4^2-``).
        name: Human-readable ion name used in reason strings.
        kind: ``"cation"`` or ``"anion"``.
        groups: Rule-group tags the ion belongs to (match the ``groups``
            and ``exceptionCationGroups`` entries of the rule database).
    """

    formula: str
    name: str
    kind: str
    groups: tuple[str, ...]


@dataclass(frozen=True)
class SolubilityRule:
    """One solubility guideline from ``SolubilityRules.json``.

    Attributes:
        key: Rule name (e.g. ``"halides"``), in file order.
        kind: ``"cation"`` (rule matches on the salt's cation) or
            ``"anion"`` (rule matches on the salt's anion).
        groups: Ion groups this rule applies to.
        solubility: Outcome of the rule, ``"soluble"`` or ``"insoluble"``.
        exceptionCations: Cation formulas that flip the outcome.
        exceptionCationGroups: Cation groups that flip the outcome.
        description: Human-readable summary of the guideline.
    """

    key: str
    kind: str
    groups: tuple[str, ...]
    solubility: str
    exceptionCations: tuple[str, ...]
    exceptionCationGroups: tuple[str, ...]
    description: str


@dataclass(frozen=True)
class SaltSolubility:
    """Classification result for one salt formula.

    Attributes:
        formula: Canonical anhydrous salt formula (hydrate suffix
            stripped, charge notation canonicalized).
        cation: Canonical cation formula of the split.
        anion: Canonical anion formula of the split.
        cationCount: Number of cations per formula unit.
        anionCount: Number of anions per formula unit.
        solubility: ``"soluble"`` or ``"insoluble"`` per Table 4.1.
        rule: Key of the rule that decided the outcome.
        reason: One-sentence justification citing the guideline.
    """

    formula: str
    cation: str
    anion: str
    cationCount: int
    anionCount: int
    solubility: str
    rule: str
    reason: str

    @property
    def isSoluble(self) -> bool:
        """True if the salt is classified as soluble."""
        return self.solubility == "soluble"


# =============================================================
# Database loading
# =============================================================

_HERE = os.path.dirname(os.path.abspath(__file__))
_IONS_FILE = os.path.join(_HERE, "SolubilityIons.json")
_RULES_FILE = os.path.join(_HERE, "SolubilityRules.json")

_ION_KINDS = ("cation", "anion")
_SOLUBILITIES = ("soluble", "insoluble")


def _buildIon(key: str, definition: dict) -> SolubilityIon:
    kind = definition.get("kind")
    if kind not in _ION_KINDS:
        raise ValueError(
            f"Invalid kind '{kind}' for ion '{key}': must be one of "
            f"{', '.join(_ION_KINDS)}."
        )

    try:
        info = parseFormula(key)
    except FormulaParseError as exc:
        raise ValueError(f"Ion '{key}' is not a valid formula: {exc}") from exc

    if info.charge == 0:
        raise ValueError(
            f"Ion '{key}' must carry a charge (write it with caret "
            "notation, e.g. 'SO4^2-')."
        )
    if kind == "cation" and info.charge <= 0:
        raise ValueError(
            f"Ion '{key}' is declared a cation but its charge is "
            f"{info.charge}."
        )
    if kind == "anion" and info.charge >= 0:
        raise ValueError(
            f"Ion '{key}' is declared an anion but its charge is "
            f"{info.charge}."
        )

    name = definition.get("name")
    if not isinstance(name, str) or not name.strip():
        raise ValueError(f"Ion '{key}' needs a non-empty 'name'.")

    groups = definition.get("groups", [])
    if not isinstance(groups, list) or not all(
        isinstance(g, str) and g.strip() for g in groups
    ):
        raise ValueError(
            f"Ion '{key}' groups must be a list of non-empty strings."
        )

    return SolubilityIon(
        formula=info.formula,
        name=name.strip(),
        kind=kind,
        groups=tuple(g.strip() for g in groups),
    )


def _buildRule(key: str, definition: dict) -> SolubilityRule:
    kind = definition.get("kind")
    if kind not in ("cation", "anion"):
        raise ValueError(
            f"Invalid kind '{kind}' for rule '{key}': must be 'cation' "
            "or 'anion'."
        )

    solubility = definition.get("solubility")
    if solubility not in _SOLUBILITIES:
        raise ValueError(
            f"Invalid solubility '{solubility}' for rule '{key}': must be "
            f"one of {', '.join(_SOLUBILITIES)}."
        )

    groups = definition.get("groups", [])
    if not isinstance(groups, list) or not groups or not all(
        isinstance(g, str) and g.strip() for g in groups
    ):
        raise ValueError(
            f"Rule '{key}' needs a non-empty 'groups' list of strings."
        )

    exceptionCations = definition.get("exceptionCations", [])
    exceptionCationGroups = definition.get("exceptionCationGroups", [])
    for label, value in (
        ("exceptionCations", exceptionCations),
        ("exceptionCationGroups", exceptionCationGroups),
    ):
        if not isinstance(value, list) or not all(
            isinstance(item, str) and item.strip() for item in value
        ):
            raise ValueError(
                f"Rule '{key}' {label} must be a list of non-empty strings."
            )

    description = definition.get("description")
    if not isinstance(description, str) or not description.strip():
        raise ValueError(f"Rule '{key}' needs a non-empty 'description'.")

    return SolubilityRule(
        key=key,
        kind=kind,
        groups=tuple(g.strip() for g in groups),
        solubility=solubility,
        exceptionCations=tuple(c.strip() for c in exceptionCations),
        exceptionCationGroups=tuple(g.strip() for g in exceptionCationGroups),
        description=description.strip(),
    )


def _checkRuleReferences(rules: dict[str, SolubilityRule]) -> None:
    """Every referenced exception cation/group must exist somewhere."""
    ionFormulas = set()
    ionGroups = set()
    for ion in _IONS.values():
        ionFormulas.add(ion.formula)
        ionGroups.update(ion.groups)

    for rule in rules.values():
        for cation in rule.exceptionCations:
            if cation not in ionFormulas:
                raise ValueError(
                    f"Rule '{rule.key}' lists exception cation '{cation}' "
                    "which is not in the ion database."
                )
        for group in rule.exceptionCationGroups:
            if group not in ionGroups:
                raise ValueError(
                    f"Rule '{rule.key}' lists exception cation group "
                    f"'{group}' which no ion in the ion database has."
                )


def loadIonDatabase(filePath: str | os.PathLike | None = None) -> dict[str, SolubilityIon]:
    """
    Load the solubility ion database from a JSON file.

    Args:
        filePath: Path to a JSON object mapping canonical ion formula ->
            ``{"name": ..., "kind": "cation"|"anion", "groups": [...]}``.
            ``None`` loads the packaged ``SolubilityIons.json``.

    Returns:
        Mapping canonical ion formula -> ``SolubilityIon``, in file order.

    Raises:
        FileNotFoundError: if the file does not exist.
        ValueError: if the JSON structure is invalid.
        FormulaParseError: if an ion key is not a valid formula.
    """

    return loadJsonDatabase(
        filePath,
        defaultFilePath=_IONS_FILE,
        label="solubility ion",
        buildEntry=_buildIon,
    )


def loadRuleDatabase(filePath: str | os.PathLike | None = None) -> dict[str, SolubilityRule]:
    """
    Load the solubility rule database from a JSON file.

    Args:
        filePath: Path to a JSON object mapping rule key ->
            ``{"kind": ..., "groups": [...], "solubility": ...,
            "exceptionCations": [...], "exceptionCationGroups": [...],
            "description": ...}``.  ``None`` loads the packaged
            ``SolubilityRules.json``.

    Returns:
        Mapping rule key -> ``SolubilityRule``, in file order (rules are
        applied in this order).

    Raises:
        FileNotFoundError: if the file does not exist.
        ValueError: if the JSON structure is invalid or a rule references
            an ion/group that no ion has.
    """

    rules = loadJsonDatabase(
        filePath,
        defaultFilePath=_RULES_FILE,
        label="solubility rule",
        buildEntry=_buildRule,
    )
    _checkRuleReferences(rules)
    return rules


_IONS: dict[str, SolubilityIon] = loadIonDatabase()
_RULES: dict[str, SolubilityRule] = loadRuleDatabase()


def createCustomIon(
    formula: str,
    kind: str,
    *,
    name: str | None = None,
    groups: list[str] | tuple[str, ...] = (),
) -> SolubilityIon:
    """
    Register a custom ion so salts containing it can be classified
    (guideline 2 in AGENTS.md).

    Args:
        formula: Ion formula with caret charge notation, e.g.
            ``"NO2^-"`` or ``"CN^-"``.
        kind: ``"cation"`` or ``"anion"``; must match the sign of the
            charge.
        name: Optional human-readable name used in reason strings;
            defaults to the formula.
        groups: Rule-group tags, e.g. ``["alwaysSoluble"]`` for a cation
            that is always soluble, or ``["halide"]`` for an anion that
            should follow the halide rule.  Group names must match
            groups used by ``SolubilityRules.json`` so a rule actually
            fires; an ion with no groups is classifiable but never
            matches a rule.

    Returns:
        The registered ``SolubilityIon``.

    Raises:
        SolubilityError: if the formula is invalid, the kind does not
            match the charge, a group is unknown, or the ion already
            exists.
    """

    try:
        info = parseFormula(formula)
    except FormulaParseError as exc:
        raise SolubilityError(f"Custom ion formula is invalid: {exc}") from exc

    if info.charge == 0:
        raise SolubilityError(
            f"Custom ion '{formula}' must carry a charge (caret notation, "
            "e.g. 'NO2^-')."
        )
    if kind not in _ION_KINDS:
        raise SolubilityError(
            f"Custom ion kind must be one of {', '.join(_ION_KINDS)}, "
            f"got '{kind}'."
        )
    if kind == "cation" and info.charge <= 0:
        raise SolubilityError(
            f"Custom cation '{formula}' must have a positive charge."
        )
    if kind == "anion" and info.charge >= 0:
        raise SolubilityError(
            f"Custom anion '{formula}' must have a negative charge."
        )

    knownGroups = {g for ion in _IONS.values() for g in ion.groups}
    for rule in _RULES.values():
        knownGroups.update(rule.groups)
        knownGroups.update(rule.exceptionCationGroups)

    unknown = [g for g in groups if g not in knownGroups]
    if unknown:
        raise SolubilityError(
            f"Custom ion '{formula}' uses unknown group(s) "
            f"{', '.join(unknown)}; known groups are: "
            f"{', '.join(sorted(knownGroups))}."
        )

    key = info.formula
    if key in _IONS:
        raise SolubilityError(
            f"Custom ion '{key}' already exists; use it directly."
        )

    ion = SolubilityIon(
        formula=key,
        name=(name.strip() if isinstance(name, str) and name.strip() else key),
        kind=kind,
        groups=tuple(groups),
    )
    _IONS[key] = ion
    return ion


# =============================================================
# Salt splitting (formula -> cation + anion by charge balancing)
# =============================================================

_HYDRATE_SPLIT_RE = re.compile(r"[·•*.]")
_MAX_MULTIPLIER = 20


def _splitSalt(formula: str) -> tuple[str, str, int, int, FormulaInfo]:
    """
    Split a neutral salt formula into (cationKey, anionKey, nCation,
    nAnion, parsedInfo) by charge-balancing against the ion database.
    """

    if not isinstance(formula, str):
        raise SolubilityError(
            f"Salt formula must be a string, got {type(formula).__name__}."
        )

    text = formula.strip()
    if not text:
        raise SolubilityError("Salt formula is empty.")

    # Hydrates have the same solubility as the anhydrous salt; classify
    # the first (anhydrous) part only.
    body = _HYDRATE_SPLIT_RE.split(text)[0].strip()
    if not body:
        raise SolubilityError(
            f"Salt formula '{formula}' starts with an empty part (stray "
            "hydrate separator)."
        )

    try:
        info = parseFormula(body)
    except FormulaParseError as exc:
        raise SolubilityError(f"Salt formula is invalid: {exc}") from exc

    if info.charge != 0:
        raise SolubilityError(
            f"'{formula}' carries charge {info.charge}; saltSolubility "
            "classifies neutral ionic salts.  Pass the neutral formula, "
            "e.g. 'CaCl2' instead of its ions."
        )

    cations = {k: v for k, v in _IONS.items() if v.kind == "cation"}
    anions = {k: v for k, v in _IONS.items() if v.kind == "anion"}

    matches: list[tuple[str, str, int, int]] = []
    for cationKey, cation in cations.items():
        cationInfo = parseFormula(cationKey)
        for anionKey, anion in anions.items():
            anionInfo = parseFormula(anionKey)
            qCation = cationInfo.charge
            qAnion = anionInfo.charge

            divisor = gcd(abs(qCation), abs(qAnion))
            baseCation = abs(qAnion) // divisor  # n = base * k
            baseAnion = abs(qCation) // divisor

            for k in range(1, _MAX_MULTIPLIER + 1):
                nCation = baseCation * k
                nAnion = baseAnion * k

                combined: dict[str, int] = {}
                for el, count in cationInfo.elements.items():
                    combined[el] = combined.get(el, 0) + count * nCation
                for el, count in anionInfo.elements.items():
                    combined[el] = combined.get(el, 0) + count * nAnion

                if combined == info.elements:
                    matches.append((cationKey, anionKey, nCation, nAnion))
                    break
                # Once every element count meets or exceeds the target
                # there is no point increasing k further.
                if all(
                    combined.get(el, 0) >= count
                    for el, count in info.elements.items()
                ):
                    break

    if not matches:
        raise SolubilityError(
            f"Cannot split '{formula}' into a known cation and anion: no "
            "charge-balanced combination of ions from the solubility ion "
            "database matches its composition.  If the salt contains an "
            "ion the database does not know, register it with "
            "createCustomIon (e.g. createCustomIon('NO2^-', 'anion')) and "
            "retry."
        )

    if len(set(matches)) > 1:
        candidates = ", ".join(
            f"{nCation} x {cationKey} + {nAnion} x {anionKey}"
            for cationKey, anionKey, nCation, nAnion in matches
        )
        raise SolubilityError(
            f"'{formula}' matches several ion combinations ambiguously: "
            f"{candidates}.  If one of them is wrong, register the "
            "intended ion with createCustomIon or report the ambiguity."
        )

    cationKey, anionKey, nCation, nAnion = matches[0]
    return cationKey, anionKey, nCation, nAnion, info


# =============================================================
# Rule application
# =============================================================

_GROUP_LABELS = {
    "alwaysSoluble": "group 1 cation or NH4+",
    "group1": "group 1 cation",
    "group2": "group 2 metal cation",
}


def _groupLabel(group: str) -> str:
    return _GROUP_LABELS.get(group, group)


def _withoutTrailingPeriod(text: str) -> str:
    return text[:-1] if text.endswith(".") else text


def _classifySplit(
    formula: str,
    cationKey: str,
    anionKey: str,
    nCation: int,
    nAnion: int,
    info: FormulaInfo,
) -> SaltSolubility:
    cation = _IONS[cationKey]
    anion = _IONS[anionKey]

    # 1. Cation-based rules (file order): group 1 cations and NH4+ are
    #    always soluble, no exceptions.
    for rule in _RULES.values():
        if rule.kind != "cation":
            continue
        if not set(cation.groups) & set(rule.groups):
            continue
        return SaltSolubility(
            formula=info.formula,
            cation=cationKey,
            anion=anionKey,
            cationCount=nCation,
            anionCount=nAnion,
            solubility=rule.solubility,
            rule=rule.key,
            reason=(
                f"{cation.name} ({cationKey}) is in the "
                f"{', '.join(rule.groups)} group: {rule.description}."
            ),
        )

    # 2. Anion-based rules (file order), with exception cations.
    for rule in _RULES.values():
        if rule.kind != "anion":
            continue
        if not set(anion.groups) & set(rule.groups):
            continue

        exceptionHit = cationKey in rule.exceptionCations or bool(
            set(cation.groups) & set(rule.exceptionCationGroups)
        )
        if exceptionHit:
            if rule.exceptionCations and cationKey in rule.exceptionCations:
                exceptionText = (
                    f"{cation.name} ({cationKey}) is a listed exception "
                    f"cation ({', '.join(rule.exceptionCations)})"
                )
            else:
                exceptionText = (
                    f"{cation.name} ({cationKey}) belongs to an exception "
                    "group ("
                    + ", ".join(_groupLabel(g) for g in rule.exceptionCationGroups)
                    + ")"
                )
            outcome = (
                "soluble" if rule.solubility == "insoluble" else "insoluble"
            )
            reason = (
                f"{_withoutTrailingPeriod(rule.description)}; "
                f"{exceptionText}, so the salt is {outcome}."
            )
        else:
            outcome = rule.solubility
            if rule.exceptionCations or rule.exceptionCationGroups:
                allExceptions = list(rule.exceptionCations) + [
                    f"any {_groupLabel(group)}"
                    for group in rule.exceptionCationGroups
                ]
                exceptionText = (
                    f"; {cation.name} ({cationKey}) is not among the "
                    f"exceptions ({', '.join(allExceptions)})"
                )
            else:
                exceptionText = ""
            reason = (
                f"{_withoutTrailingPeriod(rule.description)}{exceptionText}."
            )

        return SaltSolubility(
            formula=info.formula,
            cation=cationKey,
            anion=anionKey,
            cationCount=nCation,
            anionCount=nAnion,
            solubility=outcome,
            rule=rule.key,
            reason=reason,
        )

    raise SolubilityError(
        f"'{formula}' splits into {cationKey} + {anionKey}, but neither "
        "ion matches any solubility rule; the solubility cannot be "
        "decided.  Extend the rules with loadRuleDatabase or give the "
        "ion a rule group via createCustomIon."
    )


# =============================================================
# Public API
# =============================================================

def saltSolubility(formula: str) -> SaltSolubility:
    """
    Classify one ionic salt as soluble or insoluble per the OpenStax
    Chemistry 2e solubility guidelines (Table 4.1).

    The salt formula is split into a cation and an anion by charge
    balancing against the ion database, then the solubility rules are
    applied in order (cation rule first, then the matching anion rule,
    checking its exception cations).

    Args:
        formula: Neutral salt formula, e.g. ``"PbCl2"``, ``"Ca(OH)2"``,
            ``"NH4NO3"``, ``"Fe2(SO4)3"``.  Hydrates such as
            ``"CuSO4·5H2O"`` are classified as their anhydrous salt.

    Returns:
        A ``SaltSolubility`` with the ion split, the solubility
        classification, the deciding rule and a one-sentence reason.

    Raises:
        SolubilityError: if the formula is malformed, not neutral, or
            cannot be split into known ions (use ``createCustomIon`` for
            ions the database does not know).
    """

    cationKey, anionKey, nCation, nAnion, info = _splitSalt(formula)
    return _classifySplit(formula, cationKey, anionKey, nCation, nAnion, info)


def classifySalts(formulas: list[str]) -> list[SaltSolubility]:
    """
    Classify a list of salt formulas (the "which of these N salts are
    soluble?" exercise type).

    Args:
        formulas: List of neutral salt formula strings, e.g.
            ``["AgNO3", "CaCO3", "PbCl2", "K2S"]``.

    Returns:
        A ``SaltSolubility`` per input, in input order.

    Raises:
        SolubilityError: if any formula cannot be classified.
    """

    if not isinstance(formulas, list):
        raise SolubilityError(
            f"formulas must be a list of strings, got "
            f"{type(formulas).__name__}."
        )
    return [saltSolubility(formula) for formula in formulas]


def solubleSalts(formulas: list[str]) -> list[str]:
    """
    Return the canonical formulas of the salts in ``formulas`` that are
    soluble per Table 4.1 — the direct answer to "which of these salts
    are (very) soluble?".

    Raises:
        SolubilityError: if any formula cannot be classified.
    """

    return [
        result.formula for result in classifySalts(formulas) if result.isSoluble
    ]


def insolubleSalts(formulas: list[str]) -> list[str]:
    """
    Return the canonical formulas of the salts in ``formulas`` that are
    insoluble per Table 4.1.

    Raises:
        SolubilityError: if any formula cannot be classified.
    """

    return [
        result.formula
        for result in classifySalts(formulas)
        if not result.isSoluble
    ]


def solubilityReport(formulas: list[str]) -> str:
    """
    Build a formatted multi-line report classifying each salt in
    ``formulas``, with one line per salt: formula, verdict and reason.

    Raises:
        SolubilityError: if any formula cannot be classified.
    """

    results = classifySalts(formulas)
    if not results:
        return ""
    width = max(len(result.formula) for result in results)
    lines = []
    for result in results:
        verdict = result.solubility.upper()
        lines.append(
            f"{result.formula:<{width}}  {verdict:<9}  {result.reason}"
        )
    return "\n".join(lines)
