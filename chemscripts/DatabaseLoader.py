"""
DatabaseLoader.py — shared JSON database loading and registry handling.

Every subject module keeps its species/constant data in a JSON file next
to the module that loads it (TitrationSpecies.json, VanderwaalsConstants.json,
Ligands.json, TransitionMetals.json, ...).  The load-and-validate
boilerplate used to be copy-pasted in each module; it lives here now.

Provides:

- ``loadJsonDatabase``      load a JSON object file into a dict, running a
                            per-entry builder/validation callback.
- ``validateNewRegistryKey`` validate a name for a custom entry and check
                            it is not already registered (the shared part
                            of every ``createCustom*`` function).

Failures are hard and descriptive (guideline 1): missing file ->
``FileNotFoundError``, anything structurally wrong with the JSON ->
``ValueError``.
"""

import json
from pathlib import Path
from typing import Any, Callable

__all__ = ["loadJsonDatabase", "validateNewRegistryKey"]


def loadJsonDatabase(
    filePath: str | Path | None,
    *,
    defaultFilePath: str | Path,
    label: str,
    buildEntry: Callable[[str, dict[str, Any]], Any],
    normalizeKey: Callable[[str], str] | None = None,
) -> dict[str, Any]:
    """
    Load a JSON-object database file into ``{key: builtEntry}``.

    Args:
        filePath: Path to the JSON file, or ``None`` to use
            ``defaultFilePath``.
        defaultFilePath: Database file used when ``filePath`` is ``None``
            (pass ``Path(__file__).parent / "..."`` from the caller).
        label: Lower-case noun used in error messages, e.g. ``"species"``,
            ``"ligand"``, ``"Van der Waals"``.
        buildEntry: Callback ``(key, definition) -> entry`` that validates
            one raw JSON definition (must be a dict) and builds the stored
            value.  Raise ``ValueError`` with a descriptive message to
            reject an entry.
        normalizeKey: Optional transform applied to each stripped raw name,
            e.g. ``str.lower`` for case-insensitive databases.

    Returns:
        The loaded database mapping key -> entry, in file order.

    Raises:
        FileNotFoundError: if the resolved file does not exist.
        ValueError: if the file is not valid JSON, its top level is not an
            object, a name is empty after normalization, a name is
            duplicated (after normalization), a definition is not a JSON
            object, or ``buildEntry`` rejects the definition.
    """

    if filePath is None:
        filePath = defaultFilePath

    filePath = Path(filePath)

    if not filePath.is_file():
        raise FileNotFoundError(f"{label} database not found: {filePath}")

    with filePath.open("r", encoding="utf-8") as file:
        rawDatabase = json.load(file)

    if not isinstance(rawDatabase, dict):
        raise ValueError(f"{label} database must be a JSON object.")

    database: dict[str, Any] = {}

    for rawName, definition in rawDatabase.items():

        key = rawName.strip()
        if normalizeKey is not None:
            key = normalizeKey(key)

        if not key:
            raise ValueError(f"{label} names cannot be empty.")

        if key in database:
            raise ValueError(f"Duplicate {label} in database: {key}")

        if not isinstance(definition, dict):
            raise ValueError(f"Invalid definition for {label} '{key}'.")

        database[key] = buildEntry(key, definition)

    return database


def validateNewRegistryKey(
    registry: dict[str, Any],
    name: str,
    *,
    label: str,
    normalizeKey: Callable[[str], str] | None = None,
) -> str:
    """
    Validate ``name`` as a key for a new custom entry in ``registry``.

    Checks that the name is a non-empty string and that its normalized
    form is not already registered.  Does **not** insert anything; the
    caller builds its entry and inserts it under the returned key.

    Args:
        registry: The existing database/alias mapping to check against.
        name: The proposed name.
        label: Capitalized noun for error messages, e.g. ``"Species"``,
            ``"Gas"``, ``"Ligand"``.
        normalizeKey: Optional transform applied to the stripped name,
            e.g. ``str.lower`` for case-insensitive registries.

    Returns:
        The normalized key to register the entry under.

    Raises:
        ValueError: if ``name`` is not a string, is empty after
            stripping/normalization, or is already registered.
    """

    if not isinstance(name, str):
        raise ValueError(
            f"{label} name must be a string, got {type(name).__name__}."
        )

    key = name.strip()
    if normalizeKey is not None:
        key = normalizeKey(key)

    if not key:
        raise ValueError(f"{label} names cannot be empty.")

    if key in registry:
        raise ValueError(f"{label} already exists: {key}")

    return key
