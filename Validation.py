"""
Validation.py — shared numeric input validation.

The same "must be a number, finite, in range" checks used to be
copy-pasted across GasLaws, Stoichiometry and the database loaders; they
live here now.  All functions convert int -> float, reject bool (a bool
is an int in Python and almost always a bug in this position), reject
NaN/inf, and fail hard with a descriptive ``ValueError`` naming the
argument and its unit (guideline 1).

Provides:

- ``validateNumber``       a finite number (any sign), returned as float.
- ``validatePositive``     a strictly positive finite number.
- ``validateNonNegative``  a finite number >= 0.

Units are labels only (e.g. ``"atm"``, ``"L"``, ``"grams"``); they appear
verbatim in error messages.  Pass ``""`` for dimensionless arguments.
"""

from math import isfinite

__all__ = ["validateNumber", "validatePositive", "validateNonNegative"]


def validateNumber(value: float, argumentName: str, unit: str = "") -> float:
    """
    Validate that ``value`` is a real, finite number and return it as float.

    Args:
        value: The value to validate.
        argumentName: Argument name used in the error message.
        unit: Unit label shown in the error message ("" for dimensionless).

    Raises:
        ValueError: if ``value`` is not an int/float (bool is rejected),
            or is not finite (NaN / +-inf).
    """

    if not isinstance(value, (int, float)) or isinstance(value, bool):
        where = f" in {unit}" if unit else ""
        raise ValueError(
            f"{argumentName} must be a number{where}, got {value!r}."
        )

    value = float(value)

    if not isfinite(value):
        raise ValueError(f"{argumentName} must be finite, got {value!r}.")

    return value


def validatePositive(value: float, argumentName: str, unit: str = "") -> float:
    """
    Validate a strictly positive finite quantity and return it as float.

    Args:
        value: The value to validate.
        argumentName: Argument name used in the error message.
        unit: Unit label shown in the error message ("" for dimensionless).

    Raises:
        ValueError: if ``value`` is not an int/float, is not finite, or
            is <= 0.
    """

    value = validateNumber(value, argumentName, unit)

    if value <= 0.0:
        raise ValueError(
            f"{argumentName} must be strictly positive ({unit}); "
            f"got {value!r}."
        )

    return value


def validateNonNegative(
    value: float, argumentName: str, unit: str = ""
) -> float:
    """
    Validate a finite, non-negative quantity and return it as float.

    Args:
        value: The value to validate.
        argumentName: Argument name used in the error message.
        unit: Unit label shown in the error message ("" for dimensionless).

    Raises:
        ValueError: if ``value`` is not an int/float, is not finite, or
            is < 0.
    """

    value = validateNumber(value, argumentName, unit)

    if value < 0.0:
        raise ValueError(
            f"{argumentName} cannot be negative ({unit}); got {value!r}."
        )

    return value
