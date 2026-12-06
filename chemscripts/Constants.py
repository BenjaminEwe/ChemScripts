"""
chemscripts.Constants — physical constants and unit conversions.

A registry of the constants that come up repeatedly when solving
OpenStax Chemistry 2e exercises.  Each constant is a plain module-level
value, e.g.::

    from chemscripts import Constants

    R = Constants.GasConstant_atm
    TK = Constants.KelvinOffset + 25.0

For a quick reference table, call :func:`importConstants`: it prints
every constant with its value, unit and definition, and returns the
constants as a dict so they can be unpacked or looked up by name::

    consts = Constants.importConstants()
    nA = consts["AvogadroNumber"]

Values follow the SI definitions where a constant is exact by
definition (Avogadro's number, elementary charge, Planck constant,
Boltzmann constant, speed of light) and CODATA otherwise.
"""

# --- Gas laws -----------------------------------------------------------

# Ideal gas constant R, for pressures in atm and volumes in liters.
GasConstant_atm = 0.082057

# Ideal gas constant R, for pressures in kPa and volumes in liters.
# Numerically identical to J/(mol*K) because 1 kPa*L == 1 J.
GasConstant_kPa = 8.31446

# Molar volume of an ideal gas at STP (273.15 K and 1 atm).
MolarVolumeSTP = 22.414

# Offset between the Celsius and Kelvin scales: K = degC + KelvinOffset.
KelvinOffset = 273.15

# --- Matter, charge and electrochemistry ---------------------------------

# Number of particles in one mole (exact by SI definition).
AvogadroNumber = 6.02214076e23

# Charge of one mole of electrons, F = AvogadroNumber * ElementaryCharge.
FaradayConstant = 96485.33212

# Charge of a single proton (exact by SI definition; an electron carries
# the same charge with opposite sign).
ElementaryCharge = 1.602176634e-19

# --- Atomic masses -------------------------------------------------------

# Rest mass of an electron.
ElectronMass = 9.1093837015e-31

# Rest mass of a proton.
ProtonMass = 1.67262192369e-27

# Rest mass of a neutron.
NeutronMass = 1.67492749804e-27

# --- Quantum and atomic structure ----------------------------------------

# Planck constant, E = PlanckConstant * frequency (exact by SI definition).
PlanckConstant = 6.62607015e-34

# Speed of light in vacuum (exact by SI definition).
SpeedOfLight = 2.99792458e8

# Boltzmann constant, the gas constant per particle, R / AvogadroNumber
# (exact by SI definition).
BoltzmannConstant = 1.380649e-23

# Rydberg energy, the magnitude of the ground-state hydrogen energy in
# the Bohr model: Ry = PlanckConstant * SpeedOfLight * R_H.
RydbergEnergy = 2.1798723611035e-18

# Bohr radius, the electron-nucleus distance in the ground-state Bohr
# model of hydrogen.
BohrRadius = 5.29177210903e-11

# name -> (value, unit, definition)
CONSTANTS = {
    "GasConstant_atm": (
        GasConstant_atm,
        "L*atm/(mol*K)",
        "Ideal gas constant R for pressure in atm and volume in liters.",
    ),
    "GasConstant_kPa": (
        GasConstant_kPa,
        "kPa*L/(mol*K)",
        "Ideal gas constant R for pressure in kPa and volume in liters "
        "(numerically equal to J/(mol*K) since 1 kPa*L = 1 J).",
    ),
    "MolarVolumeSTP": (
        MolarVolumeSTP,
        "L/mol",
        "Molar volume of an ideal gas at STP (273.15 K and 1 atm).",
    ),
    "KelvinOffset": (
        KelvinOffset,
        "K",
        "Offset between the Celsius and Kelvin scales: "
        "T(K) = T(degC) + KelvinOffset.",
    ),
    "AvogadroNumber": (
        AvogadroNumber,
        "mol^-1",
        "Number of particles in one mole (exact by SI definition).",
    ),
    "FaradayConstant": (
        FaradayConstant,
        "C/mol e^-",
        "Charge of one mole of electrons; "
        "F = AvogadroNumber * ElementaryCharge.",
    ),
    "ElementaryCharge": (
        ElementaryCharge,
        "C",
        "Charge of a single proton (exact by SI definition); an electron "
        "carries the same charge with opposite sign.",
    ),
    "ElectronMass": (
        ElectronMass,
        "kg",
        "Rest mass of an electron.",
    ),
    "ProtonMass": (
        ProtonMass,
        "kg",
        "Rest mass of a proton.",
    ),
    "NeutronMass": (
        NeutronMass,
        "kg",
        "Rest mass of a neutron.",
    ),
    "PlanckConstant": (
        PlanckConstant,
        "J*s",
        "Planck constant, E = PlanckConstant * frequency "
        "(exact by SI definition).",
    ),
    "SpeedOfLight": (
        SpeedOfLight,
        "m/s",
        "Speed of light in vacuum (exact by SI definition).",
    ),
    "BoltzmannConstant": (
        BoltzmannConstant,
        "J/K",
        "Boltzmann constant, the gas constant per particle: "
        "R / AvogadroNumber (exact by SI definition).",
    ),
    "RydbergEnergy": (
        RydbergEnergy,
        "J",
        "Rydberg energy, the magnitude of the ground-state hydrogen "
        "energy in the Bohr model: "
        "Ry = PlanckConstant * SpeedOfLight * R_H.",
    ),
    "BohrRadius": (
        BohrRadius,
        "m",
        "Bohr radius, the electron-nucleus distance in the ground-state "
        "Bohr model of hydrogen.",
    ),
}


def importConstants():
    """Print every constant with its value, unit and definition.

    Returns a dict mapping each constant name to its value, so callers
    can unpack the ones they need::

        consts = importConstants()
        nA = consts["AvogadroNumber"]
    """
    for name, (value, unit, definition) in CONSTANTS.items():
        print(f"{name} = {value} {unit}")
        print(f"    {definition}")
    return {name: value for name, (value, unit, definition) in CONSTANTS.items()}
