"""
chemscripts — Python helpers for OpenStax Chemistry 2e exercises.

Each subject lives in its own module (``chemscripts.GasLaws``,
``chemscripts.Titration``, ...), and the public API of every module is
re-exported here, so both import styles work::

    from chemscripts import molarMass
    from chemscripts.MolarMass import molarMass, molarMassBreakdown

The JSON databases (atomic masses, ligands, titration species,
Vanderwaals constants, transition metals) ship inside the package and
are loaded relative to the package directory, so an installed copy of
``chemscripts`` works the same as the repository checkout.
"""

from .ChemFormula import FormulaInfo, FormulaParseError, parseFormula
from .Constants import (
    CONSTANTS,
    AvogadroNumber,
    BohrRadius,
    BoltzmannConstant,
    ElectronMass,
    ElementaryCharge,
    FaradayConstant,
    GasConstant_atm,
    GasConstant_kPa,
    KelvinOffset,
    MolarVolumeSTP,
    NeutronMass,
    PlanckConstant,
    ProtonMass,
    RydbergEnergy,
    SpeedOfLight,
    importConstants,
)
from .CoordinationComplex import (
    STRONG_FIELD_THRESHOLD,
    Geometry,
    Ligand,
    SpinAnalysis,
    TransitionMetal,
    analyzeComplex,
    createCustomLigand,
    createCustomMetal,
    dElectronCount,
    getLigand,
    getMetal,
    loadLigandDatabase,
    loadMetalDatabase,
    oxidationStateFromCharge,
    spectrochemicalSeries,
)
from .DatabaseLoader import loadJsonDatabase, validateNewRegistryKey
from .ElectronConfig import ELEMENT_SYMBOLS, ElectronConfigError, electronConfiguration
from .Electrochemistry import (
    AgentRanking,
    ElectrochemistryError,
    NonAgent,
    RankedAgent,
    RedoxCouple,
    REDOX_COUPLES,
    createCustomCouple,
    loadCoupleDatabase,
    oxidizingAgents,
    rankOxidizingAgents,
    rankReducingAgents,
    reducingAgents,
)
from .GasLaws import (
    GAS_CONSTANT_J,
    GAS_CONSTANT_LATM,
    MIN_TEMPERATURE_K,
    STP_PRESSURE_ATM,
    STP_TEMPERATURE_K,
    combinedGasLaw,
    createCustomGas,
    densityFromMolarMass,
    effusionRateRatio,
    getVanderwaalsConstants,
    loadVanderwaalsDatabase,
    molarMassFromDensity,
    moleFractionsFromPartialPressures,
    partialPressureFromMoleFraction,
    partialPressuresFromMoles,
    rmsSpeed,
    solveIdealGas,
    totalPressureFromPartialPressures,
    vanDerWaalsPressure,
    vanDerWaalsPressureByGasName,
)
from .LewisStructures import (
    LewisAtom,
    LewisStructure,
    LewisStructureError,
    drawLewisStructure,
    printLewisStructure,
)
from .MolarMass import (
    ATOMIC_MASSES,
    MolarMassError,
    ParticleCount,
    molarMass,
    molarMassBreakdown,
    particleCount,
)
from .OrganicStructures import (
    NameParseError,
    StructureDrawing,
    drawStructure,
    nameToFormula,
    nameToSmiles,
    parseNameToMol,
    structureToAscii,
)
from .Redox import (
    MEDIUMS,
    BalancedEquation,
    HalfReaction,
    RedoxBalanceError,
    RedoxBalanceVerdict,
    balanceHalfReaction,
    balanceSkeletonEquation,
    combineHalfReactions,
    isBalancedRedox,
    redoxBalanceVerdict,
)
from .Solubility import (
    SaltSolubility,
    SolubilityError,
    SolubilityIon,
    SolubilityRule,
    classifySalts,
    createCustomIon,
    insolubleSalts,
    loadIonDatabase,
    loadRuleDatabase,
    saltSolubility,
    solubleSalts,
    solubilityReport,
)
from .Stoichiometry import gravimetricAnalysis
from .Titration import (
    SolutionInput,
    SpeciesStrength,
    computeResultingPh,
    createCustomSpecies,
    loadSpeciesDatabase,
)
from .Validation import validateNonNegative, validateNumber, validatePositive

__all__ = [
    # ChemFormula
    "FormulaInfo",
    "FormulaParseError",
    "parseFormula",
    # CoordinationComplex
    "STRONG_FIELD_THRESHOLD",
    "Geometry",
    "Ligand",
    "SpinAnalysis",
    "TransitionMetal",
    "analyzeComplex",
    "createCustomLigand",
    "createCustomMetal",
    "dElectronCount",
    "getLigand",
    "getMetal",
    "loadLigandDatabase",
    "loadMetalDatabase",
    "oxidationStateFromCharge",
    "spectrochemicalSeries",
    # Constants
    "CONSTANTS",
    "AvogadroNumber",
    "BohrRadius",
    "BoltzmannConstant",
    "ElectronMass",
    "ElementaryCharge",
    "FaradayConstant",
    "GasConstant_atm",
    "GasConstant_kPa",
    "KelvinOffset",
    "MolarVolumeSTP",
    "NeutronMass",
    "PlanckConstant",
    "ProtonMass",
    "RydbergEnergy",
    "SpeedOfLight",
    "importConstants",
    # DatabaseLoader
    "loadJsonDatabase",
    "validateNewRegistryKey",
    # ElectronConfig
    "ELEMENT_SYMBOLS",
    "ElectronConfigError",
    "electronConfiguration",
    # Electrochemistry
    "AgentRanking",
    "ElectrochemistryError",
    "NonAgent",
    "RankedAgent",
    "RedoxCouple",
    "REDOX_COUPLES",
    "createCustomCouple",
    "loadCoupleDatabase",
    "oxidizingAgents",
    "rankOxidizingAgents",
    "rankReducingAgents",
    "reducingAgents",
    # GasLaws
    "GAS_CONSTANT_J",
    "GAS_CONSTANT_LATM",
    "MIN_TEMPERATURE_K",
    "STP_PRESSURE_ATM",
    "STP_TEMPERATURE_K",
    "combinedGasLaw",
    "createCustomGas",
    "densityFromMolarMass",
    "effusionRateRatio",
    "getVanderwaalsConstants",
    "loadVanderwaalsDatabase",
    "molarMassFromDensity",
    "moleFractionsFromPartialPressures",
    "partialPressureFromMoleFraction",
    "partialPressuresFromMoles",
    "rmsSpeed",
    "solveIdealGas",
    "totalPressureFromPartialPressures",
    "vanDerWaalsPressure",
    "vanDerWaalsPressureByGasName",
    # LewisStructures
    "LewisAtom",
    "LewisStructure",
    "LewisStructureError",
    "drawLewisStructure",
    "printLewisStructure",
    # MolarMass
    "ATOMIC_MASSES",
    "MolarMassError",
    "ParticleCount",
    "molarMass",
    "molarMassBreakdown",
    "particleCount",
    # OrganicStructures
    "NameParseError",
    "StructureDrawing",
    "drawStructure",
    "nameToFormula",
    "nameToSmiles",
    "parseNameToMol",
    "structureToAscii",
    # Redox
    "MEDIUMS",
    "BalancedEquation",
    "HalfReaction",
    "RedoxBalanceError",
    "RedoxBalanceVerdict",
    "balanceHalfReaction",
    "balanceSkeletonEquation",
    "combineHalfReactions",
    "isBalancedRedox",
    "redoxBalanceVerdict",
    # Solubility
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
    # Stoichiometry
    "gravimetricAnalysis",
    # Titration
    "SolutionInput",
    "SpeciesStrength",
    "computeResultingPh",
    "createCustomSpecies",
    "loadSpeciesDatabase",
    # Validation
    "validateNonNegative",
    "validateNumber",
    "validatePositive",
]
