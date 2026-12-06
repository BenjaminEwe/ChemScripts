---
title: Organic structures from names
description: Parses IUPAC (and common) organic compound names into molecules, formulas, SMILES and rendered structure drawings (PNG/SVG inline in Jupyter, ASCII in the terminal).
---

# Organic structures from names

## Overview

`chemscripts.OrganicStructures` turns a compound *name* into a structure *drawing*.
Names are parsed by OPSIN (the Open Parser for Systematic IUPAC Nomenclature,
called through `py2opsin`), and the resulting molecule is handled and rendered
with RDKit. Because OPSIN implements the full IUPAC grammar, every family in the
organic chapters — alkanes, alkenes, alkynes, aromatics, alcohols/ethers,
aldehydes/ketones, carboxylic acids/esters, amines/amides — works out of the box.

!!! note
    Requires the optional dependencies `py2opsin` (which needs a Java runtime)
    and `rdkit`: `pip install rdkit py2opsin`.

## API

| Function / Class | Meaning | Input | Returns |
| :--- | :--- | :--- | :--- |
| `parseNameToMol(name)` | Parse a name into a molecule with 2D depiction coordinates | name string | `rdkit.Chem.Mol` |
| `nameToSmiles(name)` | Canonical SMILES of the compound | name string | `str` |
| `nameToFormula(name)` | Molecular formula (Hill notation) | name string | `str` |
| `drawStructure(name)` | Full drawing object (PNG inline in Jupyter) | name string | `StructureDrawing` |
| `structureToAscii(name)` | ASCII skeletal drawing for the terminal | name string | `str` |
| `NameParseError` | Raised when a name cannot be parsed | — | exception |

A `StructureDrawing` exposes `.name`, `.smiles`, `.formula`, `.mol`, plus
`.png()` (bytes), `.svg()` (string), `.ascii()` (string) and `.save(path)`
(`.svg` extension writes SVG, anything else writes PNG). In Jupyter, a bare
`drawStructure(...)` as the last line of a cell displays the structure inline
via its PNG repr.

## Examples

### Primary usage

```python
from chemscripts import drawStructure

# In a notebook, this displays the 2D structure inline:
drawStructure("1-bromo-3-chlorohexane")
```

```python
from chemscripts import nameToFormula, nameToSmiles, structureToAscii

nameToSmiles("2-methylpropane")     # 'CC(C)C'
nameToFormula("1-bromo-3-chlorohexane")  # 'C6H12BrCl'

print(structureToAscii("2-chloropropane"))
```

### Additional usage & edge cases

```python
from chemscripts import drawStructure

drawing = drawStructure("benzoic acid")
print(drawing.formula)          # 'C7H6O2'
drawing.save("benzoicAcid.png") # or .svg for vector output
```

Unparsable input fails hard with a descriptive error:

```python
from chemscripts import nameToSmiles, NameParseError

try:
    nameToSmiles("2-wronglpropane")
except NameParseError as err:
    print(err)  # OPSIN could not parse '2-wronglpropane'. Check the ...
```

## Limitations & Assumptions

* Names must be valid IUPAC systematic names or widely recognized common
  names ("acetic acid", "toluene"). Misspellings are rejected — OPSIN's
  error is reported verbatim in the `NameParseError` message.
* Stereochemistry descriptors (`(R)`, `(E)`, cis/trans) are accepted by OPSIN
  but the ASCII renderer ignores them; the PNG/SVG rendering honors them.
* The ASCII rendering is an approximate monospace sketch rasterized from the
  RDKit 2D coordinates. For publication-quality output use the PNG/SVG
  renderings.
* Charged species, radicals and inorganic names outside OPSIN's scope raise
  `NameParseError`.
