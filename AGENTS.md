# Chemistry Notes Project Notes

## Objective

Create a set of python functions which simplify the completion of exercises relevant to the curriculum of `OpenStax Chemistry 2e`. Skip chapter 18 and chapter 21

## Guidelines
1. Fail hard: a wrong answer is not just useless, it is harmful. Try to be descriptive in what went wrong.
2. For areas that require knowledge of chemical species, create a list of common ones for use. (See `TitrationSpecies.json` for an example). Do also allow the creation of custom items that can then be used instead. (See `createCustomSpecies` in `Titration.py` for an example). Create new json files with relevant properties where needed instead of making one big databse: There is no need to follow the schma of `TitrationSpecies.json`.
3. You may use `math`, `numpy`, `sympy`, `pandas`, `networkx`, `scipy` etc.
4. `OpenstaxChemistry2e.pdf` and `myChemNotes.pdf` are available for you to read in this folder. `myChemNotes.pdf` is significnalty smaller so consider reading that one first.
6. If you find new tasks of interest, add them to TODO.md and continue on your current task.
7. If you have completed your task, look at TODO.md to find a next task
8. If you come across a problem that seems difficult to implement in python, add it to HARD_PROBLEMS.md with a note on why this is difficult and go on to a different problem.
9. Keep functionality spread across multiple dedicated files. These are then included in a final package.
10. You do not need to support multiple SI unit inputs and outputs. For example you may require an input to be in Liters, provided that is documented in the function description.

## Pipeline
1. Find a subject that needs implementation, either in TODO.md or by looking at the provided sources
2. Implement
3. Write and run tests
4. Fix any problems
5. Write documentation with examples and explanations for code using Zensical. See further guidelines in `DOCUMENTATION.md` 

## Tests
1. All functionality must have tests
2. Only commit when all tests pass.
3. Tests should be built with pyTest
4. When all tests pass, generate a html report in `C:\Repos\ChemScripts\Reports` before committing with `pytest --html=reports/pytestReport.html --self-contained-html`
5. You may need to use `python -m pytest` to use pytest.