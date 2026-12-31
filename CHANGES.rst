..
  This file is updated by setup.py. Do not edit.

Revisions
=========

2027.1.1

- Run web application in http.server instead of Flask or CGI (breaking).
- Fix web application error handling and Reset button URL escaping.
- Improve docstrings.

2026.10.22

- Fix initializing Model from Model instance.
- Fix maxlen not enforced for Sequence instances in CurvedDNA.
- Fix comments in sequence files discarded.
- Fix main function ignoring argv argument.
- Fix command line returning exit code 0 on failure.
- Replace optparse with argparse.
- Add maxlen command line option.
- Add DNACURVE_MAXLEN environment variable to web application.

2026.8.15

- Add HTML application based on Pyodide.

2026.6.9

- Fix code review issues.
- Use HTML Living Standard in web application.
- Drop support for Python 3.11, support Python 3.15.

2026.1.8

- Improve code quality.

2025.12.12

- Remove unused overlapping_chunks function.
- Drop support for Python 3.10, support Python 3.14.

2025.5.8

- Remove deprecated save functions (breaking).
- Remove doctest command line option.

2025.1.1

- Improve type hints.
- Drop support for Python 3.9, support Python 3.13.

2024.5.24

- Fix docstring examples not correctly rendered on GitHub.

2024.5.10

- Fix mypy errors.

2023.8.30

- Fix linting issues.
- Add py.typed marker.

2023.4.30

- Improve type hints.
- Drop support for Python 3.8 and numpy < 1.21 (NEP29).

2022.10.4

- Rename dnacurve_web.py to web.py (breaking).
- Deprecate save functions (use write functions).
- Add options to specify URL of web application and not opening web browser.
- Run web application using Flask if installed.
- Convert to Google style docstrings.
- Add type hints.
- Drop support for Python 3.7 and numpy < 1.19 (NEP29).

2021.6.29

- Improve export to PDB.

2021.6.18

- Drop support for Python 3.6 (NEP 29).
- Fix dnacurve_web.py failure on WSL2.

2021.3.6

- Update copyright and formatting.

2020.1.1

- Drop support for Python 2.7 and 3.5.
- Update copyright.

2018.8.15

- Move modules into dnacurve package.

2018.5.29

- Add option to start web interface from console.
- Use matplotlib OOP interface.

2018.5.25

- Add functions to return PDB and CSV results as string.

2018.2.6

- Style and doctest fixes.

2014.6.16

- DNAse I Consensus model.

2013.11.21

- Overlapping chunks iterator.

2013.11.17

- Limit maximum sequence length to 510 nucleotides.
- Read simple FASTA sequence files.
- Save positive coordinates to PDB files.
- Fix sequence display for matplotlib 1.3.

2005.x.x

- Initial release.
