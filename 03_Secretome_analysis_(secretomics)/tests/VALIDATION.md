# Validation of this repository package

- Bash syntax checks passed for every shell script.
- Python AST parsing passed for every Python script.
- Offline regression tests for SignalP descriptive-header/tab parsing and NetGPI negative/positive classification, duplicate predictions and length checks passed.
- The Biopython-dependent FASTA cleaning/extraction regression test was skipped because Biopython was not installed in the packaging environment.
- The licensed predictors, production data, browser and live NetGPI jobs were not executed in the packaging environment. The historical one-protein tests, 20-protein DeepTMHMM comparison, and reported 29-isolate results are documented in the README.
