# HADDOCK3 Docking Pipeline

This repository contains a Bash workflow developed to simplify routine protein-protein docking calculations with HADDOCK3.

The script handles structure retrieval, restraint generation, docking setup, execution, and post-processing of CAPRI evaluation results from a single command-line interface.

The project was originally developed for docking studies involving metalloproteins and systems where experimental restraints are available, but it can be used for general HADDOCK3 workflows as well.


# Main Capabilities

- Retrieval of structures directly from the RCSB Protein Data Bank.
- Homodimer and heterodimer docking workflows.
- Interactive generation of AIR restraint files.
- Automatic detection of metal-coordination restraints.
- Generation of HADDOCK3 configuration files.
- Automated analysis of CAPRI evaluation results.
- Consensus-based ranking of docking models.

# Workflow

A typical run consists of:

1. Downloading or preparing input structures.
2. Defining AIR restraints.
3. Generating the HADDOCK3 configuration.
4. Running docking calculations.
5. Parsing CAPRI evaluation results.
6. Ranking models according to structural and energetic criteria.
7. Reporting the best candidate solutions.

# Model Ranking Strategy

The default HADDOCK score is often useful for identifying energetically favorable structures, but it does not always correlate with interface quality.

For this reason, the ranking procedure combines CAPRI-related descriptors (DockQ, Fnat and i-RMSD) together with energetic terms reported by HADDOCK. The goal is not to replace the HADDOCK score but to prioritize models that simultaneously satisfy structural and energetic criteria.

The resulting ranking should therefore be interpreted as a complementary assessment rather than a substitute for manual inspection.

# Convergence Assessment

The script reports the distribution of High-, Medium-, Acceptable- and Incorrect-quality models according to CAPRI criteria. This information can be used to estimate whether multiple docking solutions converge toward a similar binding mode.

