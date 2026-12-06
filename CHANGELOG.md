# Changelog

## November 2026: corrected version (v2)

This release replaces earlier material in the repository. The changes below were made after the structure files and
analysis were re-checked.

### Removed (invalid)
- `Complex_Unlocked.pdb` and all PRODIGY outputs derived from it (contact counts of 177, DeltaG of -20.3 kcal/mol, Kd of 1.4 fM).
  The file did not contain CAR D1: it held an Ad12 knob and an Ad5 knob monomer that overlapped each other, so the numbers
  described a knob-knob interface with steric overlap, not CAR binding. These values must not be used.

### Corrected
- Construct numbering: the AlphaFold3 model covers UniProt P11818 residues **381-581** (201 residues) plus the 12-residue
  extension GGGGS-PLGLAG-C. Earlier text said 387-581.
- AlphaFold3 confidence: the knob core has a mean pLDDT of 92.2; the 12-residue extension has very low confidence
  (pLDDT 17-73). Earlier text gave 65-75 for the linker and motif.
- Kinetic parameters: replaced assumed constants (kcat 15.2 s-1, Km 4.2 uM) with values chosen to match manufacturer-reported
  catalytic efficiencies for MMP-2/9 on a PLGL peptide (kcat/Km 6.5e5 M-1 s-1; Km 30 uM; kcat 19.5 s-1). Enzyme levels are
  scenario assumptions, not measurements.
- Circulation half-life: 2 min (previously 3 min); less than 2 min is reported for intravenous Ad5 in mice.
- Project description: Lock 1 is a PEG shield attached through an MMP-2/9-cleavable linker. The terminal cysteine of
  GGGGS-PLGLAG-C is the intended PEG attachment site. PEG itself is not modelled.

### Added
- `scripts/peg_reach_analysis.py`: places the Ad5 knob trimer on the CAR D1 complex (template PDB 1KAC, Ad12) and estimates
  whether PEG attached at the terminal cysteine could reach the CAR-binding footprint.
- Corrected model complexes in `structures/complexes/`.
- Portable versions of `fig2_kinetics.py` and `fig4_pkpd_improved.py` (they save into `figures/`).
- `results/structure_analysis_results.json` with the numbers used in the report.
