# Smart Oncolytic Viruses: a protease-cleavable PEG shield for oncolytic adenovirus 5 (Lock 1)

**Status:** computational design and feasibility study. There is no experimental validation and nothing here has been peer reviewed.
A non-peer-reviewed technical report is available on Zenodo: https://doi.org/10.5281/zenodo.24585259
Locks 2 and 3 (below) are design concepts and have **not** been modelled.

## Idea
Systemic use of oncolytic adenovirus 5 (Ad5) is limited by neutralizing antibodies, liver uptake mediated by Factor X binding
to hexon, and entry into normal cells. The project proposes a three-lock safety concept for KRAS-driven tumours:

| Lock | Concept | Status in this repository |
|---|---|---|
| 1 | A PEG shield attached to the capsid through an MMP-2/9-cleavable linker (GGGGS-PLGLAG-C; the terminal cysteine is the intended attachment site for maleimide-PEG). The shield is meant to be shed in MMP-rich tumour stroma. | Analysed in silico (this repository). PEG itself is not modelled. |
| 2 | A G-quadruplex in the 5' UTR of the E1A transcript to suppress translation in normal cells. The KRAS-linked trigger that would relieve it is not yet defined. | Design concept only |
| 3 | A destabilising element on the E1A transcript (for example microRNA target sites) to degrade it in normal cells. | Design concept only |

Ad5 has a DNA genome, so Locks 2 and 3 act on viral mRNA, not on the genome.

## What was analysed (Lock 1), under stated assumptions
1. **Structure model.** AlphaFold 3 trimer of the Ad5 fiber knob, UniProt P11818 residues 381-581 plus the 12-residue extension
   (3 chains, 213 residues each). ipTM 0.87. The knob core has a mean pLDDT of 92.2; the extension has very low confidence
   (pLDDT 17-73), so its conformations are not reliable.
2. **Placement on the CAR D1 complex.** The model was aligned onto the Ad12 knob of PDB 1KAC (143 core C-alpha pairs, RMSD 0.98 A).
   The 20-residue CAR footprint includes Ser408, Pro409, Tyr477 and Leu485. The template is Ad12, so this shows geometric
   compatibility only, not an Ad5 binding affinity.
3. **PEG reach.** Free-chain coil radii (Flory scaling, a = 0.35 nm) are 3.5, 6.0 and 13.8 nm for 2, 5 and 20 kDa PEG. From the
   modelled cysteine position, the coil of a 2 kDa PEG reaches 0 of the 20 footprint residues, 5 kDa reaches 19, and 20 kDa reaches all 20.
4. **Cleavage kinetics.** Mass-action model with kcat/Km = 6.5e5 M-1 s-1. At an assumed 50 nM active MMP-2/9 (tumour) 97.9% of the
   linker is cleaved at 2 min (half-life 22 s); at an assumed 0.42 nM (healthy baseline) 3.1% (half-life 43 min). The tumour-minus-healthy
   gap peaks at about 95 percentage points near 2.5 min.
5. **Systemic leakage.** Coupling cleavage to first-order clearance (half-life 2 min) predicts 4.4% of an intravenous dose reaching the
   liver with its shield already shed (2.8-4.7% across kcat/Km of 4.0-6.9e5), staying below 5% if circulating active MMP-2/9 is below
   about 0.48 nM.

## Repository layout
```
scripts/
  peg_reach_analysis.py      structure placement, contacts, PEG reach, pLDDT and accessibility
  fig2_kinetics.py           cleavage kinetics and sensitivity (Figure 3 of the report)
  fig4_pkpd_improved.py      clearance versus cleavage (Figure 4 of the report)
structures/
  alphafold3/                AlphaFold 3 model (.cif) and summary confidences (.json)
  reference/                 1KAC_Ad12_knob_CARD1.pdb (Ad12 knob + CAR D1, derived from PDB 1KAC; not Ad5)
  complexes/                 Ad5 trimer placed on CAR D1: core only, uncleaved extension, residual GGGGS-PLG
figures/                     figures used in the report (400 and 600 dpi)
results/                     structure_analysis_results.json, run log, reach figure
legacy_simulations/          earlier exploratory code, kept for history only
```

## How to run
Python 3.10 or later. Run all commands from the repository root.
```
pip install -r requirements.txt
python scripts/peg_reach_analysis.py     # writes structures/complexes/ and results/
python scripts/fig2_kinetics.py          # writes figures/Figure2_kinetics_*.png
python scripts/fig4_pkpd_improved.py     # writes figures/Figure4_pkpd_*.png (takes about a minute)
```
The structure script can also take paths: `python scripts/peg_reach_analysis.py <model.cif> <reference.pdb> <output_dir>`.

## Key assumptions and limitations
- The extension conformations are low confidence, and the model is static and contains no PEG.
- The PEG reach estimate uses a free-chain scaling law, not simulation.
- kcat/Km values are manufacturer-reported for free fluorogenic peptides (Enzo BML-P276; Merck 444212). A peptide on a PEGylated capsid
  may be cleaved more slowly.
- The enzyme concentrations (50 nM tumour, 0.42 nM blood) are scenario assumptions, not measurements.
- Clearance of intact and shed vector is assumed equal; the 2-minute half-life comes from mouse data.
- Fiber-only PEG cannot hide the whole capsid: hexon (antibody and Factor X target) would also need a shield.
- Molecular dynamics and experiments (cleavage assay, infectivity assay) are still needed.

## Corrections
Earlier versions of this repository contained a PRODIGY analysis and a `Complex_Unlocked.pdb` that were invalid. See `CHANGELOG.md`.

## Sources
UniProt P11818; PDB 1KAC (Bewley et al., Science 1999); AlphaFold 3 (Abramson et al., Nature 2024).
Structure files derived from PDB 1KAC and AlphaFold 3 outputs are subject to their own terms of use.

## AI assistance
The scripts and text were drafted with AI assistance (Claude, Gemini). The author ran the outputs, checked them and is responsible
for the content.

## License and citation
Code: MIT License (see `LICENSE`).

Please cite the technical report (not peer reviewed): Jadhav SS. A Protease-Cleavable PEG Shield for Oncolytic Adenovirus 5 (Lock 1 of a Three-Lock Safety Concept): In Silico Design and Feasibility Analysis. Zenodo, 2026. https://doi.org/10.5281/zenodo.24585259
