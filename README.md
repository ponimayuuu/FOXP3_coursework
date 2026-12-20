# FOXP3 p.(Ala384Thr): data, code and manuscript

Supporting repository for the manuscript

> **A FOXP3 forkhead variant at the phosphate backbone and its mild, tissue-restricted phenotype**
> Evgenii Goncharov, ITMO University.
> ITMO Structural Bioinformatics Reports (ISBR), Volume 1, Issue 1, 2026. Research Article.

The paper asks why *FOXP3* `NM_014009.4:c.1150G>A p.(Ala384Thr)`, which AlphaMissense scores
0.9921, is reported in patients with a mild, skin-dominated presentation of IPEX rather than with
the classic severe one. Everything needed to repeat the analysis is in this repository.

## Main result, and where to check it

In the crystal structure **7TDX** the CB atom of Ala384 is **4.62 Å** from atom OP2 of a thymidine
in the DNA backbone, and Ala384 is **not** among the 15 chain A residues with any atom within 4 Å
of DNA, while its neighbours Asn383, Arg386, His387 and Ser390 are. The AlphaFold 3 model of the
same complex gives 4.52 Å for the same measurement.

```bash
pip install -r requirements.txt
python3 -I scripts/dist_7tdx_A384.py data/structures/7tdx.cif
```

The output of that command, as run on 20 December 2026, is stored in
`data/computed_7TDX_2026-12-20.json`.

## Layout

```
manuscript/      main.tex, the figures it includes, and the submitted PDF
scripts/         analysis and figure code
data/            inputs: structures, models, database snapshot, variant and phenotype tables
results/         JSON outputs and run logs of the homework analyses
```

### scripts/

| file | what it does |
|---|---|
| `dist_7tdx_A384.py` | distances from Ala384 to DNA in 7TDX, and the residues within 4 Å of DNA (Biopython) |
| `fig_A384_DNA.pml` | Figure 1: the forkhead domain on DNA with helix H3 and Ala384 (PyMOL) |
| `fig_A384_DNA_v2.pml` | the same figure with wider framing, offset labels and the distance drawn |
| `fig3_expression.py` | Figure 3: GTEx tissues and HPA blood cell types, from the database snapshot |
| `hw3_variant_FOXP3.py` | transcript, NMD boundary and PVS1 reasoning (homework 3) |
| `hw4_confidence.py` | pLDDT bands, per-domain confidence and PAE of the monomer model (homework 4) |
| `hw5_complex.py` | confidence metrics and contact map of the AlphaFold 3 complex (homework 5) |
| `hw6_pvp.py` | subdomain partition from PAE and the position-variant-phenotype map (homework 6) |
| `sbtools.py` | helper functions shared by the homework scripts |

Figure 2 of the paper is `manuscript/figures/fig2_pvp_map.png`, produced by `hw6_pvp.py`.

### data/

| path | contents | source and date |
|---|---|---|
| `structures/7tdx.cif` | FOXP3 head-to-head dimer on DNA, X-ray, 3.1 Å | RCSB PDB, `https://files.rcsb.org/download/7TDX.cif`, 20 Dec 2026 |
| `computed_7TDX_2026-12-20.json` | output of `dist_7tdx_A384.py` | computed 20 Dec 2026 |
| `database_snapshot_2026-12-20.json` | every database value quoted in the paper, with release and access date | VEP 116, ClinVar, gnomAD r4.1, HPA v26.0, GTEx v8, HPO 2026-09-01 |
| `alphafold_db/` | AF-Q9BZS1-F1 v6 model, pLDDT, PAE and the AlphaMissense substitution table | AlphaFold DB API, 10 Oct 2026 |
| `alphafold3_complex/` | job request, the five output models and their confidences, templates | AlphaFold Server, seed 418268922, five samples, templates on |
| `variants/` | admitted variants and their coded phenotypes | ClinVar 30 Oct 2026; Consonni et al. 2021, accessed 27 Oct 2026 |

The AlphaFold 3 multiple sequence alignments (`msas/`, 32 MB) are **not** included; the server
regenerates them from the job request in `alphafold3_complex/`. Everything the analysis reads is
here.

## Software versions

Python 3, Biopython 1.89, matplotlib 3.10, PyMOL 3.1.0 Open-Source, pdfLaTeX for the manuscript.
Predictors and databases are versioned in `data/database_snapshot_2026-12-20.json`; the paper
quotes the same values.

## Reproducing the figures

```bash
# Figure 1 (PyMOL; paths inside the script are relative to scripts/)
cd scripts && pymol -cq fig_A384_DNA_v2.pml

# Figure 3
cd scripts && python3 fig3_expression.py
```

`fig_A384_DNA*.pml` load the AlphaFold 3 model from the homework folder of the original working
tree; inside this repository the same file is
`data/alphafold3_complex/fold_foxp3_fkhsite_dna_model_0.cif`, so adjust the `load` line if you run
them from a clone.

## Provenance of third-party data

Coordinates in `data/structures/` are from the Protein Data Bank and `data/alphafold_db/` from the
AlphaFold Protein Structure Database (CC-BY-4.0); the AlphaFold Server outputs in
`data/alphafold3_complex/` are redistributed under the terms in that folder's `terms_of_use.md`.
Variant and phenotype values are taken from the published sources cited in the manuscript. How the
manuscript itself was prepared is stated in its own declarations, at the end of
`manuscript/main.tex`.
