# SerPocket – Serine Protease Pocket Comparison

How similar is the inhibitor-binding pocket of **MASP-2** to the pockets of nine other serine proteases?
This repository answers that question with a reproducible five-step pipeline: it picks one crystal structure per
protease, prepares the structures, defines the MASP-2 pocket from its inhibitor complex, aligns every other pocket
onto it, and scores and plots the result.

Compared proteases: MASP-1, C1s, Factor Xa, Thrombin, Chymotrypsin, Factor XIa, Factor XIIa, Complement Factor B
(Bb) and Complement Factor D (negative control). Reference: MASP-2.

Nothing that can be downloaded or recomputed is stored in this repository. Running the five steps recreates every
structure, table and figure.

## Contents

1. [Overview](#overview)
2. [Installation](#installation)
3. [Running the pipeline](#running-the-pipeline)
4. [Step 1 – Define the proteins and select the structures](#step-1--define-the-proteins-and-select-the-structures)
5. [Step 2 – Protein preparation](#step-2--protein-preparation)
6. [Step 3 – MASP-2 pocket definition](#step-3--masp-2-pocket-definition)
7. [Step 4 – Pocket alignment](#step-4--pocket-alignment)
8. [Step 5 – Score and figures](#step-5--score-and-figures)
9. [Expected results](#expected-results)
10. [Repository layout](#repository-layout)
11. [Troubleshooting](#troubleshooting)

## Overview

```
 config/targets.yaml  (10 proteases, reference = MASP-2)
        │
 Step 1 │ scripts/01_select_structures.sh   internet, no Schrödinger
        ▼   search the PDB, score every candidate structure, keep the approved one per protease
 data/selected/<TARGET>/<PDB>.cif
        │
 Step 2 │ scripts/02_prepare_proteins.sh    Schrödinger
        ▼   clean, protonate (pH 7.4), complete and minimise each complex (OPLS4); validate twice
 data/prepared/<TARGET>/run1/
        │
 Step 3 │ scripts/03_define_pocket.sh       Schrödinger
        ▼   MASP-2/inhibitor interactions → 19 reference pocket residues
 data/pockets/MASP2/pocket_reference.yaml
        │
 Step 4 │ scripts/04_align_pockets.sh       Schrödinger
        ▼   map each reference residue to its partner in every other protease; pocket-only superposition
 data/alignments/<TARGET>/
        │
 Step 5 │ scripts/05_plot_results.sh        mkdssp, no Schrödinger
        ▼   pocket similarity score, its stability, secondary structure
 reports/figures/  pocket_partners · ranking_stability · secondary_structure_tracks
```

Every step reads only the outputs of the steps before it and the files in `config/`. The steps are separate
commands, so you can stop after any step and look at its outputs.

## Installation

### 1. Python environment

Requirements: Linux, [conda](https://docs.conda.io/) (or mamba), git.

```bash
git clone https://github.com/Kaufmann-Dominik/SerPocket.git
cd SerPocket
conda env create -f environment.yml      # Python 3.12 + numpy, gemmi, rdkit, biopython, mkdssp, ...
conda activate protease-pockets
pip install -e .[dev]                    # installs the command `protease-pockets`
```

Activate the environment (`conda activate protease-pockets`) in every new terminal before running a step.

### 2. Schrödinger (steps 2–4)

Steps 2, 3 and 4 need a licensed **Schrödinger Suite**. The pipeline was run with release 2026-3. The Schrödinger
Python is never imported into the conda environment: the pipeline calls `$SCHRODINGER/run` and
`$SCHRODINGER/utilities/prepwizard` as subprocesses.

- Point `$SCHRODINGER` to the installation, e.g. `export SCHRODINGER=/opt/schrodinger2026-3`. Without it the
  pipeline searches `/opt/schrodinger*` and prefers release 2026-3 (`config/environment.yaml`).
- Licence features used (checked automatically, see below):

  | Feature | Used for |
  |---|---|
  | `MMLIBS` | Schrödinger Python API: structure handling, interaction analysis, ska structure alignment |
  | `MAESTRO_MAIN` | Protein Preparation Workflow (`prepwizard`) |
  | `PSP_PLOP` | Prime: building missing side chains and loops |
  | `EPIK_MAIN` | Epik: ligand protonation and tautomer states |
  | `IMPACT_MAIN` | restrained minimisation |
  | `FFLD_OPLS_MAIN` | OPLS4 force field |
  | `MMOD_MACROMODEL` | `bmin` single-point energy in the output check of step 2 |

- Every Schrödinger subprocess gets `GLIBC_TUNABLES=glibc.rtld.execstack=2`. Schrödinger 2026-3 on recent Ubuntu
  (glibc ≥ 2.41) fails without it (`libxtb.so.6: cannot enable executable stack`). Older systems ignore the
  variable. Nothing in your Schrödinger installation is changed.

### 3. Check the installation

```bash
protease-pockets env-report     # Python, Schrödinger, licences, mkdssp, network → reports/environment/
pytest                          # offline unit tests (about 2 s)
```

At the end, `reports/environment/environment_report.md` lists everything that is missing. Before you start, the
list should read `none`.

## Running the pipeline

```bash
conda activate protease-pockets
scripts/01_select_structures.sh   # step 1   ~30-60 min the first time (web queries)
scripts/02_prepare_proteins.sh    # step 2   ~30-60 min (20 preparations)
scripts/03_define_pocket.sh       # step 3   a few minutes
scripts/04_align_pockets.sh       # step 4   a few minutes
scripts/05_plot_results.sh        # step 5   ~15 s
```

The figures are then in `reports/figures/`. Each script is a few lines long and its header lists its inputs and
outputs.

General behaviour:

- **Resumable.** Each sub-step writes a manifest to `data/metadata/steps/` with the hashes of its inputs, its
  configuration and the package code. A sub-step whose inputs, configuration and code are unchanged is skipped.
  If a script is interrupted, run it again.
- **Global options** go before the command and are passed through by every script:
  `--force` (recompute even if up to date), `--dry-run` (print the Schrödinger commands instead of running them),
  `--offline` (step 1 only: replay the cached web responses in `data/metadata/api_cache/`; works only after one
  online run).
  Example: `scripts/02_prepare_proteins.sh --dry-run`.
- **Logs:** one file per command in `logs/`.
- **All commands:** `protease-pockets --help`. The scripts call `run`, `validate-selection`, `prepare`,
  `validate-prep`, `prep-summary`, `pocket`, `align`, `secstruct` and `score`.

---

## Step 1 – Define the proteins and select the structures

```bash
scripts/01_select_structures.sh
```

= `protease-pockets run --stage 1` (targets → search → fetch → annotate → evidence → rank → report), then
`protease-pockets validate-selection`.

### What you define

[`config/targets.yaml`](config/targets.yaml) holds the proteins and nothing else: a short id, the UniProt accession
of the intended isoform and the species. `reference_target: MASP2` sets the reference. Steps 3–5 abort if their
configuration names a different reference.

| id | Protein | UniProt | Note |
|---|---|---|---|
| MASP2 | MASP-2 | O00187 | **reference** |
| MASP1 | MASP-1 | P48740 | MASP-3 (isoform P48740-2, same gene) is excluded by sequence |
| C1S | C1s | P09871 | |
| FXA | Factor Xa | P00742 | |
| THROMBIN | Thrombin | P00734 | |
| CHYMOTRYPSIN | Chymotrypsin | P17538, Q6GPI1, Q99895, P00766 (bovine) | human CTRB1/CTRB2 have no PDB entry; each accession is ranked separately and the reviewer chooses |
| FXIA | Factor XIa | P03951 | |
| FXIIA | Factor XIIa | P00748 | |
| CFB | Complement Factor B (Bb) | P00751 | activation judged by the absent Ba segment (Bb has no Ile16–Asp194 salt bridge) |
| CFD | Complement Factor D | P00746 | **negative control**; self-inhibited resting state, always flagged |

All residue numbers (mature chain start, Peptidase S1 domain, catalytic triad His/Asp/Ser, disulfides) are read from
UniProt at run time (`protease-pockets targets` → `data/metadata/targets_resolved.json`). None are typed into the
configuration.

All rules, thresholds and weights of the score below are in [`config/selection.yaml`](config/selection.yaml). The
code is in `src/protease_pockets/structure_selection.py`, `structure_validation.py`, `annotate.py`,
`affinity_search.py` and `drug_classification.py`.

### How a structure is selected

**1. Search** (`search`). The RCSB PDB is searched for every entry whose polymer maps to the accession (X-ray or
cryo-EM), and the metadata of all hits is fetched.

**2. Pre-screen, Tier A** (`fetch`, metadata only). An entry is dropped if

- no polymer maps to the accession, or the construct covers < 50 % of the Peptidase S1 domain,
- the resolution is missing or worse than 3.0 Å (X-ray) / 3.5 Å (cryo-EM),
- it contains no candidate binder (only additives/ions from the list in `selection.yaml`, and no protein partner).

The remaining entries are ordered by a pre-score. It only decides which entries are analysed in detail and is
never used for the selection itself:

```
prescore = 0.35·res + 0.10·rfree + 0.20·kind + 0.20·drug + 0.15·aff
  res   = resolution anchor score (below), rfree = Rfree anchor score (0.5 if unknown)
  kind  = 1 if a ligand has > 15 heavy atoms, 0.5 if the only binder is a protein chain, else 0
  drug  = 1 if a ligand has ChEMBL max_phase ≥ 1 or is DrugBank approved/investigational
  aff   = 1 if RCSB lists a binding affinity for a ligand of the entry
```

**3. Tier B** (`fetch`). Per accession, the 15 best entries with a small molecule and the 5 best entries whose only
binder is a protein chain are downloaded (mmCIF + wwPDB validation report, SHA-256 checksummed). Entries whose
ligand is in clinical development or approved (ChEMBL max_phase ≥ 1, DrugBank approved/investigational) or has an
RCSB affinity are downloaded as well, whatever their pre-score.

**4. Structure analysis** (`annotate`), on the coordinates:

- *Catalytic unit*: the chain that carries the catalytic Ser, plus the chains of the same protein within 15 Å of its
  Ser OG.
- *Identity*: identity of the catalytic domain to the intended isoform, coverage of the Peptidase S1 domain, and
  whether the sequence is closer to an excluded isoform.
- *Catalytic triad*: present, not mutated, geometry His NE2–Ser OG ≤ 4.0 Å and His ND1–Asp OD ≤ 3.6 Å.
- *Activation*: **zymogen** if the precursor residue is peptide-bonded to the mature N-terminus (C–N ≤ 2.0 Å), or if
  the precursor segment is in the construct and the Ile16–Asp194 salt bridge (≤ 4.0 Å) is missing. **Active** if
  the salt bridge is present. Otherwise **uncertain**.
- *Primary binder*: a ligand with a heavy atom ≤ 5.0 Å from the catalytic Ser OG or His NE2, or a foreign protein
  chain ≤ 4.0 Å from Ser OG. With several candidates, the order is small molecule > covalent small molecule >
  peptide > fragment, then by density fit (RSCC), completeness and size. A ligand counts as **covalent** if the
  mmCIF records a covalent link to the protein (or, without such a record, if an atom is < 2.0 Å from a protein
  atom). It counts as **fragment-like** if it has ≤ 15 heavy atoms or the entry is from a fragment screen.
- *Pocket*: all protein residues within 6.0 Å of the binder (for a peptide inhibitor: its residues within 8 Å of
  Ser OG).

**5. Evidence** (`evidence`, web queries). For each binder:

- *Affinity class*, the best available record:

  | Class | Meaning | Score |
  |---|---|---|
  | `direct_ki_kd` | Ki or Kd measured for this exact compound on this protein | 1.0 |
  | `direct_ic50` / `direct_kinetic` | IC50, or kinact/Ki for covalent inhibitors | 0.8 |
  | `qualified` | value with a caveat (stereo/connectivity match only, BindingDB, other species) | 0.5 |
  | `uncertain` / `missing` | no usable value | 0 |

  Sources: RCSB (direct unless the sequence identity is < 95 %), ChEMBL (direct only for an exact or
  protonation-state InChIKey match on the right target), BindingDB (always qualified), and literature values in
  [`config/curation/affinity_evidence.yaml`](config/curation/affinity_evidence.yaml) with DOI and quote (Ki of the
  MASP-1 inhibitor SFMI-1 and of the C1s ligand SQT). IC50 is never converted to Ki.
- *Drug status*: **approved** = ChEMBL max_phase 4 *and* an FDA (Drugs@FDA) or verified EMA record;
  **clinical** = max_phase 0.5–3, or 4 without a regulatory record; **preclinical** = verified curated record
  ([`config/curation/drug_status_evidence.yaml`](config/curation/drug_status_evidence.yaml));
  **experimental** = documented activity; otherwise **other**. The status counts only if the compound has
  documented activity (or a ChEMBL mechanism) on this protease.

**6. Hard eligibility** (`rank`). An entry is excluded, before any scoring, if

- the catalytic-domain identity is < 0.95, the S1-domain coverage is < 0.80, or the sequence is closer to an excluded
  isoform,
- the triad is mutated or incompletely modelled,
- it is a zymogen,
- the resolution is above 3.0 Å (X-ray) / 3.5 Å (cryo-EM),
- there is no binder in the active site,
- the binder is fragment-like and either comes from a fragment screen or has neither an affinity nor a drug status.

The following are flagged but do not exclude: triad geometry outside the limits, uncertain activation, resolution
> 2.5 Å, cryo-EM ligand Q-score < 0.5. Justified exceptions can be written to
[`config/curation/ligand_overrides.yaml`](config/curation/ligand_overrides.yaml) (currently none).

**7. Score** (`rank`), eligible entries only. Five sub-scores, each in [0, 1]. "Anchor" means piecewise linear
between the given points and constant outside them:

| Sub-score | Weight | Formula |
|---|---|---|
| **Pocket quality** | 0.30 | `0.35·completeness + 0.20·rsrz + 0.15·mutations + 0.10·altlocs + 0.10·rfree + 0.10·clashscore` |
| **Ligand** | 0.20 | `f · (0.45·rscc + 0.30·completeness + 0.25·occupancy)` |
| **Affinity** | 0.20 | score of the affinity class (table above) |
| **Drug status** | 0.15 | approved 1.0 · clinical 0.7 · preclinical 0.4 · experimental 0.2 · other 0 |
| **Resolution** | 0.15 | anchor (1.2 Å → 1.0, 2.0 Å → 0.75, 2.5 Å → 0.5, 3.0 Å → 0) |

Components (pocket = residues within 6 Å of the binder):

- `completeness` = fraction of pocket residues with complete side chains, minus 0.1 for every unmodelled segment
  whose flanking residues lie within 10 Å of the binder (not below 0)
- `rsrz` = 1 − fraction of pocket residues with RSRZ > 2 (wwPDB validation report)
- `mutations` = 1 − 0.5 × number of engineered mutations in the pocket (not below 0)
- `altlocs` = 1 − fraction of pocket residues with alternative conformations
- `rfree` = anchor (0.18 → 1, 0.25 → 0.6, 0.30 → 0); `clashscore` = anchor (2 → 1, 10 → 0.5, 20 → 0)
- `rscc` = anchor of the ligand's real-space correlation (0.80 → 0, 0.95 → 1); `completeness` = modelled /
  expected heavy atoms; `occupancy` = anchor of the mean occupancy (0.5 → 0, 1.0 → 1)
- `f` = binding-class factor: small molecule 1.0, **covalent small molecule 0.7**. For a **peptide/protein
  inhibitor**, the ligand sub-score is 0.5 flat (no RSCC/completeness/occupancy).

A missing input scores 0 and is listed in the report.

```
Total = 0.30·pocket + 0.20·ligand + 0.20·affinity + 0.15·drug + 0.15·resolution
```

Ranking: total descending, then better resolution, then PDB id. Each accession is ranked separately.

Worked example, MASP-2 **9D40** (1.76 Å, inhibitor A1A1Z, IC50 4 nM from ChEMBL):
pocket 0.910 · ligand 0.940 · affinity 0.8 · drug 0.2 (experimental) · resolution 0.825
→ 0.30·0.910 + 0.20·0.940 + 0.20·0.8 + 0.15·0.2 + 0.15·0.825 = **0.775**, rank 1 of 6 eligible MASP-2 entries.

**8. Robustness.** The ranking is recomputed with each weight halved and increased by 50 % (renormalised, 10
cases), and for 2,000 weight vectors drawn from a Dirichlet distribution around the weights (concentration 50,
seed 20261027). The report gives how often the top entry stays on top. Below 70 % it is marked *unstable*. The
5 best entries form the shortlist.

**9. Report and human review.** `reports/structure_selection/structure_selection_report.md` (plus CSV tables of all
candidates, sub-scores, affinities and drug status) is the **proposal**. A person decides per protease in
[`config/curation/selection_review.yaml`](config/curation/selection_review.yaml) (`status: approved`,
`approved_pdb_id`). `validate-selection` then copies exactly the approved structures to `data/selected/`. It
refuses if a protease is not approved, or if the approved entry was not analysed or not eligible in this run.

The approved selection (reviewed 2026-10-27):

| Protease | PDB | Chain | Binder | Note |
|---|---|---|---|---|
| MASP-2 | 9D40 | A | A1A1Z | reference |
| MASP-1 | 7ARX | B | SFMI-1 (peptide, chain C) | no small-molecule complex exists; peptide inhibitors accepted |
| C1s | 8TYP | A | SQT | |
| Factor Xa | 2W26 | A | RIV (rivaroxaban) | approved drug preferred over the score winner 3KL6 (letaxaban) |
| Thrombin | 4AX9 | H | N5N | |
| Chymotrypsin | 6CHA | C | PBA (covalent boronic acid) | bovine chymotrypsin A preferred over human CTRC (4H4F) |
| Factor XIa | 7MBO | A | YXG | |
| Factor XIIa | 6X0T | B | UJ7 | |
| Factor B | 6RAV | AAA | JGQ | |
| Factor D | 6FUH | A | E88 | negative control |

Outputs: `data/selected/<TARGET>/<PDB>.cif`, `data/selected/selection_manifest.yaml`, `reports/structure_selection/`.

---

## Step 2 – Protein preparation

```bash
scripts/02_prepare_proteins.sh                       # all ten proteins
TARGETS="MASP2 FXA" scripts/02_prepare_proteins.sh   # only some
```

For every protein: `prepare --label run1`, `prepare --label run2` (the same protocol again), `validate-prep`, and at
the end `prep-summary`. Everything after this step uses **run1**. run2 exists only to prove that the
preparation is reproducible.

The protocol is [`config/preparation/default.yaml`](config/preparation/default.yaml). It contains nothing specific
to one protein: chains, numbering, ligand and missing residues are derived from the mmCIF, UniProt and the selection
manifest. The only per-protein exceptions are in `config/preparation/targets/<TARGET>.yaml`, each with a written
justification:

- **THROMBIN**: chain I (hirugen, a peptide bound to exosite I far from the active site) is removed.
- **CHYMOTRYPSIN**: chain A (the 13-residue A-chain, 21 Å from the ligand) is removed. Its partner Cys122 becomes
  a free thiol.

### What happens to each structure, in this order

1. **Plan** (no structure changes): map every residue to its UniProt number (also across insertion codes), and
   determine the construct, the mature chains, the S1 domain, the catalytic triad, copies of the protease in the
   asymmetric unit, and the primary ligand from the selection manifest.
2. **Check** (report only): resolution, crystallisation pH, engineered mutations, het groups, disulfides,
   unobserved residues, incomplete side chains, alternative conformations, B-factor hot spots, crystal contacts
   < 4.5 Å.
3. **Clean** (Schrödinger Python, `schrodinger/prep_clean.py`):
   1. Keep the approved copy of the protease. Other copies are deleted together with their ligands. Their waters
      and ions are kept only within 3.5 Å of the kept copy. A peptide inhibitor (MASP-1) stays as the ligand chain.
   2. Apply the chain removals of the override file.
   3. **Renumber** every residue to UniProt numbering (insertion codes disappear). Expression tags and linkers
      outside the UniProt sequence are kept but excluded from all later sequence logic.
   4. **Back-mutate** engineered mutations to the UniProt sequence (e.g. Factor XIa Ser500 → Cys).
   5. **Split** the protease into one chain per mature UniProt chain (MASP-2: 363–444 = chain A, 445–686 = chain B).
   6. **Remove het groups**: crystallisation additives (glycerol, PEG, sulfate, …; list in
      `config/preparation/het_groups.yaml`) and glycans. Ions and cofactors are kept only within 12 Å of the ligand.
      The primary ligand and all waters stay. Unknown het groups are kept and flagged.
   7. **Cap** artificial chain ends (the next residue exists in the construct but was not observed) with ACE/NMA.
      Ends within 12 Å of the ligand are left uncapped and reported. Real termini are not capped.
4. **prepwizard – preprocess**:
   `-fillsidechains -fillloops -fasta_file … -addOXT -max_states 1 -epik_pH 7.4 -epik_pHt 0.5 -keepfarwat`.
   Prepwizard assigns bond orders (CCD templates), adds hydrogens and creates disulfide bonds. **Prime** rebuilds
   missing side chains and the missing loops *inside* the observed range (no tails, no linkers). **Epik** sets the
   ligand protonation/tautomer state for pH 7.4 ± 0.5 (one state). All waters are kept.
5. **prepwizard – refine**: `-propka_pH 7.4 -f S-OPLS -rmsd 0.3`. The hydrogen-bond network is optimised
   (ProtAssign, with water orientations; Asn/Gln/His flips). Residue protonation states come from **PROPKA at
   pH 7.4**. Then a **restrained minimisation with OPLS4** (`S-OPLS`) runs until the heavy atoms have moved
   0.3 Å RMSD. The protonation of the catalytic residues is reported, never forced.
6. **Output check** (report only): triad protonation, pKa and geometry, unusual His/Asp/Glu/Lys/Cys states, flipped
   side chains, ligand charge, waters before/after, minimisation RMSD, and a `bmin` OPLS4 single-point energy.
7. **Export** to `data/prepared/<TARGET>/<run>/export/`: receptor and complex as PDB/mmCIF, ligand as SDF/MAE/PDB,
   the deposited ligand pose, and an atom map back to the original mmCIF. For a **covalent ligand** (chymotrypsin
   PBA–Ser195) the bond is kept in the complex and cut only in the separate receptor/ligand files. The receptor side
   is capped with H. A boron atom is left uncapped (boronate B⁻ → boronic acid B⁰).

**The authoritative result** is `data/prepared/<TARGET>/run1/<TARGET>_<PDB>_prepared_run1.maegz`. Only the MAEGZ
keeps bond orders and charges; the PDB/mmCIF exports carry coordinates.

### Validation: 18 pass/fail checks (`validate-prep`)

Each run against the deposited structure (6 checks × 2 runs):
protein heavy-atom RMSD ≤ 0.5 Å · binding-site (residues within 5 Å of the ligand) heavy-atom RMSD ≤ 0.4 Å ·
ligand heavy-atom RMSD ≤ 0.5 Å · ligand identity unchanged (bonds, InChI connectivity and stereo) · disulfides
unchanged · no residue lost.

run1 against run2 (6 checks): protein RMSD ≤ 0.1 Å · ligand RMSD ≤ 0.1 Å · identical binding-site protonation ·
identical disulfides · identical waters · identical ligand incl. tautomer.

If any check fails, the script stops. In the reference run all ten proteins passed 18/18, and run1 and run2 were
identical.

### Quality control (report only)

`reports/protein_preparation/<target>_qc_report.md` grades 15 items as ok / info / expected / manual review. None of
them stops the pipeline: protein identity, chain assignment (identity ≥ 0.95), S1-domain coverage (≥ 0.95), triad
present, triad geometry (His NE2–Ser OG ≤ 4.0 Å; "expected" for Factor D), missing residues within 10 Å of the
site, bond orders/valences, binding-site protonation, steric clashes in the site (heavy atoms; polar N/O/S pairs
≥ 2.4 Å excluded), covalent bonds, ligand geometry (bond Δ ≤ 0.10 Å, angle Δ ≤ 10° vs. deposited), binding-site
waters (≤ 25 % lost), coordinate exports, atom mapping, and export deviations. Reviewed flags are recorded in
[`config/curation/qc_review.yaml`](config/curation/qc_review.yaml) (four "ligand geometry" flags checked in Maestro
and accepted). `reports/protein_preparation/phase3_summary.md` lists them separately from open flags.

Outputs: `data/prepared/<TARGET>/{run1,run2}/` and `reports/protein_preparation/` (protocol, configuration,
validation and QC report per protein, and the summary).

---

## Step 3 – MASP-2 pocket definition

```bash
scripts/03_define_pocket.sh        # = protease-pockets pocket --run run1
```

**Input:** one structure only, the prepared MASP-2 complex 9D40 (run1) with its inhibitor A1A1Z. No other
structures are averaged in. Settings: [`config/pockets/default.yaml`](config/pockets/default.yaml).

### Interactions between MASP-2 and the inhibitor

Computed with the Schrödinger interaction modules (`schrodinger/pocket_interactions.py`):

| Type | Criterion |
|---|---|
| hydrogen bond, aromatic C–H···O/N hydrogen bond, halogen bond | `structutils.interactions.hbond` with its default (Maestro) distance and angle limits |
| salt bridge | `salt_bridge.get_salt_bridges`, ≤ 5.0 Å |
| π–π stacking, cation–π | `structutils.interactions.pi` |
| van der Waals contact | heavy-atom pairs with C = d / (r_vdW,i + r_vdW,j) between 0.89 and 1.3 (Maestro "good contact"), searched within 6 Å |
| hydrophobic contact | a vdW contact in which both atoms match the hydrophobic SMARTS `[#6!$([C,c][O,o])&!$([C,c][N,n]),S&^3,P,Cl,Br,I]` |
| water bridge | two hydrogen bonds through the same water (reported only) |
| unfavourable contact | C < 0.89 and not part of a hydrogen bond (reported only) |

Result for 9D40: 5 hydrogen bonds, 3 aromatic hydrogen bonds, 2 π–π, 38 hydrophobic and 190 vdW contacts, no
salt bridge (the S1 Asp627 is neutral after PROPKA), no water bridge, no unfavourable contact.

### Pockets

Distance = shortest distance between any heavy atom of the residue and any heavy atom of the ligand.

- **Direct pocket**: residues ≤ 4.0 Å → 19 residues.
- **Extended pocket**: residues ≤ 6.0 Å → 29 residues (reported).
- **Reference pocket** (used in steps 4 and 5): residues with **at least one interaction** of the types H-bond,
  aromatic H-bond, halogen bond, salt bridge, π–π, cation–π, hydrophobic or vdW contact, **and** inside the direct
  pocket. Water bridges and unfavourable contacts do not qualify. Because the vdW criterion is broad, the reference
  pocket equals the direct pocket here: 19 residues, 8 of them by vdW contact alone.
- **Sensitivity** (reported, does not change the reference): 3.5 Å → 11 residues, 4.5 Å → 22, 5.0 Å → 25. The 11
  residues of the 3.5 Å pocket are in every variant.
- **Functional pocket** (reported only): literature subsites S1, S2, S3/S4, S1′, oxyanion hole and triad in
  chymotrypsin numbering, kept if inside the extended pocket.

**Chymotrypsin numbering** (labels only): global alignment (BLOSUM62, gap open −11, extend −1) of the MASP-2 S1
domain (445–684) with bovine chymotrypsinogen A (residues 16–243). The run stops unless the anchors map correctly:
His57 → His483, Asp102 → Asp532, Ser195 → Ser633, Asp189 → Asp627.

### The 19 reference residues (UniProt numbering, chain B of 9D40)

| Residue | Chymotrypsin no. | Interactions with the inhibitor | Shortest distance (Å) |
|---|---|---|---|
| His483 | 57 | vdW | 3.39 |
| Phe529 | 99 | π–π, hydrophobic, vdW | 3.53 |
| Tyr602 | – | vdW | 3.40 |
| Tyr607 | 171 | aromatic H-bond, hydrophobic, vdW | 3.51 |
| Pro608 | 172 | hydrophobic, vdW | 3.62 |
| Asp627 | 189 | H-bond, vdW | 2.52 |
| Ser628 | 190 | aromatic H-bond, vdW | 3.19 |
| Cys629 | 191 | vdW | 3.44 |
| Ser633 | 195 | vdW | 3.17 |
| Val653 | 213 | hydrophobic, vdW | 3.87 |
| Ser654 | 214 | H-bond, vdW | 2.96 |
| Trp655 | 215 | π–π, hydrophobic, vdW | 3.49 |
| Gly656 | 216 | vdW | 3.38 |
| Ser657 | 217 | H-bond, aromatic H-bond, vdW | 2.72 |
| Asn659 | 219 | vdW | 3.82 |
| Cys660 | 220 | hydrophobic, vdW | 3.69 |
| Gln665 | 225 | H-bond, vdW | 2.93 |
| Tyr666 | – | vdW | 3.78 |
| Gly667 | 226 | vdW | 3.57 |

Outputs in `data/pockets/MASP2/`: `pocket_reference.yaml` (the list above, input of steps 4–5),
`pocket_residues.csv`, `pocket_atoms.csv`, `interactions.json` (every interaction with its atoms and geometry),
`key_interactions.csv`, `interaction_fingerprint.csv`, `pocket_structure.{cif,pdb}`. Report:
`reports/pockets/MASP2/masp2_pocket_report.md`.

---

## Step 4 – Pocket alignment

```bash
scripts/04_align_pockets.sh        # = protease-pockets align --run run1
```

For each of the nine other proteases, the pipeline finds the residue that sits where each of the 19 MASP-2
reference residues sits. Settings: [`config/alignment/default.yaml`](config/alignment/default.yaml); code:
`src/protease_pockets/align/`.

1. **Seed superposition.** Schrödinger *ska* (`structalign`, as in Maestro's Protein Structure Alignment)
   superimposes the whole serine-protease domain of the protease onto the MASP-2 domain. The rotation and
   translation are recovered by a Kabsch fit of the coordinates before/after ska (residual ≤ 0.01 Å). The seed is
   used **only to find the residue pairs**, never for the final superposition.
2. **Correspondence.** After the seed, each of the 19 MASP-2 Cα atoms is paired 1:1 with a Cα atom of the other
   protease by a minimum-total-distance assignment (Hungarian algorithm). Only pairs ≤ 3.0 Å are allowed. A
   reference residue without a partner within 3.0 Å stays **unmapped** and is never replaced by a neighbour. No
   sequence alignment is used.
3. **Pocket-only superposition.** Kabsch fit on the paired Cα atoms only, with outlier rejection as in PyMOL
   `super`: after each fit, pairs that deviate more than max(2 × RMSD, 1.5 Å) are dropped and the fit is repeated
   (at most 5 cycles, never fewer than 6 pairs). Rejected pairs stay paired and count in every metric.
4. **Metrics** per protease: coverage (mapped / 19), Cα RMSD of the fit and of all mapped pairs, backbone (N, Cα, C,
   O) RMSD, sequence identity and BLOSUM62 over the pairs, and the share of pairs within 1, 2 and 3 Å. Also
   10 × 10 matrices of all protease pairs.
5. **QC**: frame check of the input, and an independence test: the protease is moved by a random rigid motion and
   the fit must give the same result (≤ 10⁻⁶).

Outputs in `data/alignments/`: per protease `<TARGET>/correspondence.csv` (pair, Cα distance, fit status,
BLOSUM62), `alignment.json` (transform, history, metrics), the protease in the MASP-2 frame
(`<TARGET>_<PDB>_in_MASP2_frame.{cif,pdb,maegz}`); overall `alignment_metrics.csv`, `correspondence_table.csv` and
the matrices. Report: `reports/comparative_analysis/phase5_alignment_report.md`.

---

## Step 5 – Score and figures

```bash
scripts/05_plot_results.sh         # = protease-pockets secstruct, then protease-pockets score
```

### Pocket similarity score

Settings: [`config/score/default.yaml`](config/score/default.yaml); code: `src/protease_pockets/score/`.

For each of the 19 reference residues *i*, with MASP-2 residue *a* and its partner *b* from step 4:

```
seq_i = clip( (BLOSUM62(a,b) + 4) / (BLOSUM62(a,a) + 4), 0, 1 )      sequence similarity, 1 for identity
geo_i = 1                             if d_i ≤ d0                     d_i = Cα distance after the alignment
      = (3.0 − d_i) / (3.0 − d0)      if d0 < d_i < 3.0 Å
      = 0                             if d_i ≥ 3.0 Å
s_i   = w · seq_i + (1 − w) · geo_i                                   0 if the residue is unmapped
Score = (1/19) · Σ s_i
```

- The BLOSUM62 value is normalised by the self score, so a conserved Trp and a conserved Ser both reach 1. Adding 4
  maps the most negative BLOSUM62 value (−4) to 0.
- Up to **d0**, a deviation counts as noise of structure and alignment and gets full credit. Between d0 and 3.0 Å
  (the pairing cutoff of step 4) the credit falls linearly to 0.
- Unmapped residues score 0 and stay in the mean, so missing coverage is never rewarded.
- All 19 positions count equally. There is no interaction-energy weighting.
- MASP-2 against itself scores 1.

**Defaults:** w = 0.5, d0 = 1.0 Å. **Stability:** the ranking is recomputed for every point of a full grid over
**w ∈ [0, 1]** and **d0 ∈ [0.5, 1.5] Å**, 21 values each (441 settings). The d0 range is deliberately narrow:
76 % of all pairs lie within 1.0 Å and 94 % within 2.5 Å, so a larger d0 would give almost every pair full credit
and remove the geometry information.

### The three figures (`reports/figures/`, PNG 300 dpi + SVG)

**`pocket_partners` – "Pocket residues and their partners".** One row per MASP-2 reference residue (UniProt and
chymotrypsin number, interactions with the inhibitor from step 3, shortest distance to the inhibitor). One column per
protease, ordered by score. A cell shows the partner residue (one-letter code + UniProt number) and its Cα distance
to MASP-2. The colour is the position score s_i at the default setting. Dashed border = outlier of the fit (still
scored). Hatched "–" = no Cα within 3 Å (unmapped, s_i = 0). Numbers: `pocket_partners.csv`.

**`ranking_stability` – "Does the ranking survive the weighting?"** Left: for each protease, the span from its best
to its worst rank over all 441 settings (bar), the median rank (black tick), the rank at the default (dot), the share
of settings at its median rank, and its score range. Right: the share of protease pairs that swap places when one
parameter runs from one end of its range to the other while the other stays at its default. Numbers:
`ranking_stability.csv`, `ranking_sensitivity.csv`.

**`secondary_structure_tracks`.** MASP-2 against each protease over the whole serine-protease domain. Each box is
one residue with its amino acid, coloured by DSSP state (α-helix, β-strand, 3₁₀-helix, PPII, other loop states).
Columns follow a structure-based alignment.

How it is made (`src/protease_pockets/secstruct/`, settings
[`config/secondary_structure/default.yaml`](config/secondary_structure/default.yaml)):

- **DSSP** (mkdssp 4.x) runs on a clean mmCIF of each prepared run1 receptor (heavy atoms only, no ACE/NMA caps,
  standard residue names). For reporting, a three-state column reduces states to H = {H, G, I}, E = {E, B}, and
  coil otherwise.
- **Loops** = every contiguous stretch of the S1 domain whose 8-state DSSP assignment is neither canonical α-helix
  (`H`) nor extended β-strand (`E`) — i.e., `G`, `I`, `B`, `P`, `T`, `S`, and `–` all count as loop states. Classic
  loop names are assigned only from structural
  anchors: **60-loop** holds the triad His, **99-loop** the triad Asp, **170-loop** follows the helix of the
  Cys168–Cys182 disulfide (Cys in a helix, partner in a strand), **186-loop** holds the catalytic Ser, **220-loop**
  holds the partner Cys of the Cys191–Cys220 disulfide. If the anchor lies in a helix or strand, the name stays
  unassigned (C1s has no 60-loop: its His475 is in a helix).
- **Structure-based alignment**: after the global ska superposition of step 4, residues are aligned in sequence
  order by dynamic programming on the Cα distances (TM-score kernel with d0 = 3 Å, gap penalty −0.6, free end
  gaps; `structural_alignment.csv`). Residues of the other protease under a MASP-2 gap or > 3 Å from their partner
  are faded. Triangles mark the 19 pocket positions (for the other protease only where step 4 and this alignment
  agree). Grey vertical lines mark the catalytic triad.

Per-residue DSSP tables: `data/secondary_structure/<TARGET>/dssp_residues.csv` and `loops.csv`.

---

## Expected results

With the structures of the table in step 1 and the default setting (w = 0.5, d0 = 1.0 Å), step 5 gives:

| Rank | Protease | PDB | Score | Unmapped of 19 | Best–worst rank over 441 settings |
|---|---|---|---|---|---|
| 1 | MASP-1 | 7ARX | 0.823 | 2 | 1–4 (rank 1 in 74 %) |
| 2 | C1s | 8TYP | 0.797 | 0 | 2–7 |
| 3 | Factor XIIa | 6X0T | 0.795 | 2 | 1–3 (rank 1 in 15 %) |
| 4 | Thrombin | 4AX9 | 0.786 | 2 | 2–5 |
| 5 | Chymotrypsin | 6CHA | 0.778 | 2 | 1–6 (rank 1 in 11 %) |
| 6 | Factor XIa | 7MBO | 0.754 | 2 | 5–7 |
| 7 | Factor Xa | 2W26 | 0.726 | 3 | 5–8 |
| 8 | Factor B | 6RAV | 0.683 | 2 | 5–8 |
| 9 | Factor D | 6FUH | 0.597 | 4 | 9 in every setting |

What this supports: MASP-1 is the most similar pocket in most settings, and the negative control Factor D is always
last. The places in between depend on w, the balance between sequence and geometry. Running w from 0 to 1 swaps
31 % of all protease pairs, while running d0 from 0.5 to 1.5 Å swaps only 3 %.

How to read it: the score measures how conserved the pocket *scaffold* is. Chymotrypsin lands mid-field although
it has Ser instead of Asp at the S1 position 189 (MASP-2 Asp627), the residue that makes the trypsin-like proteases
select for Arg/Lys. Its backbone barely moves there, so the geometry term still gives credit. For a selectivity
question, look at the Asp627 row of `pocket_partners` (Ser in chymotrypsin, Asn in Factor B, Asp in all others)
next to the total.

Small deviations from these numbers are possible if PDB entries were revised since 2026-10 (different coordinates
after preparation).

## Repository layout

| Path | Content |
|---|---|
| `scripts/01_…05_*.sh` | the five steps |
| `config/targets.yaml` | step 1: the proteins and the reference |
| `config/selection.yaml` | step 1: rules, thresholds and weights of the structure score |
| `config/curation/` | human input: approved structures, literature affinities, QC review, exceptions |
| `config/preparation/` | step 2: preparation protocol and the two per-protein exceptions |
| `config/pockets/`, `config/alignment/` | steps 3 and 4 |
| `config/score/`, `config/secondary_structure/` | step 5 |
| `config/environment.yaml` | where to find Schrödinger, required licences and tools |
| `src/protease_pockets/` | the Python package; `cli.py` defines every command |
| `src/protease_pockets/schrodinger/` | code that runs inside Schrödinger's Python (`$SCHRODINGER/run`) |
| `tests/` | offline unit tests (`pytest`) |
| `data/` *(created)* | downloads, prepared structures, pockets, alignments, DSSP |
| `reports/` *(created)* | reports per step and the figures (`reports/figures/`) |
| `logs/` *(created)* | one log file per command |

Code module per step: 1 `pipeline.py`, `pdb_search.py`, `annotate.py`, `structure_validation.py`,
`affinity_search.py`, `drug_classification.py`, `structure_selection.py`, `reporting.py` · 2 `prep/`,
`schrodinger/prep_*.py` · 3 `pocket/`, `schrodinger/pocket_interactions.py` · 4 `align/`,
`schrodinger/align_*.py` · 5 `score/`, `secstruct/`.

Some comments and file names in the code still use the development names *Phase 1–5* and decision numbers
*Dnn*. Phase 1 = step 1, Phases 2/3 = step 2, Phase 4 = step 3, Phase 5 = steps 4 and 5.

## Troubleshooting

| Problem | Fix |
|---|---|
| `protease-pockets: command not found` | `conda activate protease-pockets`; if needed `pip install -e .[dev]` again |
| Schrödinger not found | `export SCHRODINGER=/path/to/schrodinger2026-3`, then `protease-pockets env-report` |
| `libxtb.so.6: cannot enable executable stack` when running Schrödinger by hand | prefix the command with `GLIBC_TUNABLES=glibc.rtld.execstack=2` (the pipeline does this itself) |
| Licence error in step 2–4 | `$SCHRODINGER/utilities/lictest -t <FEATURE>` for the features listed under Installation |
| `prepwizard` fails on `-HOST localhost:4` | update `jobs.host` in `config/preparation/default.yaml` to match an entry in your `schrodinger.hosts` (e.g. `localhost:1`) |
| `mkdssp not found` (step 5) | the conda env provides it; `conda install -c conda-forge dssp` |
| `CacheMiss` | `--offline` needs one previous online run of step 1; run without `--offline` |
| `validate-selection` refuses an approved structure | a web source changed and the entry is no longer eligible or no longer in Tier B; check `reports/structure_selection/` and update `config/curation/selection_review.yaml` |
| `validate-prep` reports a failed check | read `reports/protein_preparation/<target>_validation_report.md` |
| A step "does nothing" | it is up to date; use `--force` to recompute |
| "uses reference target … but config/targets.yaml declares …" | set the same id in `config/targets.yaml` and in `config/{pockets,alignment,score}/default.yaml` |
