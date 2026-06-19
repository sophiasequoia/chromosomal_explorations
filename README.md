# Termite Population Genomics — Analysis & Visualization

Bioinformatics pipeline and interactive visualization tools for population genomics analysis of *Reticulitermes lucifugus* and related termite species in Europe. Developed in support of a biology PhD project at [University].

This repository contains the analysis pipeline, Python notebooks, shell scripts, and a Dash web application for exploring population structure, admixture, and inbreeding patterns in termite colonies collected across Italy, Sardinia, Sicily, and surrounding regions.

---

## Project overview

The project investigates population structure and inbreeding in European *Reticulitermes* termites, with a focus on the relationship between chromosomal chain formations (multivalent chains observed during male meiosis) and inbreeding levels. Three core hypotheses guide the analysis:

**H1 — Inbreeding adaptation:** If chain length is an adaptation to inbreeding pressure, populations in Sardinia should show higher inbreeding coefficients (F) than those in Sicily or Mainland Italy.

**H2 — Independent genetic driver:** If chain length is genetically determined rather than a response to inbreeding, no correlation between F and chain length should exist, but geographic clustering should.

**H3 — Role in speciation:** If chains play a role in speciation, different chromosome combinations in the chain should be found across species, and genomic islands of divergence should be detectable on those chromosomes.

---

## Data

Raw data consists of ~120 individual termites from ~25 collection sites across the western Mediterranean, sequenced with Illumina short-read paired-end sequencing at approximately 5x mean depth. Data is not included in this repository (unpublished reference genome, individual-level genomic data).

**Data structure:**

```
Species → Population (geographic group) → Colony → Individual (1 per colony)
```

**File types used (not included):**

- `.bam` — aligned reads per individual (BWA alignment to unpublished reference genome)
- `.beagle.gz` — genotype likelihoods per scaffold (ANGSD output)
- `.qopt` — admixture proportions per individual (NGSadmix output)
- `.mafs.gz` — minor allele frequencies per scaffold (ANGSD output)
- `.hwe.gz` — Hardy-Weinberg statistics including F per site (ANGSD output)
- `.cov` — covariance matrix for PCA (PCAngsd output)

---

## Pipeline

### 1. Quality control

**Tools:** `samtools`, MultiQC

- `samtools coverage` — depth and coverage per scaffold per individual
- `samtools flagstat` — mapping rates, duplicate reads, read statistics
- MultiQC — aggregates all QC outputs into a single HTML report

Key findings: mapping rates >99%, no duplicate reads, mean base quality ~36 (Phred), negative correlation between scaffold length and mean depth (consistent with repetitive content in larger scaffolds).

Shell script for running QC across all BAM files:

```bash
bash qc_samtools.sh  # configure paths at top of script
```

### 2. PCA

**Tool:** PCAngsd

PCAngsd takes genotype likelihoods from ANGSD (`.beagle.gz` files) and computes a covariance matrix, which is then decomposed into principal components in Python.

```bash
pcangsd --beagle Luc_scaffold_all.beagle.gz --eig 2 --threads 6 --out pcangsd_output/pcangsd_all --selection
```

Key findings: PC1 explains ~42.8% of variance (species), PC2 explains ~19.6% (geography). Three main genetic clusters visible. Individual LB8 labeled as *lucifugus* clusters with *corsicus* in both PCA and admixture — possible mislabeling.

### 3. Admixture

**Tool:** NGSadmix

NGSadmix takes the same `.beagle.gz` files and estimates ancestry proportions for K ancestral populations.

```bash
for k in 2 3 4 5; do
    NGSadmix -likes Luc_scaffold_all.beagle.gz -K $k -o admix/all_K${k}
done
```

Cluster alignment across scaffolds is performed using anchor individuals (CS9, CS13 for Cluster 1; LP1, LP3 for Cluster 2) which are consistently 100% pure across all scaffolds and K values. This avoids the label-switching problem without requiring CLUMPP.

Scaffolds 2 and 20 show notably different admixture patterns from the rest of the genome — potential genomic islands of divergence or chromosomes involved in chain formations.

### 4. F statistics / HWE

**Tool:** ANGSD (built-in HWE test)

ANGSD produces per-site F statistics, likelihood ratio tests, and p-values for departure from Hardy-Weinberg equilibrium.

Key findings: mean F ~0.52 across the genome, consistent with high inbreeding expected in termite biology. Bimodal F distribution (many sites near 0 and near 1). Per-scaffold analysis shows variation in inbreeding levels and proportion of heterozygous vs homozygous deviating sites.

### 5. He / Ho (planned)

Observed vs expected heterozygosity per population, calculated from `.mafs.gz` and `.est.ml` files. To be compared across geographic regions to test H1.

### 6. Fst (planned)

Genetic differentiation between populations, requiring per-population ANGSD runs. Planned for HPC execution.

### 7. Chain length correlation (planned)

Correlation of F / He / Ho per individual with rod and ring bivalent counts from cytogenetic imaging. Awaiting imaging data.

---

## Overnight pipeline script

`overnight_script.sh` runs PCAngsd (eig=2 and eig=3) and NGSadmix (K=2,3,4,5) on all scaffolds and the concatenated all-beagle file, with logging and elapsed time tracking.

```bash
caffeinate -dims bash overnight_script.sh
```

For HPC (SLURM), a separate script is provided for NGSadmix on the full beagle file:

```bash
# configure SLURM header before submitting
sbatch ngsadmix_fullbeagle.sh
```

---

## Dash application

A minimal interactive web application (`dash/app.py`) combining:

- **Interactive map** of collection sites, colored by species, with hover info
- **Dual admixture plots** (two sources side by side, scaffold and K selectable)
- **Cross-highlighting** — clicking a population on the map highlights the corresponding individuals in the admixture plots and vice versa

### Configuration

Edit the constants at the top of `dash/app.py`:

```python
META_PATH = 'path/to/metadata.csv'

SOURCE_1_NAME = 'Name_1'
SOURCE_1_QOPT_PATH_TEMPLATE = 'path/to/scaffold_{sc_num}_K{k}_admix.qopt'
SOURCE_1_K_OPTIONS = [2, 3, 4, 5]

SOURCE_2_NAME = 'Name_2'
SOURCE_2_QOPT_PATH_TEMPLATE = 'path/to/scaffold_{sc_num}_K{k}_admix.qopt'
SOURCE_2_K_OPTIONS = [3]

# temporary workaround for CLUMPP / CLUMPAK
ANCHOR1 = ['Ind_A', 'Ind_B']
ANCHOR2 = ['Ind_C', 'Ind_D']
```

### Running

```bash
cd dash
pip install dash plotly pandas numpy scipy
python app.py
```

Open `http://localhost:8050` in your browser.

---

## Repository structure (planned)

```
termites/
├── qc_samtools.sh              # QC pipeline script (coverage + flagstat)
├── overnight_script.sh         # Overnight PCAngsd + NGSadmix pipeline
├── ngsadmix_fullbeagle.sh      # SLURM script for HPC NGSadmix
├── notebooks/
│   ├── qc_analysis.ipynb       # QC exploration and plots
│   ├── pca.ipynb               # PCA plots and variance analysis
│   ├── admix_widget.ipynb      # Interactive admixture widget (ipywidgets)
│   ├── hwe_analysis.ipynb      # F statistics and HWE plots
│   └── map.ipynb               # Collection site map
└── dash/
    ├── app.py                  # Dash web application
    └── metadata_190626.csv     # Sample metadata with coordinates
```

---

## Dependencies

```bash
# Bioinformatics tools (via conda bioconda channel)
conda install -c conda-forge -c bioconda samtools ngsadmix pcangsd multiqc

# Python packages
pip install pandas numpy plotly dash scipy ipywidgets reportlab
```

---

## Notes

- Reference genome is unpublished — data files are excluded from this repository
- All individuals are *Reticulitermes lucifugus* or *corsicus* (treated as conspecific in some analyses)
- Mean sequencing depth is ~5x — ANGSD and PCAngsd are specifically designed for low-depth data and use genotype likelihoods rather than hard genotype calls
- Scaffold 21 HWE file is corrupted and excluded from F statistic analyses
- Individual LB8 is flagged as a potential mislabeling (clusters with *corsicus* despite *lucifugus* label)
