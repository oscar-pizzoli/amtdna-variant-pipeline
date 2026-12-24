# 🧬 mtDNA Forensic & Ancient DNA Analysis Pipeline

[![Pipeline Version](https://img.shields.io/badge/version-1.2.0-blue.svg)](config/default_config.yaml)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12-brightgreen.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-Ubuntu%20%7C%20WSL2%20%7C%20Linux-lightgrey.svg)]()

The **mtDNA Forensic & Ancient DNA Analysis Pipeline** is an end-to-end bioinformatics pipeline implemented as a Python application (`run_complete_pipeline.py`) built for **Ubuntu / Debian** (both native Linux and Windows via **WSL2**). It operates within an isolated environment managed by **Conda** or **Miniconda**, which packages and coordinates all external bioinformatics binaries (`bwa`, `samtools`, `AdapterRemoval`, `mapDamage2`, `pmdtools`, `haplogrep3`, and R statistical runtimes). The pipeline processes raw sequencing reads (`FASTQ`) or pre-aligned `BAM` files and automates the entire analytical lifecycle for ancient and modern mitochondrial DNA: quality trimming, damage-aware alignment, post-mortem deamination authentication, contamination quantification, high-resolution consensus calling, and Phylotree 17 haplogroup assignment. Ready to get started? **[Jump directly to Automated Setup (`setup.sh`)](#-installation--environment-setup)**.

Under the hood, the pipeline relies on a compartmentalized 8-block architecture where every stage communicates through cryptographically sealed JSON contracts. Researchers can run analyses interactively through a web-based Streamlit Graphical HUD or headless via CLI on HPC clusters, backed by a detached supervisor daemon that prevents PID-recycling hazards. Degraded aDNA fragments are aligned non-destructively with seeding disabled, profiled for cytosine deamination, and screened through a two-tier contamination defense that pairs rapid allelic triage across 354 diagnostic sites with full Bayesian MCMC modeling (*Schmutzi* or *DissentEngine*). Automated biological gating blocks heavily contaminated samples from producing chimeric sequences, while spatial filtering suppresses terminal deamination artifacts before dual-stream variant calling. Finally, a 4-tier provenance audit verifies SHA-256 hash continuity across the entire run and packages the results into a clean `results/` folder containing individual forensic case reports (`.report.md`), canonical and IUPAC multi-FASTA files, tidy mutation catalogs (`.tsv`), cohort QC summaries, and a cryptographic Root of Trust manifest (`execution_manifest.json`).

<p align="center">
  <img src=".github/assets/pipeline_flowchart.svg" alt="mtDNA Pipeline 8-Block Architecture Flowchart" width="100%">
</p>

---

## 🔍 In-Depth Workflow Mechanics (Blocks 1–8)

### Block 1: Reference Genome Validation (`ReferenceManager`)
The pipeline begins by loading and cryptographically verifying the Revised Cambridge Reference Sequence (`NC_012920.1`, 16,569 bp). It validates sequence checksums (MD5 and SHA-256), automatically builds any missing BWA or `.fai` indexes, and ensures circular coordinate wraparound support is ready for downstream alignment.

### Block 2: Read Discovery & Preprocessing (`PreprocessingEngine`)
Raw `FASTQ` files are inspected for structural integrity, truncated blocks, or corrupted gzip streams while automatically inferring Phred quality encoding (Phred+33 vs Phred+64). `AdapterRemoval` then strips sequencing adapters, trims terminal ambiguous `N` bases, discards fragments shorter than 30 bp, and collapses overlapping paired-end reads into full-length merged fragments. When running in direct `BAM` input mode, this stage is bypassed automatically.

### Block 3: Alignment, Quality Filtering & Deduplication (`AlignmentOrchestrator`)
Reads are mapped to the rCRS using `bwa-aln` with seeding disabled (`-l 1000 -n 0.01 -o 2`) so that post-mortem terminal mismatches on ultrashort fragments are not penalized. PCR duplicates are removed using two-coordinate deduplication (`samtools markdup` in `both` mode) to retain only independent DNA molecules, while unmapped reads, secondary alignments (`0x100`), supplementary alignments (`0x800`), and low-quality mappings (`MAPQ < 30`) are filtered out.

### Block 4: aDNA Damage Profiling & Quality Rescaling (`DamageOrchestrator`)
Cytosine deamination rates ($C \to T$ at $5'$ ends and $G \to A$ at $3'$ ends) and fragment length distributions are quantified via `mapDamage2`, alongside per-read degradation scoring via `PMDtools`. The module fits a Bayesian statistical model to downscale Phred quality scores on bases susceptible to post-mortem deamination—preventing ancient damage from triggering false-positive variant calls—and emits a sealed `block4_contract.json` classifying the specimen as `AUTHENTIC_ANCIENT_SUPPORTED`, `INCONCLUSIVE`, or `MODERN`.

### Block 5: Two-Tier Contamination Estimation & Gating (`ContaminationBatchRunner`)
Contamination is evaluated in two stages. First, Tier 1 (*FastScreen*) measures allelic dissent across 354 diagnostic Phylotree loci, granting clean samples an immediate `FAST_CLEAR` bypass. Samples requiring deeper inspection enter Tier 2, where **`Schmutzi` is the default gold-standard estimator** for certified ancient specimens: BAMs are conditionally subsampled to ~40x depth, annotated with MD tags (`samtools calmd`), and modeled iteratively against 197 modern contaminant mitogenomes. As an **opt-in fast alternative** (`--contamination-method dissent`, Streamlit GUI, or `contamination.method: "DISSENT_SCREENING"`), researchers can select **`DissentEngine`** (Damage-Aware Phylogenetic Mixture MLE, `<1s/sample`). Modern or zero-damage samples are also routed automatically to `DissentEngine` to avoid division-by-zero singularities (`-nan`) in `contDeam.pl`. See **[Contamination Engines: Schmutzi (Default) vs. DissentEngine](#-contamination-engines-schmutzi-default-vs-dissentengine)** below for full algorithmic details. Based on the estimated contamination, the block enforces strict biological gating for Block 6: unrestricted calling up to $2\%$ (`STANDARD_CALLING`), raised VAF thresholds ($\ge 25\%$) between $2\%$ and $5\%$ (`RESTRICT_HETEROPLASMY`), mandatory PMD filtering between $5\%$ and $10\%$ (`PMD_FILTERING_REQUIRED`), and automatic execution blocking above $10\%$ (`EXCLUDE_OR_MANUAL_REVIEW`).

### Block 6: Dual-Stream Consensus & Heteroplasmy Calling (`ConsensusOrchestrator`)
For all passing samples, the consensus engine emits a canonical sequence (`sample.consensus.fasta` with major alleles $\ge 80\%$), an ambiguity-coded sequence (`sample.consensus_iupac.fasta`) capturing sub-clonal variations, and a complete variant call file (`sample.variants.vcf.gz`) detailing depth, VAF, and strand bias. To prevent residual deamination from mimicking biological heteroplasmy, spatial damage filtration suppresses candidate variants near read termini (e.g., within 5 bp for Non-UDG libraries) and masks known homopolymer artifact regions (HVS-I/II poly-C tracts and the 3107N spacer).

### Block 7: Phylogenetic Classification & Lineage Audit (`HaplogroupOrchestrator`)
Mitochondrial haplogroups are assigned via `HaploGrep3` against the Phylotree 17 database (`phylotree-fu-rcrs@1.2`) using the Kulczynski distance metric. The orchestrator performs a dual-stream concordance check by classifying both FASTA and VCF outputs simultaneously, and cross-audits private or missing mutations against the putative contaminant haplogroups identified by Schmutzi in Block 5 to expose subtle chimeric mixtures.

### Block 8: Forensic Synthesis & Reporting (`SynthesisOrchestrator`)
Before any final deliverable is written, Block 8 runs a 4-Tier Provenance Audit verifying contract completeness (Tier 1), physical file and EOF integrity (Tier 2), cross-stage numerical sanity (Tier 3), and the unbroken SHA-256 hash chain (Tier 4). Once validated, it populates the `results/` directory with self-contained Markdown forensic reports (`<SAMPLE_ID>.report.md`), cohort-wide canonical and IUPAC FASTA alignments, tidy mutation catalogs, QC summary tables, and the master `execution_manifest.json`.

---

## 🧪 Contamination Engines: Schmutzi (Default) vs. DissentEngine

Block 5 supports two statistical contamination estimators: **`Schmutzi`** (full Bayesian MCMC) and **`DissentEngine`** (Damage-Aware Phylogenetic Mixture MLE). **`Schmutzi` is always the pipeline default** because it remains the established gold standard for ancient mtDNA authentication, endogenous consensus reconstruction, and contaminant haplogroup inference. **`DissentEngine`** is provided as a fast (`<1s/sample`), self-contained Python/NumPy **opt-in alternative** for rapid triage, large cohorts, modern DNA, or fast development iterations when running `Schmutzi` for 30–60 minutes per sample is impractical.

### How `DissentEngine` Works (Damage-Aware Phylogenetic Mixture MLE)

Rather than naively averaging minor allele frequencies across the entire mitogenome—which gets severely inflated by post-mortem cytosine deamination and sequencing noise in ancient samples—`DissentEngine` (`src/modules/contamination/dissent_engine.py`) implements a 5-step statistical pipeline:

1. **Quality, Flag & Artifact Filtering**
   Reads failing SAM quality flags (`0xF04`: unmapped, secondary, QC-fail, PCR duplicate, supplementary) or mapping quality (`MAPQ < 30`) and bases with `BQ < 30` are discarded. Known mtDNA homopolymer tracts and historical reference artifacts (`303–315`, `513–526`, `3105–3108`, `16182–16194`) are masked out.
2. **Dual-Layer aDNA Damage Suppression** *(automatically enabled for ancient specimens, disabled for modern specimens)*
   - Hard-trims the outermost `end_trim_bp` (default: `5 bp`) on both ends of every read.
   - Asymmetrically masks residual damage-prone transitions (`5' C→T` and `3' G→A`) out to `damage_trim_bp` (default: `10 bp`) from fragment termini, eliminating deamination bias before allele counting.
3. **Empirical Background Error Calibration**
   Measures sequencing/damage error rates directly from non-diagnostic monomorphic mtDNA sites, separating deamination-prone `C/G` loci ($\varepsilon_{CG}$) from `A/T` loci ($\varepsilon_{AT}$).
4. **Phylotree 17 Diagnostic Mixture Model (354 Sites)**
   Loads population allele frequencies from `data/reference/diagnostic_sites_phylotree17.tsv` (built from the 197-mitogenome database). Each diagnostic locus $i$ receives a prior probability $p_{\text{diff}, i} = 1 - f_i(\text{major})$ that a random modern contaminant carries a different allele from the sample's major allele. Across a contamination grid $c \in [0\%, 50\%]$ ($0.1\%$ step size), the engine computes a two-component **folded-binomial mixture log-likelihood** combining:
   - *Non-divergent sites* (same allele in endogenous and contaminant DNA): minor allele probability $\varepsilon_i$.
   - *Divergent sites* (different allele carried by contaminant): expected minor allele probability $p_{\text{cont}}(c) = c(1 - \varepsilon_i) + (1 - c)\varepsilon_i$.
5. **MLE Point Estimate, 95% CI, Multi-Contaminant Check & Gating**
   The point estimate $\hat{c} = \arg\max_c \ell(c)$ is paired with a 95% profile-likelihood confidence interval ($\ell(c) \ge \ell(\hat{c}) - 1.92$), and sites showing multiple minor alleles are flagged as possible multi-contaminant mixtures. The result flows into the **exact same Block 5→6 gating thresholds** (`STANDARD_CALLING`, `RESTRICT_HETEROPLASMY`, `PMD_FILTERING_REQUIRED`, `EXCLUDE_OR_MANUAL_REVIEW`). *(If fewer than 10 diagnostic panel sites are covered—e.g., on short or non-rCRS contigs—`DissentEngine` falls back automatically to genome-wide allelic dissent scanning.)*

### Comparison: `Schmutzi` vs. `DissentEngine`

| Feature | `Schmutzi` (**Default**) | `DissentEngine` (Opt-in) |
| :--- | :--- | :--- |
| **Pipeline Default** | **Yes — Gold Standard** | No — opt-in via CLI / GUI / YAML *(auto-used for modern/zero-damage DNA)* |
| **Statistical Model** | Iterative Bayesian MCMC (`contDeam.pl` + `schmutzi.pl`) | Damage-aware folded-binomial phylogenetic mixture MLE (354 diagnostic sites) |
| **Typical Runtime** | ~30–60 min / sample | **< 1 s / sample** |
| **Observed Parity (`EGIZIANOANTICO1`)** | `1.00%` (95% CI: `[0.00%, 2.00%]`) | `1.10%` (95% CI: `[0.70%, 1.70%]`) in `0.73s` (`336/354` sites, `122.8x`) |
| **Contaminant Haplogroup Inference** | **Yes** (used by Block 7 cross-audit) | No |
| **Endogenous Consensus Reconstruction** | **Yes** (under heavy contamination) | No |
| **External Dependencies** | Compiled C++/Perl/R binaries + 197 DB | Pure Python / NumPy / pysam |
| **Best Use Case** | Publication-grade ancient DNA & final forensic reporting | Rapid triage, large cohorts, modern samples, fast iteration |

### Limitations & When to Keep `Schmutzi`
Because **`Schmutzi` is the gold standard**, keep the default setting whenever:
- Producing **final publication-grade or forensic reports** for authentic ancient specimens.
- You need **putative contaminant haplogroups** for the Block 7 lineage cross-audit.
- Endogenous and contaminant lineages may be **very closely related** (fewer divergent sites among the 354 diagnostic loci).
- Contamination is high (**$> 20\%$**) and you may need Bayesian endogenous consensus separation.

### How to Select an Engine
- **Default (`SCHMUTZI`)**: Run `python run_complete_pipeline.py` with no extra flag (or keep `contamination.method: "SCHMUTZI"` in `config/default_config.yaml`).
- **Opt-in `DissentEngine` via CLI**:
  ```bash
  python run_complete_pipeline.py --contamination-method dissent
  # (or --contamination-method DISSENT_SCREENING)
  ```
- **Opt-in `DissentEngine` via YAML**: Set `contamination.method: "DISSENT_SCREENING"` in `config/default_config.yaml`.
- **Opt-in `DissentEngine` via Streamlit GUI**: Use the **`Contamination Engine (Block 5)`** dropdown in the left sidebar (defaults to `SCHMUTZI`).

---

## 📦 Installation & Environment Setup

### Prerequisites & System Requirements
* **Operating System**: 64-bit **Ubuntu 20.04+** (or Debian 11+) or **Windows 10/11 with WSL2** (Ubuntu 22.04 LTS recommended).
* **Hardware**: Minimum 4 physical CPU cores (8+ recommended for Schmutzi parallelization), 8 GB RAM (16 GB+ recommended), and ~25 GB free disk space.
* **Conda (Required)**: You must have **Miniconda** or **Anaconda** installed inside Linux/WSL2. If you do not have Conda installed yet, install it in one step:
  ```bash
  wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O /tmp/miniconda.sh
  bash /tmp/miniconda.sh -b -p $HOME/miniconda
  $HOME/miniconda/bin/conda init bash
  ```
  *(Remember to close and reopen your terminal after running `conda init`)*.

---

### 🚀 Automated 1-Step Setup (`setup.sh`)

To avoid copying and pasting individual configuration and database commands, the repository includes an automated setup script that prepares the entire environment:

```bash
# 1. Clone the repository
cd ~
git clone "https://github.com/oscar-pizzoli/amtdna-variant-pipeline.git"
cd amtdna-variant-pipeline

# 2. Run the automated installer
bash setup.sh
```

#### What `setup.sh` does automatically:
1. **Detects Conda**: Locates and hooks Conda/Miniconda into the subshell environment.
2. **System Prerequisites**: Verifies and installs essential Debian/Ubuntu tools and C++/CMake build dependencies (`curl`, `wget`, `git`, `bzip2`, `unzip`, `ca-certificates`, `build-essential`, `cmake`, `zlib1g-dev`, `libbz2-dev`, `liblzma-dev`, `perl`).
3. **Conda Channels**: Configures `conda-forge`, `bioconda`, and `defaults` with flexible priority.
4. **Environment Creation**: Builds or updates the `adna_qc` Conda environment from `environment.yml` and `requirements.txt` (including `r-fitdistrplus` and `r-mass` for Schmutzi).
5. **Reference Genome**: Downloads canonical rCRS (`NC_012920.1`) and builds `samtools faidx` and `bwa index` files.
6. **Schmutzi & Contaminant Database**: Clones `grenaud/schmutzi` recursively into `$CONDA_PREFIX/opt/schmutzi`, compiles `make` and `make -C src/splitEndoVsCont`, symlinks `contDeam.pl`, `schmutzi.pl`, and helper binaries into `$CONDA_PREFIX/bin`, and installs the 197 allele frequency database into `data/reference/schmutzi_db/197`.
7. **Diagnostic Panel**: Generates the 354-site Phylotree 17 pre-screening panel (`data/reference/diagnostic_sites_phylotree17.tsv`).
8. **Workspace & Self-Test**: Creates standard folders (`data/raw_fastq`, `data/raw_bam`, `operational_files`, `results`, `logs`), verifies required bioinformatics tools in `PATH` (`bwa`, `samtools`, `bcftools`, `AdapterRemoval`, `mapDamage`, `haplogrep3`, `contDeam.pl`, `schmutzi.pl`), and runs a pre-flight CLI verification test.

---

<details>
<summary><b>🛠️ Manual Installation (Alternative Step-by-Step)</b></summary>

If you prefer to run each setup command manually instead of using `setup.sh`:

1. **Create and activate the Conda environment**:
   ```bash
   conda env create -f environment.yml
   conda activate adna_qc
   pip install -r requirements.txt
   ```

2. **Download and index the rCRS reference**:
   ```bash
   mkdir -p data/reference data/reference/schmutzi_db
   curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_012920.1&rettype=fasta" > data/reference/rCRS.fasta
   samtools faidx data/reference/rCRS.fasta
   bwa index data/reference/rCRS.fasta
   ```

3. **Compile and install Schmutzi & the 197 database** (Schmutzi is not distributed on Bioconda):
   ```bash
   sudo apt update && sudo apt install -y build-essential cmake zlib1g-dev libbz2-dev liblzma-dev perl
   git clone --recursive "https://github.com/grenaud/schmutzi.git" "$CONDA_PREFIX/opt/schmutzi"
   cd "$CONDA_PREFIX/opt/schmutzi"
   make && make -C src/splitEndoVsCont
   for f in contDeam.pl schmutzi.pl posteriorDeam.R approxDist.R endoCaller mtCont bam2prof contDeam insertSize countRecords log2freq logs2pos log2fasta damage2profile subSampleBAM bam2makeSchmutzi.pl; do
       ln -sf "$CONDA_PREFIX/opt/schmutzi/src/$f" "$CONDA_PREFIX/bin/$f"
   done
   ln -sf "$CONDA_PREFIX/opt/schmutzi/src/splitEndoVsCont/poshap2splitbam" "$CONDA_PREFIX/bin/poshap2splitbam"
   cd -
   cp -r "$CONDA_PREFIX/opt/schmutzi/share/schmutzi/alleleFreqMT/197" data/reference/schmutzi_db/
   ```
   *(Note: symlinks preserve `abs_path($0)` inside `contDeam.pl` and `schmutzi.pl` so sibling binaries and `splitEndoVsCont/poshap2splitbam` are resolved correctly. On Ubuntu 24.04+ with GCC 13+, `setup.sh` automatically injects `-std=gnu++14 -include cstdint -fpermissive` and `CMAKE_POLICY_VERSION_MINIMUM=3.5` during compilation.)*

4. **Build the Phylotree 17 diagnostic panel**:
   ```bash
   python -m src.modules.contamination.panel_builder \
       --freqs-dir data/reference/schmutzi_db/197/freqs \
       --reference-fasta data/reference/rCRS.fasta \
       --output-tsv data/reference/diagnostic_sites_phylotree17.tsv
   ```
</details>

---

## 🚀 Quickstart (Ubuntu / Linux & Windows WSL2)

### Option 1: Graphical HUD (Streamlit Web Interface)
On **Windows (via WSL2)**, simply open the `Windows_Startup/` folder in File Explorer and double-click **`launch_hud_gui.bat`**, which automatically starts the WSL2 background service inside `adna_qc` and opens your browser to `http://localhost:8501`.

On **Native Ubuntu / Linux** (or manually inside a WSL2 terminal), start the graphical interface with:

```bash
conda activate adna_qc
streamlit run src/gui/app.py --server.port 8501
```

Once the HUD opens in your browser, use the left sidebar to select your Sequence Input Mode (`FASTQ` or `BAM`), enter your Input Directory (both Windows paths like `C:\data\samples` and Linux POSIX paths are translated automatically), pick a Cache Policy (`Ask on Start`, `Reuse`, or `Overwrite`), choose the **Contamination Engine (Block 5)** (defaults to **`SCHMUTZI`**, with `DISSENT_SCREENING` available as a fast `<1s/sample` opt-in option), and click **`▶ Start Pipeline`** to monitor live logs and inspect the Cohort QC Dashboard.

### Option 2: Command-Line Interface (CLI & HPC Batch Jobs)
Windows users can double-click `Windows_Startup/run_pipeline_cli.bat` to run the CLI directly in Command Prompt, or run the following commands inside the Ubuntu / WSL2 terminal.

To run the complete pipeline using the default settings in `config/default_config.yaml`:

```bash
conda activate adna_qc
python run_complete_pipeline.py
```

To run on FASTQ inputs (omitting `-i` automatically selects `data/raw_fastq`):

```bash
python run_complete_pipeline.py -d FASTQ -b 0.75
```

To run in direct BAM mode (omitting `-i` automatically selects `data/raw_bam`):

```bash
python run_complete_pipeline.py -d BAM
```

To specify a custom input directory and non-interactively force recomputation (`-n` / `--no-cache`):

```bash
python run_complete_pipeline.py -d FASTQ -i /path/to/my_samples -n
```

> [!NOTE]
> **Non-destructive Overwrite Protection**: Choosing `-n` (`--no-cache`) forces the pipeline to recompute all stages from scratch without deleting previous cache deliverables upfront. If execution is interrupted or encounters an error (e.g. invalid parameter), your previous valid deliverables remain safely intact on disk.

To non-interactively reuse existing valid cache deliverables (`-u` / `--use-cache`):

```bash
python run_complete_pipeline.py -d FASTQ -u
```

To opt into the fast Damage-Aware Mixture MLE `DissentEngine` instead of the default `SCHMUTZI` gold standard:

```bash
python run_complete_pipeline.py -d FASTQ --contamination-method dissent
```
*(Omitting `--contamination-method` always runs `SCHMUTZI` by default, as configured in `config/default_config.yaml`.)*

To run with a custom configuration file:

```bash
python run_complete_pipeline.py -c config/my_custom_config.yaml
```

---

## ⚙️ Pipeline Configuration Guide (`config/default_config.yaml`)

The pipeline is fully parameter-driven via [`config/default_config.yaml`](config/default_config.yaml). All analytical thresholds, software flags, directory layouts, and hardware allocation limits can be tuned here without editing any Python code.

### 1. Global Resources & System Optimization (`resources`, `output`)

```yaml
resources:
  threads: 8                   # Maximum total CPU threads allocated across pipeline stages
  max_memory_gb: 16            # Peak RAM limit in gigabytes before triggering disk spill
  cpu_budget_fraction: 0.50    # Fraction of host CPUs allowed for parallel jobs (0.50 = 50%)
  host_cores_override: null    # Force manual CPU core count (null = autodetect from host system)

output:
  results_dir: "results"                     # Final sanitized deliverable directory
  operational_files_dir: "operational_files" # Intermediate operational scratch directory & cache
  cache_mode: "prompt"                       # Cache handling: 'prompt' (ask on start), 'reuse', or 'overwrite'
  save_intermediate_bams: false              # If true, preserves unrescaled and intermediate BAMs
  compress_outputs: true                     # Apply bgzip/gzip compression to final deliverable files
```

> [!TIP]
> **HPC / Cloud Deployment**: When running on multi-core servers, set `cpu_budget_fraction: 0.75` (or higher) to maximize throughput. The resource manager automatically calculates worker concurrency for Schmutzi ($3\text{ threads/instance}$) and upstream alignment jobs.

---

### 2. Sequence Input & Reference Genome (`input`, `reference`, `integrity`)

```yaml
input:
  data_type: "FASTQ"                     # Sequence format: 'FASTQ' or 'BAM'
  raw_fastq_dir: "data/raw_fastq"        # Default target folder for raw FASTQ inputs
  raw_bam_dir: "data/raw_bam"            # Default target folder for pre-aligned BAM inputs
  input_dir: null                        # Manual override path (null = auto-routes via data_type)
  layout: "AUTO"                         # Read layout: 'AUTO' (inferred by tokenizer), 'PAIRED', or 'SINGLE'
  pairing_patterns:
    r1: ["_R1", "_1", ".R1", ".1"]
    r2: ["_R2", "_2", ".R2", ".2"]

integrity:
  mode: "strict"                         # Input validation: 'fast' (magic bytes + size) or 'strict' (full SHA-256)

reference:
  fasta_path: "data/reference/rCRS.fasta"  # Path to canonical rCRS reference FASTA
  expected_contig: "NC_012920.1"          # Expected mitochondrial chromosome ID
  strict_contig: true                     # Fail immediately if BAM/VCF contig does not match
  expected_length: 16569                  # Canonical reference length in base pairs
  is_circular: true                       # Enables circular wraparound coordinate awareness
  auto_index: true                        # Automatically generates .fai and BWA indexes if missing
```

---

### 3. Read Trimming & Merging (`preprocessing`) — Block 2

```yaml
preprocessing:
  tool: "AdapterRemoval"         # Trimming software: 'AdapterRemoval' (recommended) or 'fastp'
  min_read_length: 30            # Minimum fragment length retained post-trimming (aDNA standard = 30 bp)
  min_merge_overlap: 11          # Minimum overlap (bp) required to merge paired-end read pairs
  collapse_reads: true           # Merge overlapping paired-end reads into full-length single fragments
  trim_ns: true                  # Strip ambiguous 'N' bases from 5' and 3' read termini
```

---

### 4. Ancient Alignment, Deduplication & Quality Gates (`alignment`, `deduplication`, `filtering`) — Block 3

```yaml
alignment:
  aligner: "bwa-aln"             # Alignment algorithm: 'bwa-aln' (specialized for ultrashort degraded DNA)
  threads: 4                     # Dedicated threads for mapping processes

  bwa_aln:
    seed_length: 1000            # Disables seeding (-l 1000), allowing deaminations across the full read
    max_diff: 0.01               # Maximum edit distance (-n 0.01 stringency tuned for ancient reads)
    max_gap_opens: 2             # Maximum allowed gap open operations (-o 2)
    trim_quality_threshold: 0    # Quality trimming disabled (-q 0) to avoid terminal base composition bias

deduplication:
  mode: "both"                   # PCR duplicate removal mode: 'both' coordinates (5' and 3'), or 'picard'

filtering:
  multimapping:
    min_mapq: 30                 # Minimum Mapping Quality threshold (MAPQ >= 30 ensures unique placement)
    filter_unmapped: true        # Exclude unmapped reads from working BAM
    filter_secondary: true       # Exclude secondary alignments (flag 0x100)
    filter_supplementary: true   # Exclude chimeric/supplementary alignments (flag 0x800)

  thresholds:
    min_mean_depth: 3.0          # Hard gate: Minimum mean coverage depth required to proceed (3.0x)
    min_breadth_3x_fraction: 0.80# Gate: Minimum 80% of the mitogenome covered by >= 3 reads
    max_duplication_rate_fraction: 0.85 # Warning flag if duplicate reads exceed 85%
```

---

### 5. aDNA Deamination Profiling & Quality Rescaling (`damage`) — Block 4

```yaml
damage:
  library_treatment: "NONE"           # Chemical preparation: 'NONE' (Non-UDG), 'HALF' (UDG-half), 'FULL' (UDG-full)

  execution:
    terminal_positions_to_profile: 25 # Number of terminal base positions analyzed for deamination
    threads: 4                        # Dedicated threads for mapDamage2 execution
    rescaling:
      enabled: true                   # Enable mapDamage Bayesian quality score downscaling
    pmd:
      enabled: true                   # Calculate PMDtools individual read degradation scores
      threshold: 3.0                  # Score threshold classifying an individual read as authentic aDNA

  thresholds:
    terminal_deamination:
      min_c_to_t_5p_strong: 0.10      # Strong authenticity signal: >= 10% 5'-C>T transition at position 1
      min_c_to_t_5p_moderate: 0.03    # Moderate authenticity signal: >= 3% 5'-C>T transition at position 1
    fragmentation:
      max_median_length_bp: 80        # Ancient DNA fragmentation ceiling (authentic aDNA is typically 40-75 bp)
```

> [!IMPORTANT]
> **Library Treatment Selection**: If your library was treated with Uracil-DNA Glycosylase:
> * **`NONE` (Non-UDG)**: Full post-mortem damage profiling ($C \to T$ at $5'$, $G \to A$ at $3'$); terminal 5 bp masked during heteroplasmy calling.
> * **`HALF` (UDG-half)**: Internal damage repaired, terminal bases retain deamination; terminal 2 bp masked during heteroplasmy calling.
> * **`FULL` (UDG-full)**: All deaminations enzymatically excised; zero end-distance penalty applied.

---

### 6. Contamination Screening & Gating (`contamination`) — Block 5

```yaml
contamination:
  enabled: true                       # Enable contamination estimation framework
  method: "SCHMUTZI"                  # Default gold standard: 'SCHMUTZI' (Bayesian MCMC); opt-in fast alternative: 'DISSENT_SCREENING'
  allow_fallback_to_dissent: false    # If true, falls back to DissentEngine if Schmutzi fails

  fast_screening:
    enabled: true                     # Pre-screen samples against 354 diagnostic Phylotree sites
    diagnostic_panel_path: "data/reference/diagnostic_sites_phylotree17.tsv"
    escalate_dissenting_sites_min: 3  # Discordant sites triggering full Schmutzi MCMC modeling

  subsampling:
    enabled: true                     # Subsample ultra-deep BAMs (Schmutzi operates optimally at ~40x)
    target_depth: 40.0                # Target depth for subsampling

  schmutzi:
    database_path: "data/reference/schmutzi_db/197" # Allele frequency database of 197 contaminants
    threads: 3                        # Dedicated threads per Schmutzi instance

  dissent:
    min_base_quality: 30              # Minimum Phred base quality for DissentEngine
    min_mapping_quality: 30           # Minimum MAPQ for DissentEngine
    min_depth_per_site: 10            # Minimum site depth for evaluation
    noise_vaf_floor: 0.015            # Stochastic background noise floor (1.5% VAF)
    use_mixture_mle: true             # Enable damage-aware folded-binomial phylogenetic mixture MLE
    diagnostic_panel_path: "data/reference/diagnostic_sites_phylotree17.tsv"
    end_trim_bp: 5                    # Hard-trim terminal bp on both read ends for ancient samples
    damage_trim_bp: 10                # Asymmetrically mask residual 5' C->T and 3' G->A out to this distance (bp)

  thresholds:
    low_threshold: 0.02               # <= 2% contamination: Clean sample, standard calling approved
    moderate_threshold: 0.05          # 2% - 5%: Moderate contamination, restrict heteroplasmy calling
    elevated_threshold: 0.10          # 5% - 10%: Elevated contamination, require PMD filtering or reject
```

---

### 7. Dual-Stream Consensus & Heteroplasmy Calling (`consensus`) — Block 6

```yaml
consensus:
  min_base_quality: 30                # Base quality floor (Q >= 30: 99.9% accuracy)
  min_mapping_quality: 30             # Mapping quality floor (MAPQ >= 30: uniquely aligned reads)
  min_consensus_depth: 10             # Minimum callable depth required to call a base; else masked to 'N'
  major_allele_fraction: 0.80         # Major allele threshold (>= 80%) fixed into canonical FASTA
  ambiguity_min_vaf: 0.10             # Variant fraction (>= 10%) triggering degenerate IUPAC codes
  emit_iupac_fasta: true              # Emit {sample}.consensus_iupac.fasta capturing sub-clonal diversity
  emit_subconsensus_vcf: true         # Emit secondary VCF for low-level damage/slippage audit

  heteroplasmy:
    enabled: true                     # Enable heteroplasmy and sub-threshold variant calling
    min_depth: 15                     # Minimum callable depth required at locus
    min_alt_reads: 3                  # Minimum non-reference read support
    min_vaf: 0.10                     # Minimum Variant Allele Fraction (VAF >= 10%)
    max_vaf: 0.80                     # Upper VAF limit (variants > 80% transition to fixed major consensus)
    strand_bias_alpha: 0.05           # Significance threshold for Fisher exact test strand bias rejection

    # Spatial Damage Authentication Filters (End-Distance Filters)
    min_internal_fragments: 2         # Minimum reads supporting variant located internally
    spatial_thresholds:
      NON_UDG: 5                      # Non-UDG: filter mutations within terminal 5 bp
      UDG_HALF: 2                     # UDG-half: filter mutations within terminal 2 bp
      UDG_FULL: 0                     # UDG-full: zero end-distance penalty

    # Masked Regions (Homopolymers & Historical Artifacts)
    excluded_intervals:
      - [3105, 3111]                  # Historical artificial 3107N gap in rCRS
      - [303, 315]                    # HVS-II poly-C homopolymer tract
      - [513, 524]                    # HVS-III AC/C repeat tract
      - [16184, 16193]                # HVS-I poly-C homopolymer tract
```

---

### 8. Haplogrouping & Lineage Concordance (`haplogroup`, `cross_block_audit`) — Block 7

```yaml
haplogroup:
  tool: "haplogrep3"                  # Clade classification engine: 'haplogrep3'
  tree_id: "phylotree-fu-rcrs"        # Reference phylogenetic tree database
  tree_version: "1.2"                 # Phylotree 17 version tag
  metric: "KULCZYNSKI"                # Distance metric for haplogroup assignment
  min_quality_score: 0.80             # Minimum assignment score (0.0 - 1.0) required for confident call
  cross_check_vcf: true               # Dual-stream: classify both consensus FASTA and VCF simultaneously

validation:
  max_n_percentage: 15.0              # Maximum tolerated percentage of 'N' bases (15%) before failing sample

cross_block_audit:
  max_missing_diagnostic_mutations: 2 # Maximum allowed missing diagnostic mutations before warning
  max_private_mutations: 5            # Private mutation threshold triggering excess polymorphism warning
  contam_affinity_threshold: 0.015    # Flags private mutations matching putative contaminant haplogroup
```

---

### 💡 Quick Recipes for Common Casework

#### Recipe A: Ancient Non-UDG Skeletal Remains (Default Production)
```yaml
input:
  data_type: "FASTQ"
preprocessing:
  collapse_reads: true
alignment:
  bwa_aln:
    seed_length: 1000
    max_diff: 0.01
damage:
  library_treatment: "NONE"
  rescaling:
    enabled: true
consensus:
  heteroplasmy:
    spatial_thresholds:
      NON_UDG: 5
```

#### Recipe B: Modern High-Depth mtDNA (Medical or Forensic Casework)
```yaml
input:
  data_type: "FASTQ"
damage:
  library_treatment: "NONE"
  rescaling:
    enabled: false                   # No deamination present; bypass rescaling
contamination:
  fast_screening:
    enabled: true                    # Clean modern samples achieve instant FAST_CLEAR
consensus:
  min_consensus_depth: 20
  heteroplasmy:
    min_vaf: 0.03                    # High-sensitivity heteroplasmy detection down to 3% VAF
    spatial_thresholds:
      NON_UDG: 0                     # No terminal damage penalty needed for modern DNA
```

#### Recipe C: Pre-Aligned BAM Ingestion (Bypass Trimming & Mapping)
```yaml
input:
  data_type: "BAM"
  raw_bam_dir: "data/raw_bam"        # Place your coordinate-sorted .bam and .bai files here
```
Launch with:
```bash
python run_complete_pipeline.py -d BAM
```

#### Recipe D: Fast Cohort Contamination Triage (`DissentEngine`, Opt-in)
Keep `method: "SCHMUTZI"` as the default for final production runs; use `DISSENT_SCREENING` when rapidly triaging large cohorts before confirming borderline or publication samples with `Schmutzi`:
```yaml
contamination:
  method: "DISSENT_SCREENING"
  dissent:
    use_mixture_mle: true
    end_trim_bp: 5
    damage_trim_bp: 10
```
Or keep `config/default_config.yaml` unchanged on `SCHMUTZI` and override per run via CLI:
```bash
python run_complete_pipeline.py -d FASTQ --contamination-method dissent
```

---

## 🛠 Troubleshooting & FAQ

#### 1. `CondaError: Run 'conda init' before 'conda activate'`
Run `conda init bash` (or `conda init zsh` if your terminal uses Zsh), then **close and reopen your terminal window** before running `conda activate adna_qc`.

#### 2. Why was my ancient sample routed to DissentEngine instead of Schmutzi?
If Block 4 classifies a specimen as `MODERN` or `INCONCLUSIVE` (for example, when terminal deamination is below $3\%$), the pipeline bypasses Schmutzi to prevent mathematical division-by-zero crashes (`-nan` errors in `contDeam.pl`). You can inspect the observed damage rates in `operational_files/damage/<sample>/block4_contract.json`.

#### 3. How do I force a complete recalculation when input data changes?
Pass `-n` (or `--no-cache`) when launching from the terminal:

```bash
python run_complete_pipeline.py -n
```

Alternatively, pass `-u` (or `--use-cache`) to non-interactively reuse valid cache without prompts.
Overwriting operates non-destructively: previously cached files are not wiped upfront, protecting existing work if an execution fails prematurely.

#### 4. What does the warning `RESTRICT_HETEROPLASMY` mean in my report?
When a sample exhibits moderate exogenous contamination ($2\%$ to $5\%$) or low estimation confidence, the pipeline raises the minimum Variant Allele Frequency (VAF) threshold to $25\%$ and minimum coverage depth to $20\text{x}$ so that low-frequency modern contaminant reads are not misidentified as authentic heteroplasmies.

#### 5. WSL Path Resolution Issues on Windows
Ensure that any input directory entered into the HUD exists and is accessible from WSL2. Standard Windows paths (such as `C:\data`) are automatically translated to `/mnt/c/data`. If you use mapped network drives, mount them inside WSL2 first.

---

## 📜 Citation & References

If you use this pipeline in academic or forensic casework, please cite the underlying bioinformatic tools: **BWA** (Li & Durbin, *Bioinformatics* 2009), **AdapterRemoval v2** (Schubert et al., *BMC Research Notes* 2016), **mapDamage2.0** (Jónsson et al., *Bioinformatics* 2013), **Schmutzi** (Renaud et al., *Genome Biology* 2015), and **HaploGrep 3** (Schönherr et al., *Nucleic Acids Research* 2023).
