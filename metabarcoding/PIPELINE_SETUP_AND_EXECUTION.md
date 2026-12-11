# Pipeline Setup and Execution: eDNA Metabarcoding

**Project:** USGS Aquatic Biodiversity Pipeline  
**Component:** Environmental DNA (eDNA) metabarcoding  
**Document status:** Draft  
**Intended audience:** Researchers running the pipeline on a Windows PC using WSL2 and Ubuntu  
**Workflow manager:** Snakemake 9.27.1  
**QIIME 2 environment:** `rachis-qiime2-2026.4`  
**Snakemake environment:** `snakemake`

---

## 1. Purpose and scope

This guide explains how to configure and execute the eDNA metabarcoding pipeline after completing the initial software installation described in `GETTING_STARTED.md`.

It begins with opening Windows PowerShell and launching Ubuntu through WSL2. It then walks through:

1. Opening the project and activating the Snakemake environment.
2. Reviewing and configuring `config/config.yml`.
3. Reviewing and configuring `config/experiments.yml`.
4. Preparing and validating sequencing data and metadata.
5. Validating the experiment registry.
6. Executing the initial processing stages in sequence.
7. Reviewing QIIME 2 artifacts and exported results.
8. Stopping at a defined checkpoint before launching the large downstream experimental analyses.

**Important execution principle**

The pipeline is deliberately divided into two broad stages:

- **Stage 1 — Core sequence processing:** Prepare inputs, import paired-end reads, trim primers, perform DADA2 denoising, and export the resulting feature tables and representative sequences.
- **Stage 2 — Downstream experimental analysis:** Run BLAST retrieval, ASV filtering, taxonomic assignment, parameter sensitivity evaluation, synthesis, and visualization.

Users should complete and inspect Stage 1 before launching Stage 2.

The full default Snakemake target includes many combinations of experimental configurations. Running it immediately after installation can initiate thousands of jobs and substantial computational work.

---

## 2. Start the working environment

### 2.1 Open Windows PowerShell

1. Open the Windows Start menu.
2. Search for **Windows PowerShell**.
3. Open PowerShell.

Administrator privileges are not normally required for routine pipeline execution.

### 2.2 Launch Ubuntu through WSL2

Enter:

```powershell
wsl -d Ubuntu-24.04
```

This opens the Ubuntu Linux environment.

All subsequent commands in this guide are Linux commands unless explicitly identified as PowerShell commands.

### 2.3 Navigate to the project

If the repository was cloned into the recommended Linux projects directory:

```bash
cd ~/projects/usgs-aquatic-biodiversity-pipeline/metabarcoding
```

If you used a different installation location, substitute the corresponding path.

Confirm that you are in the correct directory:

```bash
pwd
```

The directory should end in:

```text
usgs-aquatic-biodiversity-pipeline/metabarcoding
```

Confirm that the main project files are present:

```bash
ls
```

Expected directories include:

```text
config
references
resources
workflow
```

### 2.4 Activate the Snakemake environment

```bash
conda activate snakemake
```

Confirm the installed version:

```bash
snakemake --version
```

Expected:

```text
9.27.1
```

Verify the QIIME 2 environment is also available:

```bash
conda run -n rachis-qiime2-2026.4 qiime info
```

The Snakemake environment should remain active during workflow execution. The Snakefile invokes QIIME 2 through its separate Conda environment when needed.

### 2.5 Confirm the project location and directory structure

Run:

```bash
echo "========== PROJECT LOCATION =========="
pwd

echo
echo "========== PROJECT DIRECTORIES =========="
find . -maxdepth 2 -type d | sort

echo
echo "========== WORKFLOW RULES =========="
ls workflow/rules

echo
echo "========== WORKFLOW SCRIPTS =========="
ls workflow/scripts
```

If the expected files or directories are missing, stop and verify that the correct repository and project directory are being used.

---

### 3. Prepare the sequencing data

### 3.1 Locate and download the example sequencing dataset

The raw FASTQ files are not distributed through the GitHub repository because of their size.

The example dataset used to test the metabarcoding pipeline is publicly available through the USGS ScienceBase data repository:

Example sequencing dataset:

https://www.sciencebase.gov/catalog/item/646e38d4d34ee02593fb5869

To download the dataset:

Open the ScienceBase link in your web browser.

Navigate to the item's available files and download the sequencing dataset.

Save the downloaded archive to a convenient location on your computer.

Extract the archive into a dedicated directory.

For this example, we will use the following Windows directory:

C:\Users\YOUR_USERNAME\USGS_WI\example_fastq

You can use a different directory if preferred. Avoid extracting the dataset directly into your Windows Downloads folder, since keeping sequencing data in a dedicated directory makes it easier to manage and reuse.

After extraction, the directory should contain the paired-end FASTQ files. The files may initially be organized in one or more subdirectories, depending on the downloaded archive.

Important: Do not rename individual FASTQ files unless necessary. The pipeline expects specific paired-end filename conventions, described below.

### 3.2 Create the sequencing data directory

The pipeline expects raw sequencing files inside the metabarcoding/data/ directory.

From the metabarcoding project root, create the directory:

mkdir -p data

The resulting project structure should look like:

metabarcoding/
├── config/
├── data/
├── resources/
├── results/
├── workflow/
├── logs/
├── Snakefile
└── config.yml

### 3.3 Access Windows files from Ubuntu (WSL2)

If the sequencing dataset was downloaded and extracted on your Windows computer, it can be accessed directly from Ubuntu through the Windows filesystem.

WSL2 automatically mounts the Windows C: drive at:

/mnt/c/

For example, if the dataset was extracted to:

C:\Users\YOUR_USERNAME\RAW_DATA\example_fastq

The equivalent Ubuntu path is:

/mnt/c/Users/YOUR_USERNAME/RAW_DATA/example_fastq

No additional filesystem mounting configuration is necessary.

To verify that Ubuntu can access the extracted files, run:

ls -lh /mnt/c/Users/YOUR_USERNAME/RAW_DATA/example_fastq

Replace YOUR_USERNAME with your Windows username.

### 3.4 Transfer the FASTQ files into the project

Recommended approach: Copy the FASTQ files into the Linux project directory.

Running Snakemake and QIIME 2 directly against files stored in the Linux filesystem generally provides better filesystem performance than repeatedly accessing files through the Windows-mounted filesystem.

Use the following command, substituting your Windows username and extraction directory as necessary:

find /mnt/c/Users/YOUR_USERNAME/RAW_DATA/example_fastq \
    -type f \
    -name '*.fastq.gz' \
    -exec cp -n {} data/ \;

This command:

Searches the extracted dataset directory and its subdirectories.

Finds compressed FASTQ files.

Copies them into the project's data/ directory.

Preserves the original downloaded files.

Does not overwrite existing files with the same name.

After copying, the FASTQ files should be located directly inside:

metabarcoding/data/

## 4. Prepare the sample metadata

### 4.1 Locate the metadata file

The metadata file is:

```text
resources/metadata.tsv
```

The file describes the samples and provides the information needed to organize the sequencing data.

Check that it exists:

```bash
ls -lh resources/metadata.tsv
```

Inspect the header and first few rows:

```bash
head -n 10 resources/metadata.tsv
```

### 4.2 Match metadata identifiers to FASTQ identifiers

Sample identifiers in the metadata must correspond to the identifiers used by the workflow when constructing the sequencing manifest.

For example, a sequencing file such as:

```text
25-MOCK-A_S24_L001_R1_001.fastq.gz
```

may correspond to the metadata sample identifier:

```text
25-MOCK-A
```

The workflow must be able to identify the sample consistently across the FASTQ filenames and metadata.

Do not assume that every sequencing facility uses the same naming convention. Inspect the actual filenames and confirm how the project identifies samples before changing metadata.

### 4.3 Review required sample information

At minimum, confirm that:

- Every sequencing sample has a metadata entry.
- Every metadata sample intended for analysis has the expected sequencing files.
- Sample identifiers are unique.
- Control samples are identified correctly.
- Replicate identifiers and group assignments are accurate.
- Metadata columns use consistent values and formatting.

For ecological comparisons, metadata should also include the relevant site, sampling date, collection method, and other study-specific information.

The precise metadata schema should be maintained consistently with the project design and the fields used by downstream evaluation scripts.

### 4.4 Review negative controls and mock communities

The main configuration identifies negative controls and mock communities.

These controls have important analytical roles:

- **No-template controls (NTCs):** Help identify potential contamination.
- **Mock communities:** Provide known biological expectations against which sequence recovery and taxonomic assignment can be evaluated.

Confirm that the identifiers in `config/config.yml` exactly match the sample identifiers used by the sequencing data and metadata.

Do not remove controls simply because they are not environmental samples.

---

## 5. Configure the main pipeline configuration

The primary configuration file is:

```text
config/config.yml
```

This file controls the project paths, input data, marker-specific settings, reference databases, and shared workflow parameters.

Open it:

```bash
nano config/config.yml
```

The following sections should be reviewed before running the pipeline.

## 5. Configure the main pipeline configuration

The primary configuration file is:

```bash
config/config.yml
```

This file controls the project paths, input data, marker-specific settings, reference databases, shared workflow parameters, and the type of experiment to run.

Open it:

```bash
nano config/config.yml
```

The following sections should be reviewed before running the pipeline.

### 5.1 Project paths and general settings

The configuration includes settings similar to:

```yaml
threads: 10

base_dir: /home/yourusername/projects/usgs-aquatic-biodiversity-pipeline/metabarcoding

fastq_subdir: data
metadata: resources/metadata.tsv

experiment_mode: stringency

test_fraction: 0
test_seed: 42
```

#### `threads`

Sets the default number of threads used by the workflow.

The example value of 10 reflects the current tested configuration. Users with fewer CPU cores or limited memory should consider reducing this value.

The Snakemake `--cores` command-line setting also limits total concurrent workflow resources.

#### `base_dir`

Defines the absolute Linux path to the metabarcoding project root.

For example:

```yaml
base_dir: /home/yourusername/projects/usgs-aquatic-biodiversity-pipeline/metabarcoding
```

The value must point to the directory containing `config/`, `data/`, `references/`, `resources/`, and `workflow/`.

Do not leave the example value `/qiime2_project` unless the project is actually mounted at that location in your environment.

#### `fastq_subdir`

Identifies the raw sequencing input directory.

For the standard project structure:

```yaml
fastq_subdir: data
```

#### `metadata`

Identifies the metadata file relative to the project root:

```yaml
metadata: resources/metadata.tsv
```

#### `experiment_mode`

Selects which type of experiment the pipeline runs.

Two modes are available:

```yaml
experiment_mode: ofat
```

or

```yaml
experiment_mode: stringency
```

**OFAT (one-factor-at-a-time) mode**

Runs experiments that independently vary individual processing parameters while holding the other parameters at their baseline values. This allows users to evaluate the effect of individual parameter changes on outputs such as DADA2 denoising, ASV filtering, and taxonomic assignment.

**Stringency mode**

Runs complete processing profiles representing different levels of analytical stringency:

- `permissive`
- `medium`
- `strict`

Each profile applies its corresponding DADA2, filtering, and taxonomy settings as a complete configuration. This allows users to compare overall pipeline outcomes across increasingly stringent processing conditions.

The selected mode determines which experiment configuration and workflow rules are used. The corresponding experiment parameter files are:

```text
config/ofat_experiments.yml
config/stringency_experiments.yml
```

Only the configuration associated with the selected mode is used for that run. You do not need to modify the experiment parameter files unless you intend to change the experimental settings themselves.

**Important:** Select one mode before running the pipeline. Outputs are organized into separate directories for each mode:

```text
results/ofat/
results/stringency/
```

This keeps the results of the two experiment types separate.

#### `test_fraction` and `test_seed`

These settings support deterministic subset testing.

For the complete dataset:

```yaml
test_fraction: 0
test_seed: 42
```

A value of zero means that the workflow uses the complete dataset rather than a subset.

A value greater than zero enables subset testing using the specified fraction of samples. The seed makes the subset selection reproducible.

Do not change `test_fraction` for the initial full processing run unless intentionally testing a subset.

### 5.2 Marker-specific configuration

The current project includes two markers:

- COI
- ND1

Each marker has its own primer sequences, reference database, Cutadapt settings, and fixed DADA2 truncation lengths.

The configuration should contain both markers if both are intended to be processed.

#### COI

Current primer sequences:

```yaml
primer_f: AGKCTTTTRATTCGDGCTGA
primer_r: CCAGTHCCAACACCHCTCTC
```

Reference database:

```yaml
ref_db: references/COI_ref/COI_ref
ref_fasta: references/COI_ref/COI.fasta
```

#### ND1

Current primer sequences:

```yaml
primer_f: CAAMTYCGAAARGGYCC
primer_r: GGCTCARCCTGYTATDARDGT
```

Reference database:

```yaml
ref_db: references/ND1_ref/ND1_ref
ref_fasta: references/ND1_ref/ND1.fasta
```

The primer sequences should be changed only when the study uses different validated primers.

The reference database paths must point to the correct marker-specific database files.

### 5.3 Cutadapt settings

Each marker has a Cutadapt configuration similar to:

```yaml
cutadapt:
  enabled: true
  error_rate: 0.1
  discard_untrimmed: true
  overlap: 10
```

These settings control primer recognition and removal.

- `enabled`: Enables primer trimming.
- `error_rate`: Maximum permitted error rate when matching primers.
- `discard_untrimmed`: Removes reads that do not meet the primer-matching requirement.
- `overlap`: Minimum required overlap between a primer and a read.

These values should reflect the validated primer and sequencing design.

### 5.4 Fixed DADA2 settings

The marker-specific configuration also includes:

```yaml
trimleft_f: 0
trimleft_r: 0

trunc_len_f: 130
trunc_len_r: 130
```

The current configuration uses zero additional left trimming because Cutadapt removes the primers before DADA2.

The fixed truncation lengths define the retained forward and reverse read lengths for the current marker configuration.

The experimental DADA2 settings in `experiments.yml` modify selected quality-filtering parameters. Do not confuse those experimental parameters with the fixed marker-specific truncation lengths.

### 5.5 Control sample configuration

The current project uses:

```yaml
controls:
  ntc_samples:
    - 29-NTC

  mock_samples:
    - 25-MOCK-A
    - 26-MOCK-B

  mock_expected: resources/mock_expected.tsv
```

Update the NTC and mock identifiers to match the samples in the current dataset.

The mock expectation file describes the expected composition of the mock community and supports downstream evaluation.

If no mock community is included in a new study, do not invent mock sample identifiers or expected taxa. The appropriate configuration and evaluation behavior should be reviewed before running the downstream control-analysis modules.

### 5.6 Output directories

The standard output configuration is:

```yaml
results_dir: results
logs_dir: logs
resources_dir: resources
```

These paths define where generated results, logs, and supporting resources are stored.

Keep these settings unless there is a specific reason to change the project layout.

### 5.7 Save and validate the configuration

In Nano:

- `Ctrl + O` saves the file.
- `Enter` confirms the filename.
- `Ctrl + X` exits.

Inspect the key settings:

```bash
grep -E '^(threads|base_dir|fastq_subdir|metadata|experiments_config|test_fraction|test_seed|results_dir|logs_dir|resources_dir):' \
    config/config.yml
```

Check that the project root exists:

```bash
BASE_DIR=$(grep '^base_dir:' config/config.yml | awk '{print $2}')

test -d "$BASE_DIR" \
    && echo "PASS: Project root exists." \
    || echo "FAIL: Project root does not exist."
```

The path should be an absolute Linux path.

---

## 6. Configure the experimental design

The second configuration file is:

```text
config/experiments.yml
```

This file defines the analytical parameter experiments performed by the pipeline.

It is separate from `config.yml` because the project distinguishes between:

- The settings required to process a dataset.
- The experimental configurations used to evaluate the consequences of changing analytical parameters.

Open the file:

```bash
nano config/experiments.yml
```

### 6.1 Understand the baseline

The current experiment registry defines:

```yaml
schema_version: 3
baseline_id: baseline
```

The baseline is the designated reference configuration for comparisons.

Alternative configurations are evaluated relative to this baseline.

The baseline is not necessarily a biologically perfect or universally optimal configuration. It is the consistent reference point used to measure the effects of parameter changes.

### 6.2 DADA2 experiments

The current DADA2 experiment group includes nine configurations:

- One baseline configuration.
- Alternative forward-read maximum expected error settings.
- Alternative reverse-read maximum expected error settings.
- Alternative quality-truncation settings.

The relevant parameters include:

| Parameter | Meaning |
|---|---|
| `max_ee_f` | Maximum expected errors permitted for forward reads |
| `max_ee_r` | Maximum expected errors permitted for reverse reads |
| `trunc_q` | Quality score threshold used for truncation |

These configurations evaluate how changes in read-quality filtering affect ASV recovery.

The DADA2 experiment definitions are distinct from the fixed marker-specific settings in `config.yml`.

### 6.3 ASV filtering experiments

The ASV filtering experiments evaluate alternative abundance, prevalence, sample-read, and negative-control thresholds.

The current configuration includes 16 filtering configurations.

These parameters influence which sequence features are retained or removed after denoising.

The baseline filtering configuration provides the reference against which alternative filtering thresholds are evaluated.

### 6.4 BLAST retrieval experiments

BLAST retrieval experiments evaluate how changing the number of candidate reference sequences retrieved affects downstream taxonomic evidence.

The relevant parameter is:

```text
max_target_seqs
```

Changing retrieval depth can affect the number of candidate alignments available for taxonomic assignment.

These experiments are conducted downstream of the initial DADA2 processing.

### 6.5 Taxonomic assignment experiments

Taxonomic assignment experiments evaluate alternative sequence-matching thresholds, including:

- Minimum sequence identity.
- Minimum query coverage.
- Maximum E-value.

These parameters influence whether a sequence receives a qualifying taxonomic assignment.

A more permissive threshold can retain more candidate assignments, whereas a more stringent threshold can remove weaker matches.

### 6.6 Preserve experiment identifiers

Each experiment must have a unique identifier.

For example:

```yaml
baseline
max_ee_f_001
max_ee_f_003
```

Do not rename an experiment without considering all references to that identifier in the registry, output paths, evaluation scripts, and synthesis modules.

### 6.7 Review the experiment configuration

Before proceeding:

1. Confirm that the baseline exists.
2. Confirm that each experiment has a unique identifier.
3. Confirm that all required parameters are present.
4. Confirm that the intended marker and experiment groups are represented.
5. Confirm that the experiment configuration corresponds to the current pipeline version.

Save and close the file.

---

## 7. Validate the experiment registry

The pipeline generates an experiment registry from `config/experiments.yml`.

The registry provides a structured record of the experiment identifiers and their associated parameter settings.

This is an important checkpoint because downstream evaluation and synthesis depend on consistent experiment definitions.

### 7.1 Generate the registry

From the metabarcoding project root, with Snakemake active:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 1 \
    results/experiments/experiment_registry.tsv
```

**Note:** The exact registry output path should be confirmed against the current `REGISTRY_TSV` definition in `workflow/Snakefile`. If the target is different, use the path declared there rather than assuming the example path.

Alternatively, run the registry rule directly:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 1 \
    --until generate_experiment_registry
```

### 7.2 Inspect the registry outputs

The registry rule generates a set of supporting outputs, including:

- A TSV registry.
- A JSON representation.
- A human-readable validation report.

Inspect the generated files in the registry output directory.

For example:

```bash
find results -path '*experiment*' -type f | sort
```

Review the registry report before continuing.

### 7.3 Confirm the registry

The registry should demonstrate:

- One designated baseline.
- Unique experiment identifiers.
- Valid parameter definitions.
- Consistent experiment groups.
- No conflicting identifiers across experimental categories.

If registry generation fails, correct the experiment configuration before launching sequence processing.

---

## 8. Validate the workflow before execution

Before processing sequencing reads, run a Snakemake dry run.

A dry run builds the workflow dependency graph and reports the jobs that would be executed without running the underlying analytical commands.

Run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --dry-run \
    --printshellcmds
```

### 8.1 Review the dry-run output

Confirm that:

- The configuration files are read successfully.
- The experiment registry can be generated.
- The metadata file is found.
- The raw FASTQ directory is found.
- Paired-end reads are recognized.
- Required reference files are available.
- The workflow rules are loaded successfully.
- The expected processing stages appear in the job graph.

The dry run may show many downstream jobs because the default target represents the full workflow.

This is expected.

**Do not remove `--dry-run` from the default command yet.**

The purpose of this step is to verify the workflow definition, not to launch all experimental analyses.

### 8.2 Review job counts

The dry run should report job counts for the complete default target.

These counts can be substantial because the pipeline contains multiple experimental dimensions.

Do not interpret the full default job count as the number of jobs required for the initial core processing stage.

The next sections explicitly restrict execution to individual processing rules.

---

## 9. Stage 1: Core sequence processing

The first execution stage processes raw reads and produces the initial DADA2 sequence outputs.

The intended sequence is:

```text
prepare_samples
       |
       v
import_paired_end
       |
       v
cutadapt
       |
       v
dada2_denoise
       |
       v
export_dada2
```

Each command below is a separate checkpoint.

The `--until` option tells Snakemake to execute the dependencies required to reach the specified rule, without proceeding to downstream rules outside that target.

This allows the user to inspect the outputs after each processing stage.

### 9.1 Stage 1A: Prepare samples and sequencing manifest

The first rule is:

```text
prepare_samples
```

It prepares the sequencing manifest and associated metadata files used by QIIME 2.

Run a dry run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until prepare_samples \
    --dry-run
```

Review the job graph.

If the graph is correct, execute:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until prepare_samples
```

Expected outputs include:

```text
results/preparation/manifest.tsv
results/preparation/metadata.tsv
results/preparation/samples.tsv
```

Inspect them:

```bash
ls -lh results/preparation/
```

Inspect the manifest:

```bash
head -n 10 results/preparation/manifest.tsv
```

Inspect the prepared metadata:

```bash
head -n 10 results/preparation/metadata.tsv
```

Confirm that the expected sample identifiers and paired-end file paths are represented.

**Checkpoint:** Do not proceed until the manifest and prepared metadata correspond to the intended sequencing dataset.

### 9.2 Stage 1B: Import paired-end sequencing data

The next rule is:

```text
import_paired_end
```

This imports the paired-end sequencing reads into QIIME 2.

Run a dry run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until import_paired_end \
    --dry-run
```

If the expected input and output paths are correct, execute:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until import_paired_end
```

Expected primary output:

```text
results/imported/demux.qza
```

Inspect the file:

```bash
ls -lh results/imported/
```

A QIIME 2 artifact should be produced.

To inspect the artifact:

```bash
conda run -n rachis-qiime2-2026.4 \
    qiime tools peek results/imported/demux.qza
```

This confirms that the artifact is readable by QIIME 2.

**Checkpoint:** Confirm that the import artifact exists and can be inspected before proceeding to primer trimming.

### 9.3 Stage 1C: Primer trimming with Cutadapt

The next rule is:

```text
cutadapt
```

Cutadapt identifies and removes the marker-specific primer sequences from the reads.

The current workflow processes the configured markers using their respective primer settings.

Run a dry run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until cutadapt \
    --dry-run
```

Review the planned jobs and confirm that the expected markers are included.

Execute:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until cutadapt
```

The resulting artifacts are written beneath the Cutadapt results directory.

Inspect the generated outputs:

```bash
find results -maxdepth 4 -type f | grep cutadapt | sort
```

Inspect the corresponding logs:

```bash
find logs -type f | sort
```

Review the Cutadapt logs for:

- Number of input reads.
- Number of reads with recognized primers.
- Number of reads retained.
- Number of reads discarded.
- Evidence of unexpected primer-matching behavior.

The expected results should be biologically plausible for the selected marker and primer pair.

A large discrepancy between markers or unexpectedly low primer recovery should be investigated before proceeding.

**Checkpoint:** Confirm that the expected marker-specific trimmed reads have been generated and that Cutadapt logs do not indicate an unexpected failure.

### 9.4 Stage 1D: DADA2 denoising

The next rule is:

```text
dada2_denoise
```

DADA2 performs quality filtering, error-model learning, denoising, paired-read merging, and chimera removal.

It produces:

- A feature table.
- Representative ASV sequences.
- Denoising statistics.

The current experimental design contains nine DADA2 configurations, including the baseline and alternative quality-filtering settings.

Across the two markers, this represents up to 18 marker/configuration combinations.

This is a deliberate and relatively contained first experimental stage. It is not the much larger downstream filtering and taxonomy factorial analysis.

Run a dry run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until dada2_denoise \
    --dry-run
```

Inspect the planned DADA2 jobs.

Confirm that:

- Both intended markers are represented.
- The expected DADA2 configurations are represented.
- The baseline configuration is included.
- The input paths point to the Cutadapt outputs.
- No unexpected experimental categories are being launched.

Execute:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until dada2_denoise
```

DADA2 can be computationally intensive, particularly when processing many samples or large sequencing datasets.

Monitor the terminal output and logs.

### 9.4.1 Inspect DADA2 outputs

The expected output structure is:

```text
results/dada2/
├── COI/
│   ├── baseline/
│   ├── max_ee_f_001/
│   └── ...
│
└── ND1/
    ├── baseline/
    ├── max_ee_f_001/
    └── ...
```

Each configuration should contain its corresponding QIIME 2 artifacts:

```text
table.qza
rep-seqs.qza
denoising-stats.qza
```

List the generated files:

```bash
find results/dada2 -type f | sort
```

Count the feature tables:

```bash
find results/dada2 -name 'table.qza' | wc -l
```

Count the representative sequence artifacts:

```bash
find results/dada2 -name 'rep-seqs.qza' | wc -l
```

Count the denoising statistics artifacts:

```bash
find results/dada2 -name 'denoising-stats.qza' | wc -l
```

The expected counts for the current nine-configuration, two-marker design are:

| Artifact | Expected count |
|---|---:|
| Feature tables | 18 |
| Representative sequence artifacts | 18 |
| Denoising statistics artifacts | 18 |

These counts assume all configured marker/configuration combinations are enabled and complete.

### 9.4.2 Inspect baseline DADA2 results

Inspect the baseline feature table:

```bash
conda run -n rachis-qiime2-2026.4 \
    qiime tools peek results/dada2/COI/baseline/table.qza
```

Inspect representative sequences:

```bash
conda run -n rachis-qiime2-2026.4 \
    qiime tools peek results/dada2/COI/baseline/rep-seqs.qza
```

Inspect denoising statistics:

```bash
conda run -n rachis-qiime2-2026.4 \
    qiime tools peek results/dada2/COI/baseline/denoising-stats.qza
```

Repeat for ND1.

For interactive review, export or visualize the QIIME 2 artifacts using the appropriate QIIME 2 visualization commands.

The purpose of this checkpoint is to confirm that the artifacts exist and are readable, not to make final decisions about ASV filtering or taxonomy.

**Checkpoint:** Confirm that the baseline and alternative DADA2 outputs are present and that the denoising statistics are plausible before exporting them.

### 9.5 Stage 1E: Export DADA2 outputs

The final core-processing rule is:

```text
export_dada2
```

This rule exports the DADA2 artifacts into standard formats that can be used by downstream scripts and analysis modules.

The exported files include:

- Feature tables in TSV format.
- Representative sequences in FASTA format.
- Denoising statistics in TSV format.

Run a dry run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until export_dada2 \
    --dry-run
```

Review the planned jobs.

If the expected DADA2 artifacts are available, execute:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until export_dada2
```

### 9.5.1 Inspect exported outputs

The expected export directory structure is:

```text
results/exports/dada2/
├── COI/
│   ├── baseline/
│   │   ├── feature-table/
│   │   │   └── feature-table.tsv
│   │   ├── rep-seqs/
│   │   │   └── dna-sequences.fasta
│   │   └── denoising-stats.tsv
│   └── ...
│
└── ND1/
    ├── baseline/
    └── ...
```

List the exported files:

```bash
find results/exports/dada2 -type f | sort
```

Count the feature tables:

```bash
find results/exports/dada2 -name 'feature-table.tsv' | wc -l
```

Count the representative sequence FASTA files:

```bash
find results/exports/dada2 -name 'dna-sequences.fasta' | wc -l
```

Count the denoising statistics files:

```bash
find results/exports/dada2 -name 'denoising-stats.tsv' | wc -l
```

For the current design, each category should contain 18 files if all marker/configuration combinations completed successfully.

Inspect an exported feature table:

```bash
head -n 10 \
    results/exports/dada2/COI/baseline/feature-table/feature-table.tsv
```

Inspect representative sequences:

```bash
head -n 10 \
    results/exports/dada2/COI/baseline/rep-seqs/dna-sequences.fasta
```

Inspect denoising statistics:

```bash
head -n 10 \
    results/exports/dada2/COI/baseline/denoising-stats.tsv
```

Confirm that:

- Feature tables contain sample columns and ASV rows.
- FASTA files contain representative sequences with identifiers.
- Denoising statistics contain the expected sample-level information.
- Both markers are represented.
- All intended DADA2 configurations have corresponding exports.

---

## 10. Core processing checkpoint: Stop before downstream experiments

**This is the intentional stopping point for the initial pipeline execution.**

At this point, the pipeline has completed:

1. Sample preparation.
2. Paired-end QIIME 2 import.
3. Primer trimming.
4. DADA2 denoising.
5. DADA2 artifact export.

The core sequence-processing outputs are now available for inspection and downstream analysis.

Do not run the full default target yet.

The default target includes additional downstream processing and experimental analyses, including:

- BLAST reference retrieval.
- ASV filtering.
- Taxonomic assignment.
- Taxonomic threshold sensitivity.
- Filtering and taxonomy evaluations.
- Synthesis.
- Visualization.

These stages involve multiple combinations of experimental parameters and can generate thousands of jobs.

### 10.1 Verify that core processing is complete

Run:

```bash
echo "========== PREPARATION =========="
find results/preparation -maxdepth 1 -type f | sort

echo
echo "========== QIIME 2 IMPORT =========="
ls -lh results/imported/

echo
echo "========== DADA2 ARTIFACT COUNTS =========="
printf "Feature tables: "
find results/dada2 -name 'table.qza' | wc -l

printf "Representative sequences: "
find results/dada2 -name 'rep-seqs.qza' | wc -l

printf "Denoising statistics: "
find results/dada2 -name 'denoising-stats.qza' | wc -l

echo
echo "========== DADA2 EXPORT COUNTS =========="
printf "Feature tables: "
find results/exports/dada2 -name 'feature-table.tsv' | wc -l

printf "Representative sequences: "
find results/exports/dada2 -name 'dna-sequences.fasta' | wc -l

printf "Denoising statistics: "
find results/exports/dada2 -name 'denoising-stats.tsv' | wc -l
```

### 10.2 Review logs

The pipeline writes logs under:

```text
logs/
```

List the available logs:

```bash
find logs -type f | sort
```

Review any warnings or failures before proceeding.

A rule completing successfully does not automatically establish that its biological outputs are reasonable.

Review the DADA2 statistics and exported feature tables for unexpected sample loss, low read retention, or other anomalies.

### 10.3 Preserve the core outputs

The following directories contain the core outputs that downstream analyses depend on:

```text
results/preparation/
results/imported/
results/cutadapt/
results/dada2/
results/exports/dada2/
```

Do not delete these directories before downstream processing.

They provide the inputs needed by subsequent BLAST, filtering, taxonomy, evaluation, and synthesis stages.

---

## 11. Stage 2: Downstream experimental analysis

The downstream workflow should be launched only after the core processing outputs have been reviewed.

This stage includes the large parameter evaluation and synthesis framework.

### 11.1 Understand the downstream processing sequence

The broader workflow includes:

1. BLAST retrieval of candidate reference sequences.
2. ASV filtering across alternative abundance and prevalence thresholds.
3. Taxonomic assignment across alternative identity and query-coverage thresholds.
4. Evaluation of DADA2 parameter sensitivity.
5. Evaluation of BLAST retrieval-depth sensitivity.
6. Evaluation of ASV filtering consequences.
7. Evaluation of taxonomic assignment consequences.
8. Synthesis of experimental results.
9. Visualization of parameter effects.

The downstream workflow is designed to quantify the consequences of analytical choices rather than automatically identify a single universally optimal parameter configuration.

### 11.2 Why downstream execution is separated

The experiment design includes multiple combinations of:

- Markers.
- DADA2 configurations.
- Filtering configurations.
- BLAST retrieval configurations.
- Taxonomy configurations.

The combinations multiply quickly.

The current project contains:

- 2 markers.
- 9 DADA2 configurations.
- 16 ASV filtering configurations.
- Multiple BLAST retrieval settings.
- Multiple taxonomy settings.

This produces a large downstream analytical workload.

The separation between core processing and downstream experiments allows users to:

- Verify the initial sequence-processing results.
- Identify problems before launching expensive analyses.
- Confirm that metadata and controls are correct.
- Preserve the core outputs.
- Review computational requirements.
- Schedule downstream analyses deliberately.

### 11.3 Preview downstream job counts

Before launching downstream analyses, use a dry run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --dry-run \
    --printshellcmds
```

This command previews the default target and should not execute the jobs.

Review the job summary carefully. Confirm that the expected downstream rules and job counts are included.

Do not remove `--dry-run` until the full job expansion has been reviewed and the user is ready to proceed.

### 11.4 Launch the remaining downstream analyses

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --printshellcmds
```

This is the full workflow command. Snakemake will evaluate the default target, identify which jobs remain incomplete, and execute the required downstream analyses. Previously completed, up-to-date jobs should not be rerun unnecessarily.

**Do not use this command as the initial test of a new installation or dataset.**

It requests the default target and can initiate the complete downstream analysis.

The appropriate number of cores depends on available memory and CPU resources. Increasing the core count does not guarantee faster execution if memory becomes limiting.

## 12. Monitoring execution

### 12.1 Monitor terminal output

Snakemake reports:

- The current rule.
- Input files.
- Output files.
- Job identifiers.
- Execution status.
- Resource allocation.
- Errors and warnings.

Keep the terminal open while the workflow is running.

### 12.2 Review log files

The workflow stores rule-specific logs under:

```text
logs/
```

Locate logs:

```bash
find logs -type f | sort
```

To inspect the end of a log:

```bash
tail -n 50 path/to/logfile.log
```

To follow a log as it is written:

```bash
tail -f path/to/logfile.log
```

Press `Ctrl + C` to stop following a log. This does not terminate the workflow process running in another terminal.

### 12.3 Interrupting a workflow

If a workflow must be stopped, use:

```text
Ctrl + C
```

Snakemake will attempt to stop active jobs and report the interruption.

Do not immediately delete partially generated outputs.

Snakemake tracks incomplete outputs and can identify jobs that need to be rerun.

After an interrupted run, inspect the project status and logs before restarting.

### 12.4 Resume an interrupted workflow

Once the underlying issue has been corrected, rerun the same command used for the interrupted stage.

For example:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until export_dada2
```

Snakemake will generally skip completed jobs whose outputs remain valid and rerun missing or incomplete jobs.

If Snakemake identifies incomplete outputs, consider:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 10 \
    --until export_dada2 \
    --rerun-incomplete
```

Do not use `--forceall` as a routine restart option. It can cause completed processing steps to be repeated unnecessarily.

---

## 13. Troubleshooting

### 13.1 Incorrect project root

**Symptom:** Snakemake reports that metadata, FASTQ files, or reference files cannot be found.

Check:

```bash
pwd
grep '^base_dir:' config/config.yml
```

The configured project root must point to the directory containing the `config`, `data`, `references`, `resources`, and `workflow` directories.

Correct the path in `config/config.yml` if necessary.

### 13.2 Missing sequencing data

**Symptom:** The workflow reports that no R1 FASTQ files were found.

Check:

```bash
ls -lh data/
```

Confirm that the forward reads use the expected naming convention:

```text
*_R1_001.fastq.gz
```

Confirm that reverse reads use:

```text
*_R2_001.fastq.gz
```

### 13.3 Missing metadata samples

**Symptom:** The workflow reports sample identifiers that are absent from metadata.

Compare:

- FASTQ sample identifiers.
- Metadata sample identifiers.
- Control identifiers in `config.yml`.

Correct the metadata or sample naming issue before rerunning the preparation stage.

### 13.4 Missing QIIME 2 environment

**Symptom:**

```text
EnvironmentNameNotFound
```

Check:

```bash
conda env list
```

Confirm that:

```text
rachis-qiime2-2026.4
```

is present.

Then test:

```bash
conda run -n rachis-qiime2-2026.4 qiime info
```

### 13.5 DADA2 fails

Potential causes include:

- Incorrect primer trimming.
- Insufficient read overlap.
- Incorrect truncation lengths.
- Poor read quality.
- Insufficient memory.
- Missing QIIME 2 plugins.

Inspect the DADA2 log and the upstream Cutadapt outputs.

Do not change several DADA2 parameters simultaneously to suppress an error. Identify the underlying issue first.

### 13.6 Missing reference database files

The COI and ND1 reference databases are stored under:

```text
references/COI_ref/
references/ND1_ref/
```

Check:

```bash
ls -lh references/COI_ref/
ls -lh references/ND1_ref/
```

The reference database files must be present before downstream BLAST execution.

The COI FASTA is stored through Git LFS. If the FASTA contains only a short text pointer instead of sequence records, retrieve it:

```bash
git lfs pull
```

### 13.7 Workflow reports incomplete files

If a job was interrupted, inspect its log and output directory.

Then rerun the relevant stage with:

```bash
--rerun-incomplete
```

Avoid manually deleting entire results directories unless the consequences are understood.

### 13.8 WSL runs out of memory

DADA2 and downstream factorial analyses can require substantial memory.

If the system becomes unresponsive:

- Reduce the Snakemake core allocation.
- Close unnecessary Windows applications.
- Confirm that the project is stored in the Linux filesystem.
- Review the available WSL memory allocation.
- Consider using a workstation or institutional HPC environment for larger datasets.

Do not increase the number of cores when memory is already limiting execution.

---

## 14. Output directory reference

The principal output directories are:

| Directory | Contents |
|---|---|
| `results/preparation/` | Prepared sample manifest and metadata |
| `results/imported/` | Imported QIIME 2 sequencing artifacts |
| `results/cutadapt/` | Marker-specific primer-trimmed data |
| `results/dada2/` | DADA2 feature tables, representative sequences, and statistics |
| `results/exports/dada2/` | Exported TSV and FASTA files |
| `results/blast/` | BLAST reference retrieval outputs |
| `results/filtering/` | ASV filtering results |
| `results/taxonomy/` | Taxonomic assignment outputs |
| `results/evaluation/` | Direct evaluation results |
| `results/synthesis/` | Integrated experimental synthesis outputs |
| `results/visualization/` | Figures illustrating analytical effects |
| `logs/` | Rule-specific execution logs |

Some directories are created only when their corresponding workflow stages are executed.

---

## 15. Glossary of execution terminology

**Core processing**  
The initial sequence-processing stages that prepare sequencing data, import reads, trim primers, denoise sequences, and export DADA2 results.

**Experimental configuration**  
A defined set of analytical parameter values used to evaluate the consequences of changing a processing choice.

**Baseline**  
The designated reference configuration against which alternative parameter settings are compared.

**Factorial analysis**  
An experimental design involving combinations of multiple parameter groups. In this pipeline, combinations of marker, DADA2, filtering, BLAST, and taxonomy settings create a large number of analytical runs.

**Experiment registry**  
A structured record of the experiment identifiers and parameter values defined in `experiments.yml`.

**Rule target**  
A named Snakemake rule or output file requested by the user. Snakemake builds and executes the dependencies needed to produce that target.

**`--until`**  
A Snakemake option that executes the dependencies required to reach a specified rule or file, without proceeding beyond that target.

**Default target**  
The workflow target requested when Snakemake is run without an explicit rule or file target. In this project, the default target requests the full analytical workflow.

**Dry run**  
A preview of the workflow execution plan that does not run the underlying analytical commands.

**Incomplete output**  
An output that Snakemake identifies as having been left unfinished, commonly because a job was interrupted.

**Denoising statistics**  
Sample-level information describing the progression of reads through DADA2 processing, including filtering, denoising, merging, and chimera removal.

**Feature table**  
A table of ASV abundances across samples.

**Representative sequence**  
The nucleotide sequence corresponding to an ASV.

**Export**  
The conversion of QIIME 2 artifacts into standard file formats, such as TSV and FASTA, for downstream processing.

---

## 16. Completion checklist

### Initial project setup

- [ ] Windows PowerShell opens successfully.
- [ ] Ubuntu launches through WSL2.
- [ ] The correct project directory is active.
- [ ] The Snakemake environment is active.
- [ ] Snakemake reports version 9.27.1.
- [ ] The QIIME 2 environment is accessible.

### Input preparation

- [ ] Raw FASTQ files are in `data/`.
- [ ] Forward and reverse reads are paired.
- [ ] FASTQ compression integrity checks pass.
- [ ] Metadata is present in `resources/metadata.tsv`.
- [ ] Metadata identifiers match the sequencing dataset.
- [ ] NTC identifiers are correct.
- [ ] Mock sample identifiers are correct, where applicable.
- [ ] The mock expectation file is present, where applicable.

### Configuration

- [ ] `config/config.yml` has the correct project root.
- [ ] The input data directory is correct.
- [ ] The metadata path is correct.
- [ ] Marker primer sequences are correct.
- [ ] Marker reference database paths are correct.
- [ ] Cutadapt settings are appropriate.
- [ ] Fixed DADA2 settings are appropriate.
- [ ] `config/experiments.yml` contains a valid baseline.
- [ ] Experiment identifiers are unique.
- [ ] The experiment registry validates successfully.

### Core processing

- [ ] The full workflow dry run succeeds.
- [ ] `prepare_samples` completes.
- [ ] The prepared manifest and metadata are inspected.
- [ ] `import_paired_end` completes.
- [ ] The QIIME 2 import artifact is readable.
- [ ] `cutadapt` completes for the intended markers.
- [ ] Cutadapt logs are reviewed.
- [ ] `dada2_denoise` completes for the intended configurations.
- [ ] DADA2 artifacts are present and readable.
- [ ] DADA2 statistics are reviewed.
- [ ] `export_dada2` completes.
- [ ] Exported feature tables and FASTA files are present.
- [ ] Exported outputs are reviewed.

### Downstream analysis

- [ ] Core processing outputs have been verified.
- [ ] Downstream dry-run job counts have been reviewed.
- [ ] Available CPU, memory, and storage are sufficient.
- [ ] The user is ready to launch downstream experimental analyses.

---

## 17. Official references

- **Project GitHub repository:**  
  https://github.com/InvasiveH8ter/usgs-aquatic-biodiversity-pipeline

- **QIIME 2 documentation:**  
  https://docs.qiime2.org/

- **QIIME 2 installation instructions:**  
  https://library.qiime2.org/quickstart/qiime2

- **Snakemake command-line documentation:**  
  https://snakemake.readthedocs.io/en/stable/executing/cli.html

- **DADA2 documentation:**  
  https://benjjneb.github.io/dada2/

- **Cutadapt documentation:**  
  https://cutadapt.readthedocs.io/

- **BLAST documentation:**  
  https://blast.ncbi.nlm.nih.gov/doc/blast-help/

---

**End of draft.**
