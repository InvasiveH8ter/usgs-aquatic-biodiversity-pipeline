# Getting Started: Windows Installation and Initial Setup

**Project:** USGS Aquatic Biodiversity Pipeline — eDNA Metabarcoding  
**Document status:** Draft  
**Intended audience:** Researchers and students setting up the metabarcoding workflow on a Windows PC  
**Operating system:** Windows 10/11 with Windows Subsystem for Linux 2 (WSL2)  
**Execution environment:** Ubuntu on WSL2, Conda, QIIME 2, and Snakemake

---

## 1. Purpose and scope

This guide walks through the initial software installation and configuration needed to prepare a Windows PC to run the eDNA metabarcoding pipeline.

It assumes the user is starting with a Windows computer and has not previously installed the required bioinformatics software.

By the end of this guide, you should be able to:

1. Install and configure Windows Subsystem for Linux 2 (WSL2).
2. Install Docker Desktop and enable its WSL2 integration.
3. Install Conda inside the WSL2 Linux environment.
4. Create the separate Conda environments required by the pipeline.
5. Install and verify QIIME 2 and Snakemake.
6. Download the project repository and its Git LFS reference files.
7. Prepare the project directory and identify where sequencing data belong.
8. Open Windows PowerShell and launch the Linux environment.
9. Initialize the pipeline configuration and perform an initial Snakemake dry run.

This guide covers software setup and initial workflow validation. Detailed instructions for preparing a new sequencing dataset, editing metadata, modifying experimental parameters, and executing the complete analytical workflow will be provided in the subsequent pipeline setup and execution guide.

> **Important:** The current pipeline uses Conda-managed environments directly within WSL2. Docker Desktop is installed and configured as part of the intended software environment, but the current committed Snakefile does not invoke Docker to execute its rules. Do not assume that installing Docker alone installs QIIME 2 or makes the workflow executable.

## 2. Understanding the software environment

The pipeline uses several software components that perform different functions.

| Software | Purpose |
|---|---|
| Windows | Host operating system |
| WSL2 | Provides a Linux environment within Windows |
| Ubuntu | Linux distribution used to run the workflow |
| Docker Desktop | Installs and manages the Docker container runtime, integrated with WSL2 |
| Conda | Creates and manages isolated software environments |
| QIIME 2 | Performs sequence-processing and amplicon analysis operations |
| DADA2 | Performs sequence denoising and ASV inference |
| Cutadapt | Removes primer sequences from sequencing reads |
| BLAST+ | Compares representative sequences against reference databases |
| Snakemake | Coordinates workflow rules, dependencies, and execution |
| Python | Runs supporting validation, evaluation, synthesis, and visualization scripts |

### 2.1 Why use WSL2?

QIIME 2 is designed primarily for Linux and macOS environments. Windows users should therefore run QIIME 2 through WSL2 rather than attempting to install the Linux bioinformatics environment directly into Windows.

WSL2 provides a Linux kernel and allows Linux software to run alongside normal Windows applications.

For this project, the recommended arrangement is:

- Windows manages the desktop and terminal applications.
- WSL2 provides the Linux operating environment.
- Ubuntu runs Conda and the pipeline.
- Conda maintains separate environments for Snakemake and QIIME 2.
- Docker Desktop provides a configured container runtime and WSL2 integration.

### 2.2 Two separate Conda environments

The workflow intentionally uses separate Conda environments.

**Snakemake environment**

Environment name:

`snakemake`

This environment provides Snakemake and the Python packages used by the pipeline's supporting scripts. It also needs access to the BLAST+ command-line executable (`blastn`).

**QIIME 2 environment**

Environment name:

`rachis-qiime2-2026.4`

This environment contains QIIME 2 and its associated plugins, including DADA2 and Cutadapt.

The workflow invokes QIIME 2 using:

```bash
conda run --no-capture-output -n rachis-qiime2-2026.4 qiime
```

This allows Snakemake to remain active in its own environment while invoking QIIME 2 from the separate environment when necessary.

Do not install Snakemake into the QIIME 2 environment or attempt to combine the two environments unless the workflow's software configuration is deliberately revised.

---

## 3. Install Windows Subsystem for Linux 2

### 3.1 Open Windows PowerShell

1. Open the Windows Start menu.
2. Search for **PowerShell**.
3. Right-click Windows PowerShell.
4. Select **Run as administrator**.

The terminal should display a PowerShell prompt.

### 3.2 Install WSL2 and Ubuntu

Enter:

```powershell
wsl --install -d Ubuntu-24.04
```

This installs WSL and the Ubuntu 24.04 Linux distribution.

If Windows indicates that WSL is already installed, update it instead:

```powershell
wsl --update
```

Restart Windows if requested.

### 3.3 Verify the installation

After restarting, open PowerShell and enter:

```powershell
wsl --status
```

Then:

```powershell
wsl --list --verbose
```

You should see Ubuntu listed with version `2`.

For example:

```text
  NAME              STATE           VERSION
* Ubuntu-24.04      Stopped         2
```

If Ubuntu is listed as version 1, convert it:

```powershell
wsl --set-version Ubuntu-24.04 2
```

Set WSL2 as the default for future Linux distributions:

```powershell
wsl --set-default-version 2
```

### 3.4 Complete the Ubuntu first-time setup

Open Ubuntu from the Windows Start menu.

The first time Ubuntu launches, it will ask you to create:

- A Linux username
- A Linux password

These are Linux account credentials. They do not need to match your Windows or GitHub credentials.

When entering the Linux password, the terminal will not display the characters. This is normal.

Once setup is complete, you should see a Linux prompt similar to:

```text
yourusername@computername:~$
```

You are now working inside Ubuntu rather than Windows PowerShell.

Update Ubuntu:

```bash
sudo apt update
sudo apt upgrade -y
```

Install basic utilities and Git:

```bash
sudo apt install -y \
    curl \
    wget \
    git \
    git-lfs \
    build-essential
```

Verify Git:

```bash
git --version
```

Verify Git LFS:

```bash
git lfs version
```

---

## 4. Install Docker Desktop

Docker Desktop provides the Docker engine and graphical interface used to manage containers on Windows.

### 4.1 Download Docker Desktop

Visit:

https://www.docker.com/products/docker-desktop/

Download the Windows installer appropriate for your computer.

Run the installer and follow the installation prompts.

When offered the option, select the **WSL 2 backend**.

Restart Windows if requested.

### 4.2 Start Docker Desktop

1. Open Docker Desktop from the Windows Start menu.
2. Accept the applicable terms.
3. Allow Docker Desktop to complete its initial startup.
4. Wait until the application indicates that the Docker engine is running.

### 4.3 Enable WSL2 integration

In Docker Desktop:

1. Open **Settings**.
2. Select **General**.
3. Verify that **Use the WSL 2 based engine** is enabled.
4. Select **Resources → WSL Integration**.
5. Enable integration for your Ubuntu distribution.
6. Select **Apply & Restart** if prompted.

This makes Docker commands available from the Ubuntu terminal.

### 4.4 Verify Docker from Ubuntu

Return to the Ubuntu terminal and enter:

```bash
docker version
```

The output should include both a client and server section.

Next, test the Docker installation:

```bash
docker run --rm hello-world
```

Docker should download and execute a small test container and display a successful installation message.

If this works, Docker Desktop and WSL2 integration are functioning.

**Note:** Docker is not currently the execution mechanism used by the committed Snakefile. This test verifies Docker's installation and WSL2 integration; it does not run the metabarcoding workflow.

---

## 5. Install Conda inside Ubuntu

Conda must be installed inside the WSL2 Ubuntu environment. Installing Conda only in Windows does not provide the Linux environment required by this workflow.

This guide uses Miniforge, a Conda distribution maintained by the conda-forge community.

### 5.1 Download Miniforge

In the Ubuntu terminal, enter:

```bash
cd ~

curl -L -o Miniforge3.sh \
    https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
```

This downloads the Linux x86-64 installer.

Run the installer:

```bash
bash Miniforge3.sh
```

Follow the installation prompts.

Recommended choices:

- Review and accept the license.
- Use the default installation location in your Linux home directory.
- Allow the installer to initialize Conda for your shell.

At the end of installation, close and reopen the Ubuntu terminal.

Alternatively, initialize the Bash shell manually:

```bash
~/miniforge3/bin/conda init bash
```

Then reload the shell:

```bash
source ~/.bashrc
```

### 5.2 Verify Conda

Enter:

```bash
conda --version
```

The command should return the installed Conda version.

Update Conda:

```bash
conda update -n base -c conda-forge conda -y
```

Confirm that Conda is accessible:

```bash
conda info
```

The output should identify the Linux platform and the active Conda installation.

---

## 6. Install the QIIME 2 environment

The current pipeline is configured to use QIIME 2 release 2026.4.

The environment name must match the name specified in the workflow:

`rachis-qiime2-2026.4`

### 6.1 Create the QIIME 2 environment

Run:

```bash
conda env create \
    --name rachis-qiime2-2026.4 \
    --file https://raw.githubusercontent.com/qiime2/distributions/dev/2026.4/qiime2/released/rachis-qiime2-linux-64-conda.yml
```

This installs the QIIME 2 distribution and its associated dependencies.

Installation may take some time because QIIME 2 includes numerous scientific and bioinformatics packages.

Allow Conda to finish resolving and installing the environment.

### 6.2 Verify QIIME 2

Run:

```bash
conda run -n rachis-qiime2-2026.4 qiime info
```

The output should identify QIIME 2 and its installed plugins.

You can also activate the environment interactively:

```bash
conda activate rachis-qiime2-2026.4
```

Then:

```bash
qiime info
```

When finished testing, return to the base environment:

```bash
conda deactivate
```

### 6.3 Confirm the environment exists

```bash
conda env list
```

You should see:

```text
rachis-qiime2-2026.4
```

---

## 7. Install the Snakemake environment

Snakemake controls the order in which pipeline operations are performed and determines which outputs need to be created or updated.

The current tested workflow uses Snakemake 9.27.1.

### 7.1 Create the environment

Create a separate environment containing Snakemake and the supporting Python packages:

```bash
conda create \
    --name snakemake \
    --channel conda-forge \
    --channel bioconda \
    python=3.14 \
    snakemake=9.27.1 \
    pandas \
    numpy \
    matplotlib \
    pyyaml \
    blast \
    -y
```

This installs:

- Snakemake
- Python
- pandas
- NumPy
- Matplotlib
- PyYAML
- BLAST+

The `blast` package provides the `blastn` executable used by the workflow's BLAST rules.

**Dependency note:** This is the initial environment specification for the draft. Before publishing the walkthrough as a fully reproducible installation recipe, the complete Python import requirements should be checked against every workflow script and captured in a versioned environment file.

### 7.2 Activate Snakemake

```bash
conda activate snakemake
```

Your terminal prompt should now begin with:

```text
(snakemake)
```

### 7.3 Verify Snakemake

```bash
snakemake --version
```

Expected version:

```text
9.27.1
```

Verify Python:

```bash
python --version
```

Verify the supporting packages:

```bash
python -c "import pandas, numpy, matplotlib, yaml; print('Python dependencies available')"
```

Verify BLAST:

```bash
blastn -version
```

### 7.4 Verify both environments

Run:

```bash
conda env list
```

At this point, you should have at least:

```text
base
snakemake
rachis-qiime2-2026.4
```

The `snakemake` environment should be active.

---

## 8. Download the GitHub repository

### 8.1 Create a project directory

For best performance, store the working project inside the Linux filesystem rather than under the Windows-mounted `/mnt/c` directory.

For example:

```bash
mkdir -p ~/projects
cd ~/projects
```

### 8.2 Clone the repository

Run:

```bash
git clone \
    https://github.com/InvasiveH8ter/usgs-aquatic-biodiversity-pipeline.git
```

Enter the repository:

```bash
cd usgs-aquatic-biodiversity-pipeline
```

The repository contains two independent projects:

```text
usgs-aquatic-biodiversity-pipeline/
│
├── README.md
├── LICENSE
│
├── metabarcoding/
│   ├── README.md
│   ├── config/
│   ├── references/
│   ├── resources/
│   └── workflow/
│
└── modeling/
```

The metabarcoding workflow is located in:

```text
metabarcoding/
```

Navigate into it:

```bash
cd metabarcoding
```

### 8.3 Download Git LFS reference files

The COI reference FASTA is stored using Git Large File Storage (LFS).

After cloning, initialize Git LFS and retrieve the large file:

```bash
git lfs install
git lfs pull
```

Verify the LFS-tracked file:

```bash
git lfs ls-files
```

The COI reference FASTA should appear in the output.

Check that the file is a real FASTA rather than an unexpanded Git LFS pointer:

```bash
head -n 1 references/COI_ref/COI.fasta
```

The first line should begin with a FASTA header character (`>`).

The reference database index files are also included in the repository. They should be present in their respective reference directories.

---

## 9. Prepare the metabarcoding project directory

### 9.1 Understand the directory structure

The metabarcoding project uses the following layout:

```text
metabarcoding/
│
├── .gitattributes
├── .gitignore
│
├── config/
│   ├── config.yml
│   └── experiments.yml
│
├── references/
│   ├── COI_ref/
│   └── ND1_ref/
│
├── resources/
│   ├── metadata.tsv
│   └── mock_expected.tsv
│
├── data/
│
├── workflow/
│   ├── Snakefile
│   ├── rules/
│   └── scripts/
│
├── results/
└── logs/
```

Some directories, including `data/`, `results/`, and `logs/`, are created or populated locally and are not necessarily present in a fresh GitHub checkout.

### 9.2 Create the sequencing data directory

The raw sequencing files are not distributed through the GitHub repository.

Create the input directory:

```bash
mkdir -p data
```

Copy or transfer your paired-end FASTQ files into this directory.

The current workflow expects paired-end filenames ending in:

```text
_R1_001.fastq.gz
_R2_001.fastq.gz
```

Each forward-read file must have a matching reverse-read file.

For example:

```text
data/
├── Sample01_R1_001.fastq.gz
├── Sample01_R2_001.fastq.gz
├── Sample02_R1_001.fastq.gz
└── Sample02_R2_001.fastq.gz
```

Do not rename sequencing files without also considering the sample identifiers and metadata requirements.

The next pipeline setup guide will explain how to prepare and validate metadata and sequencing inputs for a new study.

### 9.3 Confirm the working directory

Run:

```bash
pwd
```

This should display the absolute Linux path to the `metabarcoding` directory.

For example:

```text
/home/yourusername/projects/usgs-aquatic-biodiversity-pipeline/metabarcoding
```

Keep this path available for the next step.

---

## 10. Initialize the pipeline configuration

The main configuration file is:

```text
config/config.yml
```

It defines the project directory, input data location, metadata file, marker-specific settings, and control sample identifiers.

### 10.1 Set the project root

Open the configuration file:

```bash
nano config/config.yml
```

Find:

```yaml
base_dir: /qiime2_project
```

Change the value to the actual absolute Linux path displayed by `pwd` in the previous section.

For example:

```yaml
base_dir: /home/yourusername/projects/usgs-aquatic-biodiversity-pipeline/metabarcoding
```

The path must point to the `metabarcoding` directory—not the parent repository directory and not the `workflow` directory.

Save and close the file.

In Nano:

- Press `Ctrl + O` to save.
- Press `Enter` to confirm the filename.
- Press `Ctrl + X` to exit.

Verify the setting:

```bash
grep '^base_dir:' config/config.yml
```

### 10.2 Understand the experiment configuration

The second configuration file is:

```text
config/experiments.yml
```

It defines the experimental baseline and the alternative parameter configurations evaluated by the pipeline.

The configuration includes experiments for:

- DADA2 denoising parameters
- ASV abundance and prevalence filtering
- Negative-control filtering
- BLAST reference retrieval depth
- Taxonomic assignment thresholds
- Replicate evaluation

Do not modify the experimental configuration simply to make the software install. Its settings represent the analytical design of the current project.

Dataset-specific adjustments and custom experimental designs are covered in the subsequent pipeline setup guide.

---

## 11. Open Windows PowerShell and launch Ubuntu

Once the software and project files are installed, the normal startup procedure is straightforward.

### 11.1 Open PowerShell

1. Open the Windows Start menu.
2. Search for **Windows PowerShell**.
3. Open PowerShell normally; administrator privileges are not required for routine workflow execution.

### 11.2 Start Ubuntu

From PowerShell, enter:

```powershell
wsl -d Ubuntu-24.04
```

The terminal should switch into the Ubuntu Linux environment.

### 11.3 Navigate to the project

Use the Linux path established earlier.

For example:

```bash
cd ~/projects/usgs-aquatic-biodiversity-pipeline/metabarcoding
```

Confirm:

```bash
pwd
```

### 11.4 Activate the Snakemake environment

```bash
conda activate snakemake
```

The prompt should now show:

```text
(snakemake)
```

This is the environment from which Snakemake should be launched.

Do not activate the QIIME 2 environment as a replacement for the Snakemake environment. The workflow calls QIIME 2 from its own environment when needed.

---

## 12. Verify the installation before running the workflow

Perform these checks before attempting a complete pipeline run.

### 12.1 Verify the project files

```bash
ls
```

You should see:

```text
config
references
resources
workflow
data
```

The `data` directory should contain your sequencing files.

### 12.2 Verify the QIIME 2 environment

```bash
conda run -n rachis-qiime2-2026.4 qiime info
```

This confirms that Snakemake will be able to invoke the configured QIIME 2 environment.

### 12.3 Verify BLAST

```bash
blastn -version
```

The command should return the installed BLAST+ version.

### 12.4 Verify Snakemake

```bash
snakemake --version
```

The expected version for the tested environment is:

```text
9.27.1
```

### 12.5 Verify the project configuration

```bash
grep -E '^(base_dir|fastq_subdir|metadata|experiments_config|threads):' \
    config/config.yml
```

Confirm that:

- `base_dir` points to the correct project directory.
- `fastq_subdir` is `data`.
- `metadata` points to `resources/metadata.tsv`.
- `experiments_config` points to `config/experiments.yml`.

---

## 13. Perform the first Snakemake dry run

A dry run is the recommended first test of the workflow.

It checks the workflow configuration, identifies required inputs, builds the dependency graph, and reports the jobs that would be executed.

**A dry run does not process sequencing reads or create the analytical outputs.**

From the `metabarcoding` directory, with the `snakemake` environment active, run:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 4 \
    --dry-run
```

Snakemake should:

1. Read `config/config.yml`.
2. Read `config/experiments.yml`.
3. Validate the marker configurations.
4. Validate the sequencing input paths and paired-end filenames.
5. Validate the experiment definitions.
6. Build the workflow dependency graph.
7. Report the jobs required to produce the requested workflow outputs.

The current project includes multiple parameter experiments and downstream evaluation, synthesis, and visualization stages. Consequently, the full workflow may produce a large job graph.

This is expected.

### 13.1 What constitutes a successful dry run?

A successful dry run should complete without:

- Missing configuration files
- Invalid YAML configuration
- Missing marker definitions
- Missing reference database paths
- Missing sequencing input files
- Unmatched paired-end reads
- Invalid experiment identifiers
- Missing workflow scripts or rule files

The final output should report the job statistics and conclude without a Snakemake error.

### 13.2 If the dry run succeeds

The software environment and workflow initialization are ready for the next stage.

At this point, do not immediately launch the entire workflow unless the sequencing inputs, metadata, reference files, and experimental configuration have been reviewed.

The next guide will cover:

- Dataset-specific metadata preparation
- FASTQ and sample-ID validation
- Negative controls and mock communities
- Marker-specific configuration
- Reference database verification
- Initial preparation and import steps
- QIIME 2 visualization checks
- Full Snakemake execution
- Monitoring logs and results

---

## 14. Troubleshooting

This section describes common installation and environment problems encountered when running Linux-based bioinformatics software through Windows.

### 14.1 PowerShell cannot find WSL

**Possible message:**

```text
'wsl' is not recognized as an internal or external command
```

**Potential causes:**

- WSL has not been installed.
- Windows has not been restarted after installation.
- Required Windows features are disabled.
- Windows is not up to date.

**Suggested steps:**

Open PowerShell as administrator:

```powershell
wsl --install
```

If WSL is already installed:

```powershell
wsl --update
```

Restart Windows and verify:

```powershell
wsl --status
```

### 14.2 Ubuntu opens but Conda is not recognized

**Possible message:**

```text
conda: command not found
```

**Potential causes:**

- Conda was installed in Windows rather than inside WSL.
- Conda was not initialized for Bash.
- The terminal was not restarted after installation.

**Suggested steps:**

Inside Ubuntu:

```bash
~/miniforge3/bin/conda init bash
```

Then:

```bash
source ~/.bashrc
```

Close and reopen Ubuntu if necessary.

Verify:

```bash
conda --version
```

### 14.3 Conda activation does not work

**Possible message:**

```text
CondaError: Run 'conda init' before 'conda activate'
```

Initialize Bash:

```bash
conda init bash
```

Reload the shell:

```bash
source ~/.bashrc
```

Then activate:

```bash
conda activate snakemake
```

### 14.4 Docker commands are unavailable inside Ubuntu

**Possible message:**

```text
docker: command not found
```

**Potential causes:**

- Docker Desktop is not running.
- WSL integration is disabled for Ubuntu.
- Docker Desktop is configured to use a different backend.
- WSL was running before Docker Desktop was installed or updated.

**Suggested steps:**

1. Open Docker Desktop in Windows.
2. Confirm that the engine is running.
3. Open Settings → General.
4. Confirm that the WSL2 backend is enabled.
5. Open Settings → Resources → WSL Integration.
6. Enable the Ubuntu distribution.

From PowerShell, restart WSL:

```powershell
wsl --shutdown
```

Reopen Ubuntu and test:

```bash
docker version
```

### 14.5 Docker Desktop reports that WSL is outdated

Update WSL from PowerShell:

```powershell
wsl --update
```

Then:

```powershell
wsl --shutdown
```

Restart Docker Desktop.

Verify:

```powershell
wsl --status
```

Docker Desktop requires a sufficiently recent WSL2 installation. Consult the current Docker Desktop requirements if the problem persists.

### 14.6 Conda cannot solve the QIIME 2 environment

**Possible symptoms:**

- Package conflicts
- Dependency resolution failures
- Unsatisfiable environment specifications
- Download errors

**Suggested steps:**

First, verify the Linux platform:

```bash
uname -m
```

The expected architecture for the environment file in this guide is:

```text
x86_64
```

Update Conda:

```bash
conda update -n base -c conda-forge conda -y
```

Verify the environment URL and retry the installation command.

Avoid installing unrelated packages into the QIIME 2 environment. QIIME 2 has a large, interdependent set of scientific dependencies, and manually changing them can introduce compatibility problems.

### 14.7 Snakemake reports that the QIIME 2 environment does not exist

**Possible message:**

```text
EnvironmentNameNotFound:
Could not find conda environment: rachis-qiime2-2026.4
```

Check the environment list:

```bash
conda env list
```

The required environment name is:

```text
rachis-qiime2-2026.4
```

If it is missing, create it using the installation command in Section 6.

Do not substitute an older environment such as `qiime2-amplicon-2025.4` without updating and testing the workflow configuration.

### 14.8 Snakemake reports that BLAST is unavailable

**Possible message:**

```text
blastn: command not found
```

Activate the Snakemake environment:

```bash
conda activate snakemake
```

Check:

```bash
which blastn
blastn -version
```

If BLAST is missing, install it into the Snakemake environment:

```bash
conda install -n snakemake \
    -c conda-forge \
    -c bioconda \
    blast \
    -y
```

The current BLAST rules call `blastn` directly, so the executable must be available in the environment used to launch Snakemake.

### 14.9 Snakemake reports that no FASTQ files were found

**Possible message:**

```text
No R1 FASTQ files found
```

Check that the files are inside:

```text
metabarcoding/data/
```

The current workflow searches for forward reads matching:

```text
*_R1_001.fastq.gz
```

Each forward-read file must have a matching reverse-read file ending in:

```text
_R2_001.fastq.gz
```

Check the contents:

```bash
ls -lh data/
```

Also confirm that the `fastq_subdir` setting in `config/config.yml` is:

```yaml
fastq_subdir: data
```

### 14.10 Snakemake reports that a paired reverse read is missing

The workflow expects matching forward and reverse files.

For example:

```text
Sample01_R1_001.fastq.gz
Sample01_R2_001.fastq.gz
```

Check:

- Both files are present.
- The sample prefixes match exactly.
- The read suffixes are correct.
- File extensions are not accidentally duplicated, such as `.fastq.gz.gz`.

### 14.11 The workflow cannot find the metadata file

Check:

```bash
ls -lh resources/metadata.tsv
```

Then inspect the configuration:

```bash
grep '^metadata:' config/config.yml
```

The expected relative path is:

```yaml
metadata: resources/metadata.tsv
```

The metadata file must be located relative to the configured project root.

### 14.12 WSL performance is slow

For large sequencing datasets, file location can significantly affect performance.

Recommended practices:

- Keep the project inside the Linux filesystem, such as `/home/yourusername/projects/`.
- Avoid running the workflow directly from `/mnt/c/`.
- Avoid opening or editing large FASTQ files using Windows applications while the workflow is processing them.
- Close unnecessary applications when performing memory-intensive steps.
- Use a reasonable number of Snakemake cores rather than assigning every available CPU thread immediately.

The initial dry run can use:

```bash
--cores 4
```

The appropriate number of cores for actual sequence processing depends on the computer's available CPU and memory resources.

### 14.13 WSL or Docker becomes unresponsive

If WSL or Docker Desktop stops responding:

1. Close active workflow terminals.
2. Open PowerShell.
3. Run:

```powershell
wsl --shutdown
```

4. Restart Docker Desktop.
5. Reopen Ubuntu.
6. Check the Conda environments:

```bash
conda env list
```

7. Return to the project directory and reactivate Snakemake.

Do not delete the WSL distribution or Conda environments as an initial troubleshooting step. These actions can remove installed software and locally stored project data.

### 14.14 Snakemake reports an error during the dry run

A dry-run error usually indicates a problem with configuration, input files, workflow paths, or missing dependencies.

Start by confirming the current directory:

```bash
pwd
```

It should be the `metabarcoding` project root.

Confirm that Snakemake is active:

```bash
conda activate snakemake
snakemake --version
```

Confirm that the QIIME 2 environment is accessible:

```bash
conda run -n rachis-qiime2-2026.4 qiime info
```

Then rerun the dry run and retain the complete terminal output.

For more detailed diagnostics, use:

```bash
snakemake \
    --snakefile workflow/Snakefile \
    --cores 4 \
    --dry-run \
    --printshellcmds
```

Do not delete results or modify configuration parameters simply to suppress an error. Identify the underlying issue first.

---

## 15. Glossary

### 15.1 Software and workflow terminology

**Conda**  
A package and environment manager used to install software and maintain separate computational environments.

**Conda environment**  
An isolated collection of software packages and dependencies. This project uses separate environments for Snakemake and QIIME 2 to avoid dependency conflicts.

**Docker**  
A platform for packaging and running software in containers. Docker Desktop provides Docker functionality on Windows.

**Docker container**  
An isolated execution environment containing software and its dependencies.

**WSL2 (Windows Subsystem for Linux 2)**  
A Windows feature that provides a Linux kernel and allows Linux distributions, such as Ubuntu, to run on a Windows computer.

**Ubuntu**  
A Linux distribution used here as the operating environment for Conda, QIIME 2, and Snakemake.

**PowerShell**  
A Windows command-line shell used to launch WSL2, manage Windows components, and execute Windows commands.

**Terminal**  
A text-based interface used to interact with an operating system through commands.

**Snakemake**  
A workflow management system that defines analytical steps as rules, tracks input and output dependencies, and determines which jobs need to run.

**Snakefile**  
The main Snakemake workflow definition. This project's main Snakefile is located at `workflow/Snakefile`.

**Rule**  
An individual Snakemake instruction describing a processing task, its inputs, outputs, and execution commands.

**Dependency**  
A software package, file, or preceding processing step required for another operation to execute successfully.

**Dry run**  
A test execution in which Snakemake builds the workflow dependency graph and reports planned jobs without executing the analytical commands.

**Workflow DAG (directed acyclic graph)**  
A representation of the processing tasks and their dependencies. Snakemake uses this graph to determine the order of operations.

**Git**  
A version-control system used to download, track, and manage changes to the pipeline's source code.

**Git LFS (Git Large File Storage)**  
An extension to Git that manages large files separately from ordinary Git objects. The COI reference FASTA is stored using Git LFS.

### 15.2 QIIME 2 terminology

**QIIME 2**  
A bioinformatics platform for microbiome and marker-gene analysis. It provides standardized tools for sequence processing, quality control, feature-table analysis, taxonomic analysis, and visualization.

**QIIME 2 artifact (`.qza`)**  
A data object containing biological data and associated provenance information. Artifacts are used to pass data between QIIME 2 operations.

**QIIME 2 visualization (`.qzv`)**  
An interactive visualization file that can be opened using the QIIME 2 View website or compatible visualization tools.

**Provenance**  
Information describing how a QIIME 2 artifact was generated, including the actions and parameters used during processing.

**Plugin**  
A collection of related methods and visualizations that extend QIIME 2 functionality. DADA2, Cutadapt, and taxonomy tools are accessed through QIIME 2 plugins.

**Demultiplexing**  
The process of assigning sequencing reads to individual samples. In this project, sequencing data are provided as sample-specific paired-end FASTQ files, so the workflow imports them using a sample manifest.

**Manifest**  
A tabular file that tells QIIME 2 where the forward and reverse FASTQ files for each sample are located.

**Metadata**  
A tabular description of samples and their associated characteristics. QIIME 2 uses metadata to identify and organize sample information.

**Feature table**  
A table containing the abundance of sequence features across samples. Rows represent features, columns represent samples, and values represent observed sequence counts.

**Representative sequences**  
The nucleotide sequences associated with the features in a feature table. These sequences are used for downstream sequence comparison and taxonomic assignment.

**DADA2**  
A sequence-denoising method used to infer amplicon sequence variants from raw sequencing reads.

**Cutadapt**  
A sequence-processing program used to identify and remove primer sequences from sequencing reads.

**QIIME 2 import**  
The process of converting external sequencing data, such as FASTQ files, into QIIME 2 artifacts.

**QIIME 2 export**  
The process of extracting data from QIIME 2 artifacts into external formats for downstream processing or analysis.

### 15.3 Metabarcoding and molecular ecology terminology

**Environmental DNA (eDNA)**  
Genetic material collected from environmental samples, such as water, sediment, or soil, rather than directly from an organism.

**Metabarcoding**  
The use of DNA amplification and sequencing to identify multiple taxa within an environmental or mixed-organism sample.

**Marker gene**  
A selected genetic region amplified to provide information about the organisms represented in a sample.

**COI (cytochrome c oxidase subunit I)**  
A mitochondrial gene commonly used as a DNA barcode for animal identification.

**ND1 (NADH dehydrogenase subunit 1)**  
A mitochondrial gene used as a genetic marker for identifying and comparing organisms.

**Primer**  
A short DNA sequence used to initiate amplification of a target genetic region during PCR.

**Primer trimming**  
The removal of primer sequences from sequencing reads before downstream sequence analysis.

**Paired-end sequencing**  
A sequencing method in which both ends of a DNA fragment are sequenced, generating forward (R1) and reverse (R2) reads.

**FASTQ**  
A sequencing file format containing nucleotide sequences and associated per-base quality scores.

**Phred quality score**  
A numerical representation of the estimated probability that a nucleotide call is incorrect. Higher scores indicate greater confidence in the base call.

**Denoising**  
The process of distinguishing true biological sequence variation from errors introduced during PCR amplification and sequencing.

**ASV (amplicon sequence variant)**  
A unique inferred DNA sequence identified after denoising. ASVs provide sequence-level resolution rather than grouping sequences into arbitrary similarity clusters.

**Read**  
An individual DNA sequence produced by a sequencing instrument.

**Read abundance**  
The number of sequencing reads associated with a particular sequence feature or sample.

**Chimera**  
An artificial DNA sequence formed when incomplete PCR products combine during amplification. Chimeras can be mistaken for biological sequences if not removed.

**Filtering**  
The removal of sequence features that do not meet defined abundance, prevalence, or control-based criteria.

**Prevalence**  
The number or proportion of samples in which a sequence feature is detected.

**NTC (no-template control)**  
A negative PCR control containing no biological DNA template. It helps identify contamination introduced during laboratory processing.

**Mock community**  
A sample containing a known mixture of organisms or DNA sequences. It provides a reference for evaluating whether expected biological sequences are recovered.

**BLAST (Basic Local Alignment Search Tool)**  
A sequence-comparison program used to identify similar sequences in a reference database.

**Reference database**  
A collection of previously characterized DNA sequences used to compare and identify newly observed sequences.

**Taxonomic assignment**  
The process of associating a sequence with a biological classification, such as a family, genus, or species, using reference-sequence evidence.

**Sequence identity**  
The percentage of aligned nucleotide positions that are identical between two sequences.

**Query coverage**  
The percentage of the query sequence included in a sequence alignment.

**E-value (expect value)**  
A BLAST statistic estimating the number of alignments with a similar score expected by chance. Lower E-values generally indicate stronger sequence similarity evidence.

**Taxonomic rank**  
A hierarchical level of biological classification, such as domain, phylum, class, order, family, genus, or species.

**Baseline configuration**  
The designated reference set of analytical parameters against which alternative experimental configurations are compared.

**Parameter sensitivity analysis**  
An evaluation of how changing analytical settings affects sequence recovery, filtering, taxonomic assignment, and downstream results.

**Reference coverage**  
The degree to which the reference database represents the organisms or taxa that may be present in the study samples.

---

## 16. Completion checklist

Before proceeding to the pipeline execution guide, confirm that the following items are complete.

- [ ] WSL2 is installed and Ubuntu launches successfully.
- [ ] Ubuntu is running under WSL version 2.
- [ ] Docker Desktop is installed and running.
- [ ] Docker Desktop WSL integration is enabled for Ubuntu.
- [ ] `docker run --rm hello-world` completes successfully.
- [ ] Conda is installed inside Ubuntu.
- [ ] The `rachis-qiime2-2026.4` environment exists.
- [ ] `qiime info` runs successfully.
- [ ] The `snakemake` environment exists.
- [ ] Snakemake reports version 9.27.1.
- [ ] `blastn -version` runs successfully.
- [ ] The GitHub repository has been cloned inside the Linux filesystem.
- [ ] Git LFS reference files have been downloaded.
- [ ] The `metabarcoding/data/` directory has been created.
- [ ] The project root in `config/config.yml` has been updated.
- [ ] Metadata and sequencing input files have been prepared.
- [ ] The first Snakemake dry run completes successfully.

Once these checks are complete, the computer is prepared for the next stage: validating a study's inputs and executing the metabarcoding workflow.

---

## 17. Official software references

- **QIIME 2 installation:** https://library.qiime2.org/quickstart/qiime2
- **QIIME 2 documentation:** https://docs.qiime2.org/
- **Miniforge installation:** https://github.com/conda-forge/miniforge
- **Conda documentation:** https://docs.conda.io/
- **WSL installation:** https://learn.microsoft.com/windows/wsl/install
- **Docker Desktop installation:** https://docs.docker.com/desktop/setup/install/windows-install/
- **Docker Desktop WSL2 integration:** https://docs.docker.com/desktop/features/wsl/
- **Snakemake documentation:** https://snakemake.readthedocs.io/
- **Git LFS documentation:** https://git-lfs.com/
- **Project repository:** https://github.com/InvasiveH8ter/usgs-aquatic-biodiversity-pipeline
