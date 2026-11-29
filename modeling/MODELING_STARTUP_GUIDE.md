# Modeling Pipeline Startup Guide

This guide describes how to install Conda, create the Python environment required by the aquatic invasive species modeling workflow, register the environment as a Jupyter kernel, and export its dependency specification.

The modeling workflow uses Python for geospatial data processing, environmental predictor preparation, geostatistical analysis, and species distribution modeling. Google Earth Engine (GEE) is accessed through its Python API.

The instructions below assume a Windows computer using PowerShell.

---

## 1. Install Conda

Conda manages Python installations, packages, and isolated environments. The modeling workflow uses a dedicated environment so its dependencies remain separate from other Python projects.

### 1.1 Download the installer

For this project, use **Miniconda**, a lightweight Conda distribution.

1. Visit the official [Miniconda download page](https://www.anaconda.com/download).
2. Locate the Miniconda download options.
3. Select the Windows installer for **64-bit Windows (x86_64)**.
4. Download the installer.

Alternatively, consult the official [Conda installation documentation](https://docs.conda.io/projects/conda/en/stable/user-guide/install/).

### 1.2 Install Miniconda

1. Locate the downloaded `.exe` installer and double-click it.
2. Follow the installation prompts.
3. Select **Just Me** when asked about the installation type.
4. Accept the default installation location unless you have a specific reason to change it.
5. Leave the option to add Miniconda to the system PATH unchecked.
6. Do not register Miniconda's Python installation as the system-wide default Python.
7. Complete the installation.

Using the default installation settings helps avoid conflicts with other Python installations and applications.

### 1.3 Initialize Conda for PowerShell

After installation:

1. Open the Windows Start menu.
2. Launch **Anaconda Prompt (Miniconda3)**.
3. Initialize Conda for PowerShell by running:

```powershell
conda init powershell
```

4. Close the Anaconda Prompt.
5. Close any open PowerShell windows.
6. Open a new PowerShell window.

Verify that Conda is available:

```powershell
conda --version
```

You should see the installed Conda version.

If PowerShell does not recognize the `conda` command, reopen the Anaconda Prompt and repeat the initialization step. Consult the [official Windows installation instructions](https://docs.conda.io/projects/conda/en/stable/user-guide/install/windows.html) if needed.

---

## 2. Create the Modeling Environment

The modeling workflow uses a dedicated Conda environment named `workshop_model`.

The environment is built with Python 3.11 and packages for:

- Tabular and numerical data processing
- Geospatial vector and raster operations
- Spatial statistics and interpolation
- Machine learning and species distribution modeling
- Visualization
- GBIF data access
- Google Earth Engine API access
- Jupyter Notebook execution

### 2.1 Create the environment

In PowerShell, run:

```powershell
conda create -n workshop_model -c conda-forge --strict-channel-priority python=3.11 pandas numpy geopandas rasterio fiona shapely affine networkx scikit-learn scipy scikit-gstat gstools pykrige matplotlib seaborn requests pygbif joblib tqdm earthengine-api jupyterlab ipykernel -y
```

This command:

- Creates an environment named `workshop_model`.
- Installs Python 3.11.
- Installs the packages required by the predictor preparation and SDM workflows.
- Uses the `conda-forge` package channel.
- Applies strict channel priority to help maintain package compatibility.

Package installation may take several minutes, particularly because geospatial packages have compiled dependencies.

### 2.2 Activate the environment

After Conda finishes installing the packages, activate the new environment:

```powershell
conda activate workshop_model
```

The PowerShell prompt should now display `(workshop_model)`.

Verify the Python version:

```powershell
python --version
```

The output should indicate Python 3.11.

---

## 3. Register the Environment as a Jupyter Kernel

The modeling notebooks must use the `workshop_model` environment to access the installed packages.

Register the environment as a Jupyter kernel:

```powershell
python -m ipykernel install --user --name workshop_model --display-name "Python (workshop_model)"
```

This makes the environment available as a selectable kernel in Jupyter Notebook and JupyterLab.

**Important:** Registering a kernel does not automatically execute notebook imports. Each notebook must still execute its initialization/import cell when opened or when its kernel is restarted.

When opening a modeling notebook, select:

`Python (workshop_model)`

as the notebook kernel.

---

## 4. Verify the Environment

Before proceeding, verify that the required packages can be imported successfully.

With `workshop_model` still activated, run:

```powershell
python -c "import pandas, numpy, geopandas, rasterio, fiona, shapely, sklearn, scipy, skgstat, gstools, pykrige, matplotlib, seaborn, requests, pygbif, joblib, tqdm, ee; print('All modeling and GEE packages imported successfully.')"
```

If the command completes and prints the success message, the primary modeling dependencies are available.

If an import fails, note the package name and error message before proceeding. Do not assume the environment is ready until the required imports work.

---

## 5. Export the Environment Specification

Once the environment has been created and verified, export its package specification.

First, navigate to the `modeling/` directory in the local repository. For example:

```powershell
cd "C:\path\to\usgs-aquatic-biodiversity-pipeline\modeling"
```

Replace the example path with the actual location of your cloned repository.

With `workshop_model` activated, run:

```powershell
conda env export --from-history > modeling_environment.yml
```

This creates `modeling_environment.yml` in the current directory.

The `--from-history` option exports the packages explicitly requested when creating or modifying the environment rather than listing every transitive dependency installed automatically by Conda.

This produces a more readable environment specification that can be used to recreate the primary package environment on another computer.

**Important:** The exported file records the environment's requested dependencies, not a guarantee that every future package resolution will produce identical versions. The file should be reviewed and updated as the modeling scripts are finalized.

---

## 6. Initial Setup Complete

At this point:

- Conda is installed and accessible through PowerShell.
- The `workshop_model` environment has been created.
- The required modeling and geospatial packages have been installed.
- The environment is registered as a Jupyter kernel.
- The primary package imports have been verified.
- `modeling_environment.yml` has been exported.

The next setup steps will cover Google Earth Engine account registration and noncommercial access requirements, Earth Engine API authentication, and configuring Jupyter notebooks to use the authenticated account.

These steps are documented separately because installing the Earth Engine Python API does not itself register an account or authenticate access to Earth Engine.
