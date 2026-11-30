# Modeling Pipeline Startup Guide

This guide describes how to install Conda, create the Python environment required by the aquatic invasive species modeling workflow, register the environment as a Jupyter kernel, configure Google Earth Engine (GEE) noncommercial access, and authenticate the Python Earth Engine API.

The instructions assume a Windows computer using PowerShell.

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

### 1.3 Initialize Conda for PowerShell

After installation:

1. Open the Windows Start menu.
2. Launch **Anaconda Prompt (Miniconda3)**.
3. Initialize Conda for PowerShell:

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

If PowerShell does not recognize the `conda` command, reopen the Anaconda Prompt and repeat the initialization step.

---

## 2. Create the Modeling Environment

The modeling workflow uses a dedicated Conda environment named `workshop_model`.

### 2.1 Create the environment

In PowerShell, run:

```powershell
conda create -n workshop_model -c conda-forge --strict-channel-priority python=3.11 pandas numpy geopandas rasterio fiona shapely affine networkx scikit-learn scipy scikit-gstat gstools pykrige matplotlib seaborn requests pygbif joblib tqdm earthengine-api openpyxl jupyterlab jupyterlab_widgets ipywidgets ipykernel libpysal -y
```

This command creates the environment, installs Python 3.11, and installs the packages required by the predictor preparation and SDM workflows.

Package installation may take several minutes because geospatial packages have compiled dependencies.

### 2.2 Activate the environment

```powershell
conda activate workshop_model
```

Verify the Python version:

```powershell
python --version
```

The output should indicate Python 3.11.

---

## 3. Register the Environment as a Jupyter Kernel

Register the environment as a Jupyter kernel:

```powershell
python -m ipykernel install --user --name workshop_model --display-name "Python (workshop_model)"
```

This makes the environment available as a selectable kernel in Jupyter Notebook and JupyterLab.

When opening a modeling notebook, select:

`Python (workshop_model)`

as the notebook kernel.

Registering the kernel does not automatically execute notebook imports. Each notebook must still execute its initialization/import cell when opened or when its kernel is restarted.

---

## 4. Verify the Environment

With `workshop_model` activated, verify that the required packages can be imported:

```powershell
python -c "import pandas, numpy, geopandas, rasterio, fiona, shapely, sklearn, scipy, skgstat, gstools, pykrige, matplotlib, seaborn, requests, pygbif, joblib, tqdm, ee; print('All modeling and GEE packages imported successfully.')"
```

If the command completes and prints the success message, the primary modeling dependencies are available.

---

## 5. Export the Environment Specification

Navigate to the `modeling/` directory in the local repository. For example:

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

The file should be reviewed and updated as the modeling scripts are finalized.

---

## 6. Register for Google Earth Engine Noncommercial Access

The modeling workflow uses Google Earth Engine to retrieve and process environmental predictor datasets.

Earth Engine requires a Google Cloud project for API access. That project must be registered for either commercial or noncommercial use.

For this workflow, users should request **noncommercial access**, provided their intended use meets Google's eligibility requirements.

Importantly, noncommercial access is associated with a registered Google Cloud project, not simply with having a Google account.

### 6.1 Sign in to Google

1. Open a web browser.
2. Sign in using the Google account you intend to use for the modeling workflow.
3. If you have multiple Google accounts, verify that you are using the correct one before continuing.

Using the same Google account for Earth Engine registration, Cloud project management, and Python authentication will simplify setup.

If you are using an institutional Google account, your organization may restrict Cloud project creation or OAuth configuration. Contact your IT administrator if you encounter those restrictions.

### 6.2 Open the Earth Engine project registration page

Navigate to the official Google Cloud Earth Engine registration page:

[Google Earth Engine Cloud Project Registration](https://console.cloud.google.com/earth-engine)

This page allows you to create a new Google Cloud project or register an existing project for Earth Engine access.

### 6.3 Create a Google Cloud project

If you do not already have a suitable project:

1. Select the option to create a new project.
2. Enter a recognizable project name, such as:

   `Aquatic Invasive Species Modeling`

3. Choose a project ID when prompted.
4. Record the project ID because it will be required later when initializing the Python API.
5. Complete the project creation process.

The project ID is different from the project display name. Use the actual project ID in Python code.

For example:

```python
ee.Initialize(project="aquatic-invasive-species-modeling")
```

The example is illustrative; replace it with the project ID actually assigned to your Google Cloud project.

If you already have a suitable project, you may register that project instead of creating another one.

### 6.4 Select noncommercial access

During Earth Engine project registration:

1. Select **Noncommercial** as the intended use.
2. Complete the noncommercial eligibility questionnaire.
3. Select the project category that accurately describes the work.
4. Provide truthful information about the research purpose, intended users, organizational affiliation, and project activities.
5. Submit the registration.

Google evaluates noncommercial eligibility as part of this process. Do not assume that a project qualifies simply because it is academic, publicly funded, or conducted using publicly available data.

For research and conservation applications, accurately describe the scientific or public-interest objectives and whether the work is being conducted for commercial advantage.

Google may require additional information or verification before approving access.

Official guidance:

[Earth Engine Access and Noncommercial Registration](https://developers.google.com/earth-engine/guides/access)

### 6.5 Select an appropriate noncommercial usage tier

Google introduced a tiered noncommercial compute allocation system in 2026.

The current tiers are:

| Tier | Monthly compute allocation | General eligibility |
|---|---:|---|
| Community | 150 EECU-hours | Verified noncommercial projects |
| Contributor | 1,000 EECU-hours | Verified noncommercial projects with an active billing account |
| Partner | Up to 100,000 EECU-hours | Separate application and approval for qualifying high-impact projects |

The Community Tier is the default for projects that have not selected another tier.

For the Contributor Tier, an active billing account is required, but Earth Engine noncommercial usage itself is not charged. Other Google Cloud services enabled on the project may incur charges.

The Partner Tier is intended for qualifying organizations and research groups undertaking high-impact environmental work, including biodiversity protection, management, and restoration. It requires a separate application and review.

Choose the tier that reflects your anticipated computational needs and eligibility. Do not assume that a particular tier is automatically granted.

For current tier requirements and quota information, consult:

[Earth Engine Noncommercial Tiers](https://developers.google.com/earth-engine/guides/noncommercial_tiers)

### 6.6 Confirm that the Earth Engine API is enabled

The registration workflow may enable the Earth Engine API automatically.

To verify:

1. Open the [Google Cloud Console](https://console.cloud.google.com/).
2. Select your Earth Engine project from the project selector.
3. Navigate to **APIs & Services → Enabled APIs & services**.
4. Confirm that the **Earth Engine API** appears in the list.

If it is not enabled, navigate to the [Earth Engine API page](https://console.cloud.google.com/apis/library/earthengine.googleapis.com), confirm that the correct project is selected, and click **Enable**.

### 6.7 Record the project ID

Keep the following information available:

- Google account used for Earth Engine.
- Google Cloud project name.
- Google Cloud project ID.
- Noncommercial registration status.
- Selected noncommercial tier.

The project ID will be used in the Python initialization code throughout the modeling workflow.

**Important:** Noncommercial projects must be reverified annually under Google's current policy. Monitor the Google Cloud Console and Earth Engine account notifications for verification requests.

---

## 7. Configure Python Earth Engine API Authentication

Installing `earthengine-api` does not automatically authenticate the Python environment.

The Python API uses Google's OAuth 2.0 authentication system to authorize access to Earth Engine. This process generates and stores authentication credentials on the local computer.

You do not need to manually create or copy an API key from the Google Cloud Credentials page for this workflow.

Instead, the Earth Engine Python API provides an authentication process that connects your Google account, Cloud project, and local Python environment.

### 7.1 Launch Jupyter using the modeling environment

Open PowerShell and activate the environment:

```powershell
conda activate workshop_model
```

Navigate to the modeling directory:

```powershell
cd "C:\path\to\usgs-aquatic-biodiversity-pipeline\modeling"
```

Launch JupyterLab:

```powershell
jupyter lab
```

Your browser should open the JupyterLab interface.

Open one of the modeling notebooks or create a temporary notebook for the authentication test.

### 7.2 Select the correct Python kernel

In JupyterLab:

1. Open the notebook.
2. Select the kernel menu.
3. Choose:

   `Python (workshop_model)`

4. Confirm that the notebook is using the correct environment.

### 7.3 Start the Earth Engine authentication process

In a new notebook cell, enter:

```python
import ee

ee.Authenticate(auth_mode="notebook")
```

Run the cell.

The Earth Engine Python API will initiate an OAuth authentication process and provide a link to the Google Notebook Authenticator.

### 7.4 Configure the authentication project

The Notebook Authenticator page will ask you to select a Google Cloud project for authentication.

1. Verify that the correct Google account is displayed.
2. Select the Google Cloud project you created and registered for Earth Engine.
3. If the project is not available, verify that you are signed into the correct Google account and have sufficient project permissions.
4. Click **Generate Token**.

The authentication project can generally be the same project used for Earth Engine operations.

The Notebook Authenticator requires sufficient permissions on the selected authentication project, such as Owner or Editor, or an appropriate combination of IAM roles that includes OAuth Config Editor.

**Important:** Google may report an incompatible OAuth client configuration if the selected project already has an incompatible OAuth setup. If this happens, use a different Cloud project for authentication. The authentication project does not have to be the same as the project used for Earth Engine computations.

### 7.5 Authorize the Google account

After clicking **Generate Token**:

1. Select the Google account you want to authorize.
2. Review the authorization warning.
3. Continue through the authorization process.
4. Review the requested permissions.
5. Approve the authorization.
6. Copy the authorization verification code displayed by Google.
7. Return to the Jupyter notebook.
8. Paste the verification code into the authentication prompt.
9. Submit the code.

The notebook should report that the authorization token was successfully saved.

This completes the initial OAuth authentication process.

The credentials are stored locally and reused by the Earth Engine Python API. Do not copy the credentials into the repository, share them with other users, or commit them to GitHub.

Official documentation:

[Earth Engine Python Authentication and Initialization](https://developers.google.com/earth-engine/guides/auth)

---

## 8. Initialize and Test the Earth Engine Python API

Authentication and initialization are separate operations.

Authentication authorizes the Google account. Initialization connects the Python API to the registered Google Cloud project that will process Earth Engine requests.

### 8.1 Initialize Earth Engine

In a new notebook cell, enter:

```python
import ee

ee.Initialize(
    project="YOUR_GOOGLE_CLOUD_PROJECT_ID"
)
```

Replace `YOUR_GOOGLE_CLOUD_PROJECT_ID` with the actual project ID recorded during registration.

For example:

```python
ee.Initialize(
    project="aquatic-invasive-species-modeling"
)
```

Do not use the example project ID unless it is the actual ID assigned to your project.

### 8.2 Test the connection

Run the following code in a new notebook cell:

```python
import ee

# Initialize Earth Engine.
ee.Initialize(
    project="YOUR_GOOGLE_CLOUD_PROJECT_ID"
)

# Test communication with Earth Engine servers.
message = ee.String(
    "Earth Engine connection successful."
).getInfo()

print(message)
```

If the connection is successful, the notebook should display:

```text
Earth Engine connection successful.
```

This confirms that:

- The Python Earth Engine API is installed.
- Your Google account has been authenticated.
- The Cloud project is accessible.
- The Earth Engine API is enabled.
- Python can communicate with Earth Engine servers.

### 8.3 Understand when authentication needs to be repeated

The initial authentication process generally only needs to be completed once per local user environment.

Afterward, the stored credentials are reused when Earth Engine is initialized.

For subsequent notebook sessions, the initialization cell can generally be limited to:

```python
import ee

ee.Initialize(
    project="YOUR_GOOGLE_CLOUD_PROJECT_ID"
)
```

If credentials expire, become invalid, or need to be replaced, repeat authentication:

```python
ee.Authenticate(
    auth_mode="notebook",
    force=True
)
```

Then initialize Earth Engine again.

---

## 9. Security and Credential Management

Earth Engine authentication credentials provide access to Google account resources and should be treated as sensitive information.

Follow these practices:

- Never upload authentication credentials or OAuth tokens to GitHub.
- Never include personal credentials in notebook cells or project configuration files.
- Do not share the local Earth Engine credentials directory with other users.
- Do not commit credential files, private keys, or authentication configuration files to the repository.
- Keep the Google Cloud project ID in configuration settings rather than embedding personal account information in shared code.
- Use your own Google account when authenticating the Python API.

The Earth Engine Python API stores its credentials outside the project repository, in a local user configuration location.

A user's authentication credentials should not be included in the repository's `modeling_environment.yml` or other shared project files.

For this interactive modeling workflow, user-based OAuth authentication is appropriate. Service accounts are generally intended for unattended applications and automated workloads and are not required for the initial setup described here.

---

## 10. Initial Environment and Earth Engine Setup Complete

At this point:

- Conda is installed and accessible through PowerShell.
- The `workshop_model` environment has been created.
- Required modeling and geospatial packages have been installed.
- The environment is registered as a Jupyter kernel.
- Primary package imports have been verified.
- `modeling_environment.yml` has been exported.
- A Google Cloud project has been created or selected.
- The project has been registered for noncommercial Earth Engine access.
- The Earth Engine API has been enabled.
- The Google account has been authenticated through the Python API.
- The Python client has been initialized with the registered Cloud project.
- A test request to Earth Engine has completed successfully.

The modeling environment and Earth Engine connection are now ready for the environmental predictor preparation and species distribution modeling workflows.

The next steps are to configure the modeling workflow's input data, predictor-generation settings, study area, and output locations before running the notebooks.
