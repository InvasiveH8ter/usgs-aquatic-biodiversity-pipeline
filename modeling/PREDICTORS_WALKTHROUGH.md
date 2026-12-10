# Predictors Walkthrough

## Overview

This document describes the predictor-generation workflow used to prepare spatial datasets for aquatic invasive species (AIS) distribution and risk modeling.

Predictor development is organized into three independent Python notebooks. Each notebook generates a distinct group of environmental, ecological, or accessibility predictors. This modular structure allows each predictor group to be developed, executed, evaluated, and updated independently before the resulting datasets are integrated for model development.

The three predictor notebooks are:

1. `rsd_predictors.ipynb`
2. `biodiversity_distance_predictors.ipynb`
3. `water_chemistry_predictors.ipynb`

Although the notebooks operate independently, the recommended execution order is:

1. **Remote sensing predictors:** Generate remotely sensed environmental and habitat predictors.
2. **Biodiversity and distance predictors:** Generate ecological, accessibility, and dispersal-related predictors.
3. **Water-quality predictors:** Generate water-chemistry predictors from available observations and spatial interpolation.

Following the completion of the three Python workflows, their spatial raster outputs are uploaded to Google Earth Engine (GEE), where they are standardized, combined, and exported as the final predictor image for modeling.

This final integration stage is documented separately in `GEE_INTEGRATION.md`.

---

## 1. Predictor Workflow Architecture

### 1.1 Three independent predictor groups

Each notebook addresses a different set of potential drivers of AIS establishment, persistence, and spread.

| Recommended order | Notebook | Predictor group | Primary purpose |
|---|---|---|---|
| 1 | `rsd_predictors.ipynb` | Remote sensing | Generate environmental and habitat predictors from remotely sensed imagery using Google Earth Engine |
| 2 | `biodiversity_distance_predictors.ipynb` | Biodiversity and distance | Characterize ecological communities, lake characteristics, accessibility, and spatial relationships to potential invasion sources |
| 3 | `water_chemistry_predictors.ipynb` | Water quality | Generate lake-level water-chemistry predictors using available observations and spatial interpolation |

Each branch should be independently executable and should retain its own intermediate and final outputs.

The recommended order provides a consistent progression through the predictor-generation workflow, but it does not mean that the notebooks are computationally dependent on one another. Each notebook should use its own required inputs and produce its own outputs.

This separation has several advantages:

- Individual predictor groups can be updated without rerunning unrelated workflows.
- Data sources and processing decisions remain traceable to their respective notebooks.
- Intermediate outputs can be inspected and validated independently.
- New predictors can be incorporated without restructuring the entire workflow.
- The final GEE integration stage can focus on validation, standardization, and combining predictor images rather than repeating predictor-generation analyses.

### 1.2 Shared data conventions

Although the notebooks operate independently, their outputs should follow a common set of conventions.

**Lake identifiers**

The primary identifier used to associate records across predictor datasets is `dow_join`.

Lake identifiers should be stored as strings, preserving the expected eight-character format. This avoids losing leading zeros and prevents inconsistent joins between datasets.

**Lake-level tables**

Where predictors are represented as tabular data, the intended output is one record per lake, with `dow_join` identifying each record.

Before integration, each table should be checked for:

- Unique lake identifiers.
- Consistent identifier formatting.
- Unexpected duplicate records.
- Missing values.
- Appropriate numeric or categorical data types.
- Descriptive predictor column names.

Missing predictor values should remain missing rather than being automatically replaced with zero. A missing observation is not necessarily evidence of an absence or a zero-valued environmental condition.

**Spatial outputs**

Some predictors are inherently spatial and are therefore exported as raster datasets rather than only as tabular lake-level values.

GeoTIFFs should use a consistent projected coordinate reference system, spatial extent, pixel resolution, and NoData convention appropriate to the modeling region. These properties are particularly important when the individual predictor groups are combined in GEE for spatial modeling.

---

## 2. Notebook 1: Remote Sensing Predictors

**Notebook:** `rsd_predictors.ipynb`

### 2.1 Purpose

The remote sensing notebook generates environmental and habitat predictors using remotely sensed data accessed through the Google Earth Engine (GEE) Python API.

Remote sensing provides spatially consistent information about lake conditions and surrounding environments, including characteristics that may vary seasonally or annually.

The notebook is intended to provide a dedicated workflow for retrieving, processing, summarizing, and exporting remotely sensed predictors.

### 2.2 General workflow

The remote sensing workflow includes the following major stages:

1. Initialize and authenticate the Google Earth Engine Python API.
2. Load the lake spatial dataset and establish the study-area boundaries.
3. Identify the appropriate satellite imagery and derived environmental datasets.
4. Apply spatial, temporal, and quality filters.
5. Calculate relevant remote sensing indices or environmental measurements.
6. Summarize the resulting information at the lake level or generate spatial predictor images, as appropriate.
7. Export the resulting predictor datasets.
8. Validate lake identifiers, spatial coverage, and missing values.

The notebook should retain its own intermediate datasets and exported outputs so that remote sensing predictors can be regenerated independently.

### 2.3 Output conventions

Lake-level summaries should use `dow_join` and contain one record per lake.

Where a predictor is better represented spatially, the notebook may also export GeoTIFF files using the same general spatial conventions established across the predictor workflow.

The exported remote sensing products will subsequently be uploaded to GEE and incorporated into the final predictor image.

Specific remote sensing datasets, temporal summaries, and predictor variables should be documented alongside their corresponding processing steps in the notebook.

### 2.4 Remote sensing predictor exports

The notebook's final outputs should be retained as independent branch products.

Before proceeding to the next predictor notebook, verify that the expected raster and tabular outputs have been generated and that the exported datasets are available in their designated output directories.

**Next step:** Proceed to the biodiversity and distance predictor notebook.

---

## 3. Notebook 2: Biodiversity and Distance Predictors

**Notebook:** `biodiversity_distance_predictors.ipynb`

### 3.0 Required external dataset: Minnesota boater movement model

The biodiversity and distance predictor workflow requires the Minnesota boater movement model dataset used to characterize watercraft movement and connectivity among waterbodies. This dataset is associated with the Minnesota Aquatic Invasive Species Research Center (MAISRC) and the research supporting the AIS Explorer platform.

**The dataset must be downloaded manually before running the notebook.**

Download the dataset archive from the University of Minnesota repository:

[Download the Minnesota boater movement model dataset (ZIP)](https://conservancy.umn.edu/bitstreams/96c81504-00ff-482d-b21e-72fa4320d110/download)

After downloading:

1. Extract the ZIP archive.
2. Locate the `boat_dict_all` directory containing the boat movement dictionary files.
3. Place the complete `boat_dict_all` directory inside the project's `resources` directory.
4. Verify that the directory contains the required files, named `boat_dict0.txt` through `boat_dict19.txt`.

The expected directory structure is:

```text
resources/
└── boat_dict_all/
    ├── boat_dict0.txt
    ├── boat_dict1.txt
    ├── boat_dict2.txt
    ├── ...
    └── boat_dict19.txt
```

The notebook accesses these files using the configured `resources_path` and loads the appropriate dictionary file during processing.

**Important:** The `boat_dict_all` directory is not included in this GitHub repository because of its size. Users must download the dataset independently from the University of Minnesota repository. Keep the extracted files locally; do not commit them to the project repository.

This external dataset supports the watercraft movement and accessibility components of the biodiversity and distance predictor workflow.

### 3.1 Purpose

The biodiversity and distance notebook develops predictors describing the ecological characteristics of lakes and their potential connectivity to AIS introduction and dispersal pathways.

This branch combines biological observations, lake-level attributes, and spatial relationships to characterize factors that may influence invasion risk.

The general predictor categories include:

- **Biodiversity:** Fish community composition, species richness, diversity, and ecological community characteristics.
- **Ecological characteristics:** Community traits and other lake-level biological attributes that may influence establishment or persistence.
- **Habitat and lake characteristics:** Relevant lake-level environmental and physical attributes.
- **Accessibility:** Spatial relationships to boat access points, roads, and other potential human-mediated introduction pathways.
- **Distance to invasion sources:** Spatial relationships to known infested waterbodies and associated transportation or dispersal networks.

The notebook is intended to produce both lake-level predictor datasets and spatial predictor rasters, depending on the nature of the predictor.

### 3.2 Biodiversity and ecological predictors

Biological datasets are processed into lake-level summaries using the common lake identifier, `dow_join`.

For example, fish community information can be summarized into predictors such as:

- Fish species richness.
- Fish community diversity.
- Gamefish richness.
- Trophic-role diversity.
- Primary-diet diversity.
- Feeding-guild diversity.

These summaries provide ecological context for evaluating whether differences in lake communities are associated with AIS occurrence or invasion risk.

Where multiple observations exist for a lake, the notebook should resolve those records into a consistent lake-level representation before the data are passed to the integration stage.

Duplicate records should be investigated rather than automatically removed. Identical duplicate records may reflect repeated source observations, whereas conflicting records may indicate differences in sampling or data processing that require additional consideration.

### 3.3 Accessibility and distance predictors

The distance component characterizes spatial relationships that may facilitate the introduction or spread of AIS.

Potential predictor categories include:

- Distance to boat ramps or other water-access locations.
- Distance to roads and transportation infrastructure.
- Distance to known infested waterbodies.
- Distance through connected stream networks to potential invasion sources.

These predictors are intended to represent different potential mechanisms of introduction and dispersal. Straight-line distance and network-based distance should not be treated as interchangeable measurements.

Where appropriate, distance measurements are transformed into relative risk surfaces so that the resulting raster values can be used alongside other spatial predictors.

### 3.4 Stream-network distance to invasion sources

One of the spatial predictors developed in this notebook estimates the distance from lakes to known infested source lakes through the mapped stream network.

The workflow uses three primary spatial inputs:

1. Stream and river hydrography.
2. Lake risk polygons containing an `infested` attribute.
3. Lake geometries used to calculate lake centroids and assign lake-level distances.

The lake risk polygon dataset is the authoritative source for identifying infested lakes. The `infested` field is expected to contain numeric binary values:

- `1` = infested lake.
- `0` = uninfested lake.

NAS occurrence points may be retained as reference or validation data, but the current stream-network implementation uses the infested lake polygons to identify its Dijkstra source locations.

#### Stream-network processing

The stream network is converted into a sparse graph representation.

Stream vertices are used as graph nodes, and consecutive vertices are connected by weighted edges representing stream-segment distances.

The resulting graph is stored as a SciPy sparse adjacency matrix. This avoids the substantial memory overhead associated with constructing a large network using a conventional Python graph representation.

Infested lake centroids are then snapped to nearby stream-network vertices. A multi-source Dijkstra calculation determines the shortest network distance from the source vertices to all reachable stream vertices.

The resulting vertex distances are assigned to lake centroids using the nearest stream-network vertex.

This produces a lake-level stream-network distance measurement for each lake that can be reached through the constructed graph.

**Important methodological distinction:** This calculation represents a network-distance proxy based on snapped lake centroids and stream vertices. It does not explicitly establish a hydrologic connection between each lake shoreline and the stream network. Consequently, the resulting distance should be interpreted as a measure of proximity through the mapped stream network, rather than a fully verified hydrologic travel distance.

#### Stream-distance raster generation

The lake-level distances are converted into a spatial raster.

The current implementation:

- Uses the `infested` field to identify known infested lakes.
- Uses finite network distances to identify lakes reachable from the source network.
- Normalizes distance values into a relative risk surface.
- Assigns higher relative risk to shorter distances.
- Assigns a value of `1.0` to known infested lake polygons.
- Preserves disconnected or unreachable uninfested lakes as NoData rather than treating them as zero-distance observations.

The raster is therefore a relative distance-based risk predictor, not a probability of invasion.

The current stream-distance raster export is named:

`{state}_dist_to_src_river_{taxon}.tif`

The raster band is identified as:

`Stream_Distance_Risk`

The implementation also exports supporting GeoPackage datasets containing the calculated stream-vertex distances and lake-level distances, along with JSON metadata describing the raster output.

### 3.5 Biodiversity and distance predictor exports

The notebook exports spatial predictor datasets as GeoTIFF files for subsequent use in the modeling workflow.

The biodiversity and distance predictor raster exports include the stream-network distance-to-source raster and other distance predictor outputs, including road-distance surfaces.

The road-distance raster naming convention currently used is:

`{state}_road_distance_{taxon}.tif`

The lake-level biological and ecological summaries are retained as tabular outputs so that they can be incorporated into the later lake-level predictor integration workflow.

**Output checkpoint:** Verify that the expected biodiversity, accessibility, and distance predictor outputs have been generated. Retain the GeoTIFFs, tabular summaries, and supporting files as independent branch products.

**Next step:** Proceed to the water-quality predictor notebook.

---

## 4. Notebook 3: Water-Quality Predictors

**Notebook:** `water_chemistry_predictors.ipynb`

### 4.1 Purpose

The water-chemistry notebook develops lake-level chemical and water-quality predictors from available monitoring and observational datasets.

Water chemistry can influence the suitability of lakes for AIS establishment and persistence. This notebook is intended to transform available water-quality observations into spatially consistent predictor datasets suitable for integration with the other predictor groups.

### 4.2 General workflow

The water-chemistry workflow includes the following major stages:

1. Retrieve and organize the available water-chemistry observations.
2. Standardize lake identifiers and sampling locations.
3. Inspect observation dates, sampling frequency, and variable availability.
4. Identify the appropriate water-chemistry variables for modeling.
5. Address repeated observations and temporal variation.
6. Develop spatial interpolation procedures where appropriate.
7. Generate lake-level estimates or summaries.
8. Export and validate the resulting predictor datasets.

Interpolation methods should account for the spatial distribution and availability of observations. Predictions should not be interpreted as direct measurements where no corresponding sample exists.

### 4.3 Output conventions

The primary output will be a lake-level predictor table using `dow_join`.

The table should preserve missing values where observations or reliable interpolated estimates are unavailable.

Additional spatial outputs may be generated where they are useful for representing the underlying water-chemistry variables.

Specific interpolation methods, predictor variables, and export formats should be documented alongside their corresponding processing steps in the notebook.

### 4.4 Water-quality predictor exports

The notebook's final outputs should be retained as independent branch products.

Before proceeding to GEE integration, verify that the expected water-quality predictor outputs have been generated and that their spatial or tabular formats are compatible with the intended integration workflow.

**Output checkpoint:** The three Python predictor branches should now have generated their respective final outputs.

**Next step:** Proceed to the GEE upload and formatting workflow described in `GEE_INTEGRATION.md`.

---

## 5. GEE Integration and Final Predictor Export

The three Python notebooks generate independent predictor products. Their spatial raster outputs are subsequently brought together in Google Earth Engine to produce the final predictor image used for AIS distribution and risk modeling.

This is a separate workflow stage from Python predictor generation and is documented in:

**`GEE_INTEGRATION.md` — GEE Upload, Integration, and Predictor Export Guide**

The GEE integration guide provides instructions for:

1. Preparing the final GeoTIFF outputs from each Python predictor notebook.
2. Uploading the generated predictor rasters to the user's Google Earth Engine Assets.
3. Organizing and referencing the uploaded image assets.
4. Loading the remote sensing, biodiversity/distance, invasive-species, and water-quality predictor images.
5. Standardizing raster band names to a consistent set of predictor names.
6. Combining the individual predictor images into a single multiband predictor image.
7. Clipping the resulting image to the appropriate training-state boundary.
8. Exporting the final predictor stack to Google Earth Engine Assets or Google Drive.

The guide also includes the JavaScript code used to rename raster bands, assemble the final predictor image, and configure the export.

**Important:** The Python predictor notebooks and the GEE integration script serve different purposes. The Python notebooks generate the individual predictor products; the GEE script prepares and combines those products into the final multiband image. Users should complete the three Python workflows and verify their outputs before beginning the GEE integration process.

---

## 6. Integration and Validation Considerations

The integration process should not repeat the scientific processing performed in the individual notebooks. Instead, it should validate the outputs and combine them into a consistent modeling dataset.

For lake-level tabular outputs, integration will be responsible for:

1. Identifying the final output from each predictor branch.
2. Validating the `dow_join` identifier.
3. Checking for duplicate lake records.
4. Comparing lake coverage across predictor groups.
5. Identifying missing predictor values.
6. Merging compatible lake-level predictor tables.
7. Validating the final integrated dataset.
8. Preparing the predictor datasets for subsequent modeling and evaluation.

For spatial raster outputs, the GEE integration workflow should verify:

- Compatible coordinate reference systems.
- Appropriate spatial extent and coverage.
- Consistent pixel resolution and alignment.
- Appropriate data types.
- Correct band names and band order.
- Consistent NoData and masking behavior.
- Preservation of meaningful differences between measured, modeled, and relative-risk predictors.

Importantly, the integration process should preserve the distinction between measured observations, derived lake-level summaries, interpolated estimates, and relative spatial risk surfaces. These variables represent different types of information and should remain interpretable throughout model development.

---

## 7. Current Development Status

The predictor workflow is being developed incrementally, with each notebook treated as an independent component.

| Component | Current status |
|---|---|
| Remote sensing predictors | Development underway |
| Biodiversity and ecological predictors | Development underway |
| Accessibility and distance predictors | Development underway |
| Stream-network distance to invasion sources | Implemented and raster exported |
| Biodiversity and distance GeoTIFF exports | Generated |
| Water-quality predictors | Development underway |
| GEE upload and asset organization | Documentation to be completed |
| GEE predictor integration and band formatting | Documentation and script to be completed |
| Final multiband predictor export | Pending |
| Final model-ready predictor dataset | Pending |

### Recommended execution sequence

The recommended sequence for completing the predictor-generation and integration workflow is:

1. Complete the remote sensing predictor notebook and retain its final outputs.
2. Complete and validate the biodiversity and distance predictor notebook.
3. Complete the water-quality predictor notebook and retain its final outputs.
4. Follow `GEE_INTEGRATION.md` to upload the generated rasters and organize the corresponding Earth Engine assets.
5. Run the GEE integration script to standardize band names and assemble the final predictor image.
6. Export and validate the final multiband predictor stack.
7. Proceed to downstream model development and evaluation.

---

## 8. Reproducibility and Documentation

Each notebook should contain sufficient documentation for another user to understand and reproduce its processing steps.

At a minimum, each notebook should document:

- Required input datasets and their sources.
- Required Python packages and external services.
- Expected input file formats and identifier fields.
- Processing and transformation methods.
- Important parameter choices.
- Intermediate outputs.
- Final exported datasets.
- Known limitations and assumptions.

Where possible, notebook execution should be organized into clearly labeled sections, with input paths and user-adjustable parameters defined near the beginning of the notebook.

The three predictor branches should remain independently executable, and their outputs should be retained so that changes to one predictor group do not require unnecessary regeneration of the others.

The GEE integration guide should similarly document the required image assets, user-adjustable configuration settings, band-name conventions, and export destinations.

The ultimate goal is a reproducible, modular predictor-generation workflow that produces well-documented ecological, environmental, and spatial datasets for subsequent AIS distribution and risk modeling.
