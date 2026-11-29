# Aquatic Invasive Species Spatial Risk Modeling Pipeline

## Overview

This project provides a reproducible spatial modeling workflow designed to help natural resource managers identify and prioritize areas that may be vulnerable to the introduction and establishment of aquatic invasive species (AIS).

The workflow combines remotely sensed environmental information, geographic data, and species occurrence records to develop species distribution models (SDMs) and generate spatially explicit maps of relative invasion risk.

The primary objective is to translate large, geographically distributed environmental datasets into practical decision-support products. By identifying areas with environmental conditions associated with known species occurrences, the models can help managers prioritize surveillance, early detection, monitoring, and prevention efforts.

The modeling framework is designed around the use of Google Earth Engine (GEE) for accessing and preparing remotely sensed environmental data, and Python-based analytical tools for model development, evaluation, and spatial prediction.

The workflow is intended to support regional aquatic invasive species management, with an initial focus on aquatic systems in the Upper Mississippi River System (UMRS).

## Management purpose and application

Aquatic invasive species can establish and spread through connected waterways, recreational activities, commercial transport, and other introduction pathways. However, management resources are often limited, and it is not practical to monitor every lake, river reach, or aquatic habitat with equal intensity.

Spatial risk modeling provides one approach for addressing this challenge.

By relating known species occurrences to environmental conditions, species distribution models can identify geographic areas that exhibit environmental characteristics associated with established populations.

These modeled relationships can then be applied across a broader landscape to generate continuous or categorical maps of relative environmental suitability or modeled invasion risk.

The resulting spatial products can help managers:

1. **Identify potential invasion hotspots:** Highlight lakes and aquatic habitats with environmental conditions associated with known invasive species occurrences.
2. **Prioritize surveillance:** Direct field sampling, inspections, and early-detection efforts toward areas with elevated modeled risk.
3. **Support prevention planning:** Identify locations where outreach, pathway management, or targeted prevention efforts may be particularly valuable.
4. **Compare species-specific risk:** Examine how modeled environmental suitability differs among invasive species.
5. **Support regional planning:** Provide a consistent spatial framework for comparing potential risk across large management areas.
6. **Communicate spatial patterns:** Translate complex environmental and occurrence data into maps that can be interpreted and used by resource managers.

These products are intended to support management decisions, not replace field verification, ecological expertise, or established risk-assessment procedures.

A modeled hotspot represents an area with environmental characteristics associated with the modeled species and study data. It does not establish that the species is present, that an introduction has occurred, or that an invasion will necessarily develop.

## Modeling objectives

The modeling workflow was developed around several complementary objectives:

1. **Environmental data acquisition:** Access and prepare remotely sensed environmental datasets through Google Earth Engine.
2. **Spatial data preparation:** Generate standardized environmental predictor datasets suitable for species distribution modeling.
3. **Species distribution modeling:** Relate species occurrence information to environmental predictors to estimate spatial patterns of environmental suitability.
4. **Model evaluation:** Assess model performance using appropriate statistical and spatial evaluation procedures.
5. **Spatial prediction:** Apply fitted models across the study region to generate geographically explicit predictions.
6. **Risk mapping:** Translate model predictions into spatial products that can help identify areas for management attention.
7. **Reproducible analysis:** Organize data acquisition, model development, evaluation, and mapping into documented and repeatable computational workflows.

The broader objective is to provide a transparent and adaptable framework that can be extended to additional species, geographic regions, environmental predictors, and management applications.

## Workflow architecture

The modeling pipeline is organized into two principal computational components: environmental data preparation and species distribution modeling.

### General workflow

The overall sequence is:

1. Establish Google Earth Engine access and authenticate the Python API.
2. Retrieve and process remotely sensed environmental datasets.
3. Prepare spatial predictor data for the modeling region.
4. Combine environmental predictors with species occurrence and background or pseudoabsence information.
5. Fit and evaluate species distribution models.
6. Generate spatial predictions for the study region.
7. Produce maps and supporting outputs for management interpretation.

The two principal notebooks are designed to separate environmental data acquisition from statistical model development.

### 1. Google Earth Engine environmental data preparation

The first notebook connects to Google Earth Engine through its Python API.

Google Earth Engine provides access to large collections of remotely sensed imagery, environmental products, and geospatial datasets without requiring users to independently download and store every source dataset.

The data-preparation notebook uses this functionality to retrieve, filter, and process the environmental information required by the modeling workflow.

Depending on the selected study region, time period, and model configuration, this stage may include:

- Defining the geographic study area
- Accessing satellite and remotely sensed environmental products
- Applying temporal and spatial filters
- Calculating environmental summary variables
- Generating spatial predictor layers
- Applying masks and spatial constraints
- Exporting standardized predictor datasets for subsequent modeling

The resulting datasets provide the environmental inputs used by the SDM notebook.

Separating this stage from model development allows environmental data to be regenerated independently when the study area, predictor variables, or temporal coverage changes.

### 2. Species distribution modeling

The second notebook uses the prepared environmental datasets together with species occurrence information to develop and evaluate species distribution models.

The modeling framework relates known species occurrence locations to environmental predictor variables and uses those relationships to estimate spatial patterns of environmental suitability across the study region.

The analytical workflow includes:

- Importing and validating occurrence records
- Preparing background or pseudoabsence locations
- Extracting or associating environmental predictor values with spatial locations
- Preparing model training and evaluation datasets
- Fitting species distribution models
- Repeating model runs to assess variability in model performance and predictions
- Evaluating model performance using selected statistical metrics
- Generating spatial predictions
- Producing maps and associated model outputs

The resulting predictions provide a spatial representation of modeled environmental suitability and relative potential risk.

The modeling notebook is designed to consume standardized outputs from the GEE preparation notebook rather than independently retrieving and processing the original remote-sensing datasets.

## Study area and initial application

The initial application of this workflow focuses on aquatic invasive species risk across the Upper Mississippi River System and associated lake systems.

The project uses spatially referenced species occurrence information and remotely sensed environmental data to examine how environmental conditions relate to the distribution of invasive aquatic species.

The modeling framework is intended to support both species-specific predictions and broader comparisons of environmental suitability across the study region.

The initial modeling work includes aquatic invasive species applications involving:

- *L. higginsii*
- *C. monodonta*

The framework is not limited to these species. Additional species can be incorporated where suitable occurrence information and relevant environmental predictors are available.

The study region, species, environmental variables, and temporal extent are defined by the modeling inputs and notebook configuration.

## Data sources and computational approach

### Google Earth Engine

Google Earth Engine is used as the primary platform for accessing and processing remotely sensed environmental data.

Users must establish an eligible Google Earth Engine account and configure access to the Earth Engine Python API before running the environmental data-preparation notebook.

The project is intended for use under Google's applicable noncommercial Earth Engine access terms. Users should review the current eligibility requirements, registration process, and usage policies before beginning.

Official resources:

- [Google Earth Engine](https://earthengine.google.com/)
- [Earth Engine noncommercial access](https://developers.google.com/earth-engine/guides/access)
- [Earth Engine Python API documentation](https://developers.google.com/earth-engine/guides/python_install)

The accompanying setup documentation will describe how to register for Earth Engine access, authenticate the Python API, initialize the Earth Engine client, and connect the notebook to the user's account.

### Environmental predictors

Environmental predictor variables are derived from remotely sensed and other geospatial datasets accessed through Google Earth Engine.

These variables are used to characterize environmental conditions potentially associated with the occurrence and distribution of the modeled species.

The specific predictor datasets, temporal windows, processing procedures, and spatial resolution are documented within the data-preparation notebook.

### Species occurrence information

Species occurrence records provide the biological information used to characterize known species distributions.

Occurrence data must be spatially referenced and suitable for the intended modeling application. Data preparation should account for coordinate quality, spatial duplication, sampling bias, temporal coverage, and the geographic scope of the analysis.

The quality and representativeness of occurrence information directly influence the reliability and interpretation of model predictions.

### Background and pseudoabsence data

Where true absence information is unavailable or incomplete, background or pseudoabsence locations may be used to characterize the environmental conditions available across the study region.

These locations are not necessarily confirmed absences. Their selection, spatial distribution, and relationship to known occurrence locations can influence model development and evaluation.

The modeling workflow therefore treats background and pseudoabsence data as analytical components that require explicit documentation rather than as direct evidence of species absence.

## Model evaluation and interpretation

Model performance is evaluated using statistical measures intended to characterize the ability of the models to distinguish observed occurrence locations from background or pseudoabsence locations.

The modeling framework includes repeated model runs to examine variability in model performance and spatial predictions.

Evaluation metrics provide information about model discrimination and predictive behavior, but should not be interpreted as independent confirmation that a species is present or absent at a particular location.

Spatial predictions are conditional on:

- The geographic extent of the study area
- The quality and spatial distribution of occurrence records
- The selection of background or pseudoabsence locations
- The environmental predictor variables included in the model
- The temporal coverage and spatial resolution of environmental data
- The model structure and parameterization
- The training and evaluation procedures

The resulting maps should therefore be interpreted as model-based estimates of relative environmental suitability or potential invasion risk, not as definitive maps of species occupancy.

## Expected outputs and functionality

The modeling workflow is intended to generate several categories of outputs.

### Environmental data preparation outputs

- Processed environmental predictor datasets
- Spatially standardized model input files
- Supporting metadata describing predictor variables
- Exported datasets for model development
- Data-preparation diagnostics and validation outputs

### Modeling outputs

- Prepared occurrence and background or pseudoabsence datasets
- Model training and evaluation datasets
- Fitted model outputs and performance summaries
- Repeated-run evaluation results
- Spatial prediction datasets
- Species-specific spatial risk maps

### Management-oriented outputs

The principal management product is a spatial representation of relative modeled risk or environmental suitability across the study region.

These products are intended to help managers identify areas that may warrant additional attention and to support the prioritization of surveillance and prevention resources.

Where appropriate, maps should be accompanied by information describing model performance, input data, spatial coverage, and important limitations.

## Important considerations for interpretation

**Environmental suitability is not confirmed occupancy.** A location with high modeled suitability may not contain the species. Field observations and additional sampling are required to establish presence.

**Occurrence data influence model predictions.** Incomplete, spatially biased, or geographically clustered occurrence records can influence the relationships identified by the model.

**Background and pseudoabsence locations are not necessarily true absences.** Their selection affects the environmental contrast used during model development and should be considered when interpreting model performance.

**Environmental predictors are not necessarily causal mechanisms.** Statistical relationships between environmental variables and species occurrences do not independently demonstrate the ecological processes responsible for establishment or spread.

**Model performance does not guarantee geographic transferability.** A model that performs well under its evaluation design may not perform equally well in another region, time period, or ecological setting.

**Remote-sensing products have limitations.** Spatial resolution, temporal coverage, cloud contamination, data gaps, and processing choices can influence predictor quality.

**Risk maps are decision-support products.** They should be interpreted alongside local knowledge, field observations, known introduction pathways, and management objectives.

The purpose of the workflow is to make spatial patterns and analytical assumptions more transparent, allowing managers to use model outputs as one source of evidence in a broader decision-making process.

## Repository organization

The modeling component is maintained within the `modeling/` directory of the broader USGS aquatic biodiversity pipeline repository.

The modeling directory contains the notebooks, supporting resources, and documentation associated with environmental data preparation and species distribution modeling.

The intended notebook organization is:

| Component | Purpose |
|---|---|
| GEE environmental data-preparation notebook | Connects to Google Earth Engine and generates environmental predictor datasets |
| SDM modeling notebook | Imports prepared predictors and species occurrence information, fits and evaluates models, and generates spatial predictions |
| `GETTING_STARTED.md` | Documents software installation, Google Earth Engine registration, authentication, and initial notebook setup |

The exact supporting files and directory structure may evolve as the modeling workflow is finalized.

## Getting started

Users should begin by downloading the complete GitHub repository and locating the `modeling/` directory.

The modeling workflow requires a working Python/Jupyter environment and an eligible Google Earth Engine account with the Python API configured.

The setup walkthrough will provide instructions for:

1. Preparing the local computational environment.
2. Registering for Google Earth Engine noncommercial access.
3. Authenticating and initializing the Earth Engine Python API.
4. Opening and executing the environmental data-preparation notebook.
5. Exporting the required environmental predictor datasets.
6. Opening the SDM notebook and configuring the model inputs.
7. Running model development, evaluation, and spatial prediction.

**Do not begin model execution until the environmental data-preparation notebook has successfully generated the required predictor datasets.**

## Version 1.0 scope

The initial modeling release is intended to establish a reproducible two-stage workflow for generating environmental predictor datasets and using those datasets in species distribution modeling.

The Version 1.0 release is expected to include:

- A Google Earth Engine API-based environmental data-preparation notebook
- A Python/Jupyter species distribution modeling notebook
- Documented environmental predictor preparation procedures
- Species occurrence and background or pseudoabsence data preparation
- Model fitting and evaluation procedures
- Repeated model runs for evaluating variability
- Spatial prediction and mapping outputs
- Initial setup and execution documentation

The notebooks are intended to provide a transparent starting point for regional aquatic invasive species risk modeling and management-oriented spatial prioritization.

## Future development

Potential future development may include:

- Additional aquatic invasive species
- Expanded environmental predictor datasets
- Additional study regions and geographic scales
- Alternative species distribution modeling algorithms
- Additional model evaluation and spatial validation procedures
- Improved treatment of sampling bias and background selection
- Temporal projections and comparisons
- Expanded uncertainty characterization
- Additional management-oriented mapping products
- Integration with field surveillance and monitoring data
- Streamlined data export and model execution procedures

Future development will prioritize reproducibility, interpretability, and practical relevance to aquatic invasive species management.

## Citation and use

If you use or adapt this workflow in research, please cite the associated repository and any publications, datasets, or software resources identified in the project documentation.

Users are responsible for reviewing the licensing and access requirements associated with Google Earth Engine, environmental datasets, and other external resources used by the workflow.

The modeling outputs are research and decision-support products. They should be independently evaluated for suitability before being used to guide management actions.

For questions, suggestions, or contributions, please use the repository's issue-tracking and contribution mechanisms.

---

**Version:** 1.0 (initial modeling release in development)  
**Primary application:** Aquatic invasive species spatial risk modeling  
**Environmental data platform:** Google Earth Engine  
**Analytical environment:** Python / Jupyter Notebook  
**Modeling approach:** Species distribution modeling
