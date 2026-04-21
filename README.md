[README.md](https://github.com/user-attachments/files/26930867/README.md)
Overview

This repository contains the computational scripts utilized for data preprocessing, statistical evaluation, and machine learning modeling associated with the investigation of non-linear twenty-four-hour movement substitution and insulin resistance in the normal-weight central obesity phenotype. The analytical framework processes cross-sectional data extracted from the National Health and Nutrition Examination Survey spanning the 2011 to 2014 cycles.

Directory Architecture

The project environment is structured within a central root directory encompassing three primary subdirectories. The data subdirectory is designated to house the raw survey files downloaded from the official database. The modeling subdirectory contains the executable programming scripts written in R and Python. The output subdirectory encompasses two specific subordinate folders named results and figures, which are configured to receive the generated numerical datasets and visualization plots respectively.

Execution Sequence

The analytical pipeline demands a strict sequential execution protocol to ensure data dependency integrity. The initial segments of the R script must be executed first to perform raw data screening, calculate baseline compositional characteristics, and establish standard linear regression models. Following the successful generation of preprocessed datasets, the Python script must be executed to construct the extreme gradient boosting regression model, extract feature importance via the SHapley Additive exPlanations algorithm, and render the three-dimensional response surfaces. Upon the completion of the algorithmic modeling, the concluding sensitivity analysis module within the R script must be executed to validate the structural robustness of the identified non-linear trajectories.

Data Availability

The primary datasets required to execute these scripts are publicly accessible through the official National Health and Nutrition Examination Survey online repository. Researchers attempting to replicate this analytical framework must procure the relevant demographic, laboratory, questionnaire, and accelerometry files independently and position them within the designated data subdirectory prior to script initiation.

Environment Configurations

The specific computational dependencies and library versions required for the Python modeling environment are documented within the requirements text file situated in the root directory. It is essential to configure the local operating environment according to these parameters to guarantee consistent algorithmic performance and reproducible computational outputs.
