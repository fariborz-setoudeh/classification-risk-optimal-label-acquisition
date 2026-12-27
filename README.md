# Classification-risk-optimal label acquisition

**Fariborz Setoudehtazangi and Geoffrey J. McLachlan**

This repository provides the computational materials accompanying
the manuscript *Classification-risk-optimal label acquisition*.

The manuscript investigates how a limited labelling budget can be
allocated to minimize the leading asymptotic coefficient of
expected excess classification risk in parametric multiclass
classification.

## Replication package — Revised manuscript

The complete replication package is available in
[Release v2.0.0](https://github.com/fariborz-setoudeh/classification-risk-optimal-label-acquisition/releases/tag/v2.0.0).

**[Download the replication package (103 MB)](https://github.com/fariborz-setoudeh/classification-risk-optimal-label-acquisition/releases/download/v2.0.0/CSDA_Replication_Updated.zip)**

The package includes:

- R code for the numerical studies and real-data applications.
- Data and computational inputs.
- Numerical results and supplementary analyses.
- Code for reproducing the tables and figures.
- Instructions for reproducing and checking the reported results.

## Reproducing the results

Download and extract `CSDA_Replication_Updated.zip`.
Detailed instructions are provided in the enclosed README.md.

The computational procedures require R version 4.3 or later.

To check the reported results, set the working directory
to the extracted project folder and run:

```r
source("verify.R")
source("audit/run.R")

```

Instructions for full model refitting are provided in the
replication package.

## Original submission

The R files in the repository root correspond to the original
submission and are retained for reproducibility. For the revised
manuscript, please use the replication package provided in
Release v2.0.0.
