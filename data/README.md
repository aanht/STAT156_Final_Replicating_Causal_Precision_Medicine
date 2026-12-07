# Data Descriptions

**TODO:** *to be further revised as we work on replicating the data summary stats (figure S3 & S4 pg. 22)*

**TODO:** *add descriptions for each column of each dataset that we used*

## `pdxe_tissue.csv`

**Description:** This is a lookup table that records the cancer type (tissue of origin) of every patient tumor in the Novartis PDX Encyclopedia (PDXE) screen (Gao et al., 2015, *Nature Medicine*; reference [10] in the paper). Each tumor was taken from one patient and implanted into several mice (a patient-derived xenograft, or PDX, model). This file has no treatment, outcome, or mutation information. It only says which cancer each tumor came from.

* **Size:** 277 rows × 2 columns. Each row is one tumor, and each tumor ID appears exactly once, so this file has one row per tumor (wide format), unlike the long-format mutation and drug-response files.
* **Missing values:** none.
* **Tissue counts in the raw file:** GC 64, CRC 59, BRCA 43, PDAC 42, NSCLC 36, CM 33.
* **How it links to the other datasets:** `PATIENT_ID` is the same tumor ID as `Sample` in `pdxe_mut_and_cn2.csv` and `Model` in `pct_curve_metrics.csv` / `pct_raw_data.csv`.
  * 191 of the 277 tumors appear in the mutation file (were genetically sequenced).
  * 277 of the 281 tumors in `pct_curve_metrics.csv` have a tissue here. X-055, X-080, X-152 and X-2220 do not.
  * The `Tumor Type` column in `pct_raw_data.csv` holds the same information and agrees with this file, except for 2 tumors (X-1468, X-3782) where it is blank. This file is the cleaner source for tissue.
* **How we use it:** We merge it onto the 88 eligible tumors to get each tumor's tissue for Figure S3 (the bar chart of tumors per tissue and the biomarker prevalence within each tissue). After filtering, only CRC (33), PDAC (29), NSCLC (14) and BRCA (12) remain. None of the GC or CM tumors meet all three eligibility rules.

**Schema:**

| Column | Type | Description |
|---|---|---|
| `PATIENT_ID` | string (ID) | Unique ID of the patient tumor / PDX model, written as `X-` followed by a 3–5 digit number (e.g., `X-007`, `X-1004`, `X-20508`). It is the primary key of this file and the key used to join to the other datasets (`Sample` in `pdxe_mut_and_cn2.csv`, `Model` in `pct_curve_metrics.csv` and `pct_raw_data.csv`). |
| `Tissue` | string (categorical, 6 levels) | Cancer type / tissue of origin of the tumor: `GC` = gastric cancer, `CRC` = colorectal cancer, `BRCA` = breast cancer, `PDAC` = pancreatic ductal adenocarcinoma, `NSCLC` = non-small cell lung cancer, `CM` = cutaneous melanoma. |

`pdxe_mut_and_cn2` (Sample, Gene, Category, Details): covariates table in long format; each row is one tumor + altered gene & a single tumor can have hundreds of mutated genes (Sample matches PATIENT_ID)
* To build the paper's dataset, we will filter this sheet for the four biomarkers used in the algorithm: KRAS, BRAF, PIK3CA, and PTEN.

`pct_raw_data`: raw day-by-day mouse tumor volume measurements (to be confirmed: most likely not needed since pct_curve_metrics has this summarized)

`pct_curve_metrics`: treatments ($K$) and outcomes ($Y$) table in long format; contains each tumor's response to each tested drug (binimetinib, BYL719, LEE011) ie. each row is one tumor + drug test

