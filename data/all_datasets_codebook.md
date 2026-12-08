# PDX data codebook
**Authors of this codebook:** Justin Le & Anh Tran

*The descriptions below are based on our interpretation of the original field names, the accompanying papers (Gao et al., 2015; Béal & Latouche, 2020), and our experience during the cleaning and preprocessing phase of the datasets.*

This is a codebook for `data/pdxe_tissue.csv`, `data/pdxe_mut_and_cn2.csv`, and `data/pct_curve_metrics.csv`, exported from the original multi-sheet Excel workbook (`nm.3954-S2-modified.xlsx`) and explored/processed in `figure_s3.ipynb` and `figure_s4.ipynb` in the `data_summary_stats_replication` folder. The raw pre-clinical Patient-Derived Xenograft (PDX) data originally comes from Gao et al. (2015, *Nature Medicine*) and is redistributed via Béal & Latouche's (2020) GitHub repository [Link to Github](https://github.com/JonasBeal/Causal_Precision_Medicine/tree/master/Data)

## Quick Overview of the Datasets
`pdxe_tissue.csv` (PATIENT_ID, Tissue): maps each tumor ID to its cancer tissue of origin (e.g., GC = gastric cancer, NSCLC = luncg cancer, BRCA, PDAC, CRC)

`pdxe_mut_and_cn2` (Sample, Gene, Category, Details): covariates table in long format; each row is one tumor + altered gene & a single tumor can have hundreds of mutated genes (Sample matches PATIENT_ID)
* To build the paper's dataset, we will filter this sheet for the four biomarkers used in the algorithm: KRAS, BRAF, PIK3CA, and PTEN.

`pct_raw_data`: raw day-by-day mouse tumor volume measurements (*there will be no detailed description for this dataset as we did not use this during any part of the project and pct_curve_metrics dataset has this summarized*)

`pct_curve_metrics`: treatments ($K$) and outcomes ($Y$) table in long format; contains each tumor's response to each tested drug (binimetinib, BYL719, LEE011) ie. each row is one tumor + drug test

## Detailed Descriptions
### 1. `pdxe_tissue.csv` (Cancer Tissue of Origin)

This dataset has **one row per tumor** (`PATIENT_ID`), containing **277 rows** across **277 unique PDX tumor models** and **6 cancer tissue types**; each tumor ID appears exactly once, unlike the long-format mutation and drug-response files. It serves as a lookup table mapping each tumor ID to its primary tissue of origin (used to generate Figure S3 in the paper). 

No `NaN` entries exist in this dataset. Columns marked with `*` have a full list of categories noted at the end of this section.

| **Column Title** | **Data Type** | **Data Description** |
|----|----|----|
| `PATIENT_ID` | `string` | Unique identifier for each PDX tumor model (e.g., `X-007`). Serves as the primary join key to `Sample` in `pdxe_mut_and_cn2.csv` and `Model` in `pct_curve_metrics.csv`. |
| `Tissue*` | `string` | Abbreviated primary cancer type / tissue of origin for the patient tumor, with 6 categories across the full table. |

`Tissue` categories (6 total across 277 models):

- `GC` — Gastric Cancer (64 models)
- `CRC` — Colorectal Cancer (59 models)
- `BRCA` — Breast Cancer (43 models)
- `PDAC` — Pancreatic Ductal Adenocarcinoma (42 models)
- `NSCLC` — Non-Small Cell Lung Cancer (36 models)
- `CM` — Cutaneous Melanoma (33 models)

**How it links to the other datasets:**

- 191 of the 277 tumors appear in `pdxe_mut_and_cn2.csv` (i.e., were genetically sequenced).
- 277 of the 281 tumors in `pct_curve_metrics.csv` have a tissue here; `X-055`, `X-080`, `X-152`, and `X-2220` do not.
- The `Tumor Type` column in `pct_raw_data.csv` holds the same information and agrees with this file, except for 2 tumors (`X-1468`, `X-3782`) where it is blank, so this file is the cleaner source for tissue.

**How we use it:** We merge it onto the 88 eligible tumors to get each tumor's tissue for Figure S3 (tumors per tissue and biomarker prevalence within each tissue). After filtering, only `CRC` (33), `PDAC` (29), `NSCLC` (14), and `BRCA` (12) remain; none of the `GC` or `CM` tumors meet all three eligibility rules.

---

### 2. `pdxe_mut_and_cn2.csv` (Genomic Alterations)

This dataset is structured in **long format** (`Sample × Gene × Alteration`), containing **262,091 rows** across **399 unique sequenced PDX tumor samples** (of which 192 overlap with the 281 drug-tested models in `pct_curve_metrics.csv`) and **21,817 unique genes**. Because a single tumor can carry hundreds of genetic alterations, tumor IDs repeat across rows. For Figure S4 and the precision medicine analysis, models are checked for any recorded alteration (point mutation or copy-number alteration) in `BRAF`, `KRAS`, `PIK3CA`, and `PTEN`.

`NaN` entries exist only in `Entrez` and all other columns have no missing values. Columns marked with `*` have a full list of categories noted at the end of this section.

| **Column Title** | **Data Type** | **Data Description** |
|----|----|----|
| `Sample` | `string` | Unique identifier for each PDX tumor model (e.g., `X-1004`). Serves as the primary join key to `Model` in `pct_curve_metrics.csv` and `PATIENT_ID` in `pdxe_tissue.csv`. |
| `Gene` | `string` | Official HGNC gene symbol where the mutation or copy-number alteration was detected (e.g., `BRAF`, `KRAS`, `PIK3CA`, `PTEN`). |
| `Entrez` | `integer` | Numeric NCBI Entrez Gene ID corresponding to `Gene` (e.g., `87769` for `A2LD1`). |
| `Category*` | `string` | Classification of the genomic alteration, distinguishing point mutations (`MutKnownFunctional`, `MutLikelyFunctional`, `MutNovel`) from copy-number amplifications and deletions (`Amp5`, `Amp8`, `Del0.8`). All 6 categories are retained when determining biomarker status in the paper's 88-tumor cohort. |
| `Details` | `string` | Specific alteration annotation: amino acid substitution and allele frequency for point mutations (e.g., `K1831N,0.550`), or copy-number estimate for amplifications/deletions (e.g., `5.74`, `8`). |

`Category` categories (6 total):

- `Amp5` (Copy-number amplification, ≥5 copies)
- `Amp8` (High-level copy-number amplification, ≥8 copies)
- `Del0.8` (Copy-number deletion, ≤0.8 copies)
- `MutKnownFunctional` (Point mutation with known functional impact)
- `MutLikelyFunctional` (Point mutation with likely functional impact)
- `MutNovel` (Novel point mutation of uncharacterized functional impact)

---

### 3. `pct_curve_metrics.csv` (Drug Response Outcomes)

This dataset is structured in **long format** (`Model × Treatment`), containing **4,758 rows** across **281 unique PDX tumor models** and **63 unique treatments** (single-agent drugs and combination regimens). Because each patient tumor was split and implanted into multiple cloned mice treated with different drugs (`1 × 1 × 1` design), each `Model` repeats once per tested drug, providing observed counterfactual drug responses.

No `NaN` entries exist in this dataset. Columns marked with `*` have a full list of categories noted at the end of this section.

| **Column Title** | **Data Type** | **Data Description** |
|----|----|----|
| `Model` | `string` | Unique identifier for each PDX tumor model (e.g., `X-1004`). Serves as the primary join key to `Sample` in `pdxe_mut_and_cn2.csv`. |
| `Treatment` | `string` | Name of the drug or drug combination administered to the mouse (e.g., `binimetinib`, `BYL719`, `LEE011`, `BYL719 + binimetinib`). Exact single-agent matching is required to exclude combination therapies and alternate doses (e.g., `binimetinib-3.5mpk`). |
| `Treatment target` | `string` | Molecular pathway or protein targeted by `Treatment` (e.g., `MEK`, `PI3K`, `CDK4/6`). |
| `Treatment type` | `string` | Indicator of whether `Treatment` is a single agent or a combination therapy. |
| `BestResponse` | `float` | Minimum percentage tumor volume change ($\Delta Vol_t$) observed after day 10 relative to baseline volume at $t_0$. Lower (more negative) values indicate greater peak tumor shrinkage. |
| `Day_BestResponse` | `integer` | Study day (post-treatment start) on which `BestResponse` was achieved. |
| `BestAvgResponse` | `float` | Primary continuous outcome ($Y$) in the paper: minimum running average percentage tumor volume change observed after day 10. Captures speed, strength, and durability of response; negative values indicate tumor shrinkage (better response) and positive values indicate tumor growth (worse response). |
| `Day_BestAvgResponse` | `integer` | Study day on which `BestAvgResponse` was achieved. |
| `TimeToDouble` | `float` | Number of days required for the tumor volume to double from its baseline size (`NaN` if the tumor did not double during observation). |
| `Day_Last` | `integer` | Final day of tumor volume measurement for that mouse. |
| `ResponseCategory*` | `string` | Modified RECIST (mRECIST) categorical response classification (`CR`, `PR`, `SD`, `PD`), including multi-stage relapse trajectories (e.g., `SD-->PD`, `PR-->PD`). |

`ResponseCategory` categories (10 total across the full dataset):

- `CR` (Complete Response)
- `CR-->PD` (Complete Response followed by Progressive Disease)
- `CR-->-->PD` (Complete Response followed by delayed Progressive Disease)
- `PR` (Partial Response)
- `PR-->PD` (Partial Response followed by Progressive Disease)
- `PR-->-->PD` (Partial Response followed by delayed Progressive Disease)
- `SD` (Stable Disease)
- `SD-->PD` (Stable Disease followed by Progressive Disease)
- `SD-->-->PD` (Stable Disease followed by delayed Progressive Disease)
- `PD` (Progressive Disease — strictly coded as `0` / non-responder)



