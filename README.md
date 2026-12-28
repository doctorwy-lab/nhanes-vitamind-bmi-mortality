# Analysis code — Vitamin D deficiency × obesity and mortality (NHANES 2007–2018)

Code for: *Vitamin D Deficiency and Obesity in Relation to All-Cause and Heart Disease
Mortality in US Adults: Survey-Weighted Interaction and Competing-Risk Analyses of
NHANES 2007–2018.*

## Data sources (public, no application required)

- NHANES 2007–2008 … 2017–2018 public-use files (demographics, examination, laboratory,
  questionnaire): https://www.cdc.gov/nchs/nhanes/
- 2019 Public-use Linked Mortality File: https://www.cdc.gov/nchs/nhanes/linkedmortality.htm

`scripts/download_nhanes.py` downloads the required XPT files into `data/nhanes/<cycle>/`.

## Software

R 4.5.2 (Windows x64) with `survey` 4.5, `survival` 3.8.3, `mice` 3.20.0, `cmprsk` 2.2.12,
`dplyr`, `readr`, `tidyr`, `ggplot2`, `ragg`, `gridExtra`, `cowplot`. Full versions are listed
in `session_info.txt`. Python 3 is used only for the download helper scripts.
`variable_derivation_log.csv` lists every variable and derived indicator with its source file,
available cycles, definition, and verification status (column headers are in Chinese).

## Run order (working directory = repository root)

1. `scripts/download_nhanes.py` — download the public-use files.
2. `scripts/nhanes_dir3_baseline.R` — build the pooled analytic file `output/analysis_df.rds`.
3. `scripts/nhanes_dir3_revision2_prepare.R` — assay audit, harmonised past-year drinking
   frequency (`ALQ120Q`/`ALQ120U`), MEC-based follow-up (`PERMTH_EXM`), six-category joint
   phenotype (`output/revision2/revision2_analysis_df.rds`).
4. `scripts/nhanes_dir3_revision2_analysis.R` — Table 1, Table 2, additive interaction,
   abdominal-obesity models, weighted Aalen–Johansen CIFs, RCS surface, E-values.
5. `scripts/nhanes_dir3_revision2_cycle_sensitivity.R` — leave-one-cycle-out analyses.
6. `scripts/nhanes_dir3_revision2_missing_mechanism.R` — missingness diagnostics.
7. `scripts/nhanes_dir3_revision2_mice.R` — base multiple imputation (m = 20).
8. `scripts/download_proxy_nhanes.py`, `scripts/merge_proxy_vars.py`, then
   `scripts/nhanes_dir3_revision2_mice_extended.R` — proxy variables (self-rated health,
   insurance, dietary recall) and the proxy-enriched imputation, missingness indicators,
   MNAR tipping-point and delta-adjustment scans.
9. `scripts/nhanes_dir3_revision3_interaction.R` — pure interaction tests, standardized
   5- and 10-year absolute risks and risk differences, risk-scale additive interaction
   (1,000 PSU bootstrap replicates; the script accepts the number of replicates as a command-line argument).
10. `scripts/nhanes_dir3_revision3_competing.R` — censoring distribution, censoring-weighted
    Fine–Gray models (`survival::finegray` within survey cycle, weights multiplied by the
    6-year MEC weights), proportional hazards / proportional subdistribution hazards tests,
    numbers at risk.
11. `scripts/nhanes_dir3_revision3_subgroups.R` — subgroup analyses with 95% CIs and
    multiplicity correction; exposure-definition sensitivities.
12. `scripts/nhanes_dir3_revision3_mi_fmi.R` — multiple-imputation pooling of the
    censoring-weighted Fine–Gray model and Rubin variance-component / FMI verification.
13. `scripts/nhanes_dir3_revision2_figures_primary.R`, `nhanes_dir3_revision2_figures_sensitivity.R`,
    `nhanes_dir3_revision3_figures.R` — figures (AJCN style: no gridlines, black axes, Arial);
    all three source `scripts/nhanes_dir3_ajcn_theme.R`.
14. `scripts/nhanes_dir3_revision4_samples_ph.R` — analysis-set accounting (unweighted n and
    weighted population for every analysis set; Tables S16) and proportional-hazards
    sensitivity specifications (Tables S17).
15. `scripts/nhanes_dir3_revision4_figures.R` — final Fig. 1 (opaque white background, dark
    arrows) and Fig. S3 (ordinary 0–1 weighted SMD scale, excluding the questionnaire items
    that constitute drinking frequency).
16. `scripts/nhanes_dir3_revision4_missing_table.R` — missing data by variable (unweighted
    and survey-weighted) for every exposure, outcome, Model 1/2/3 covariate and sensitivity
    variable (Table S18).

## Repository and archival identifiers

This immutable release corresponds to the following public repository and tag:

| Field | Value |
|---|---|
| Repository URL | `https://github.com/doctorwy-lab/nhanes-vitamind-bmi-mortality` |
| Release tag | `v1.0.0` |

The release commit hash, versioned Zenodo DOI, concept DOI, archival date, and verification
result are generated only after this release is published. They are therefore recorded in the
separately supplied Code Availability Verification Report and on the Zenodo record page,
rather than being inserted retroactively into this immutable release. This preserves
byte-for-byte identity among the submitted code, the GitHub release, and the Zenodo archive.

Requirements for the archive: the repository must be **public**; the DOI must resolve at
https://doi.org/; the archived release must contain exactly the files listed in
`SHA256SUMS.txt` (23 scripts, this README, `session_info.txt`, `variable_derivation_log.csv`,
`LICENSE`); and the files must be byte-identical to the submitted Supplementary Code.

## Verifying that the archive matches the submitted code

`SHA256SUMS.txt` lists the SHA-256 checksum of every file in this directory. After
downloading the archived release, run in the extracted directory:

```
sha256sum -c SHA256SUMS.txt        # Linux / macOS
CertUtil -hashfile <file> SHA256   # Windows (per file), or
Get-FileHash -Algorithm SHA256 <file>
```

All lines must report `OK`. Any mismatch means the archived version differs from the
submitted code and the archive must be re-created from the submitted files.

## Repository contents (23 scripts)

| Script | Role |
|---|---|
| `download_nhanes.py` | Downloads the required NHANES XPT files. |
| `download_proxy_nhanes.py` | Downloads the proxy-variable files used by the extended imputation. |
| `merge_proxy_vars.py` | Merges the proxy variables into the analytic file. |
| `nhanes_dir3_baseline.R` | Builds the pooled six-cycle analytic file. |
| `nhanes_dir3_analysis.R` | First-pass analysis, retained for provenance (superseded by the revision 2 scripts). |
| `nhanes_dir3_ajcn_theme.R` | Shared figure theme (Arial, black axes, Okabe–Ito palette). |
| `nhanes_dir3_revision2_prepare.R` | Assay audit, harmonisation, six-category phenotype. |
| `nhanes_dir3_revision2_analysis.R` | Primary models, additive interaction, CIFs, RCS, E-values. |
| `nhanes_dir3_revision2_baseline_binary.R` | Baseline table for the binary exposure definitions. |
| `nhanes_dir3_revision2_cycle_sensitivity.R` | Leave-one-cycle-out analyses. |
| `nhanes_dir3_revision2_missing_mechanism.R` | Missingness diagnostics. |
| `nhanes_dir3_revision2_mice.R` | Base multiple imputation (m = 20). |
| `nhanes_dir3_revision2_mice_extended.R` | Proxy-enriched imputation, missingness indicators, MNAR scans. |
| `nhanes_dir3_revision2_figures_primary.R` | Main figures (Fig. 1–4). |
| `nhanes_dir3_revision2_figures_sensitivity.R` | Supplementary figures (Fig. S1–S4). |
| `nhanes_dir3_revision3_interaction.R` | Pure interaction tests, standardized risks, risk-scale interaction. |
| `nhanes_dir3_revision3_competing.R` | Censoring-weighted Fine–Gray models and assumption tests. |
| `nhanes_dir3_revision3_subgroups.R` | Subgroups with multiplicity correction; definition sensitivities. |
| `nhanes_dir3_revision3_mi_fmi.R` | MI pooling of the Fine–Gray model; Rubin / FMI verification. |
| `nhanes_dir3_revision3_figures.R` | Fig. 4 with numbers at risk and Fig. S5 (standardized risks). |
| `nhanes_dir3_revision4_samples_ph.R` | Analysis-set accounting and PH-violation sensitivity analyses (Tables S16, S17). |
| `nhanes_dir3_revision4_figures.R` | Final Fig. 1 and Fig. S3 corrections. |
| `nhanes_dir3_revision4_missing_table.R` | Missing data by variable, unweighted and weighted (Table S18). |

## Archiving

Deposit this directory in the public GitHub repository listed above, create the release
`tagged v1.0.0`, and archive that release on Zenodo to obtain a versioned DOI. Record the
post-release identifiers in the separate Code Availability Verification Report, the
manuscript's data and code availability statement, and the cover letter before submission.
This README is also supplied as a standalone file with the submission so that reviewers can
check the run order, software versions, and archival provenance without opening the archive.


## Key analytic definitions

- Exposure: `LBXVIDMS` (LC-MS/MS-standardised 25OHD2 + 25OHD3, nmol/L, all six cycles);
  deficiency = <50 nmol/L. BMI categories 18.5–24.9 / 25.0–29.9 / ≥30 kg/m²; BMI <18.5 kg/m²
  excluded from the primary analysis and analysed separately.
- Reference group: sufficient 25(OH)D with normal weight.
- Follow-up from the mobile examination centre visit (`PERMTH_EXM`), to death or 31 Dec 2019.
- Model 2 (primary, total association): age, sex, race/ethnicity, cycle, education, PIR,
  smoking, past-year drinking frequency, physical activity, season.
- Model 3 (further adjusted, potential intermediaries): Model 2 + hypertension, diabetes,
  cardiovascular disease, low HDL cholesterol, eGFR.
- Survey design: 2-year MEC weights divided by six, PSU nested in 6-year pseudo-strata,
  Taylor linearisation, `options(survey.lonely.psu = "adjust")`.

## Licence

MIT (see `LICENSE`). Data are public-use NCHS files; no individual-level data are redistributed.
