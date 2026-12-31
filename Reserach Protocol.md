# ERBench-BRCA: A Pre-Registered Statistical and Machine Learning Benchmark of Multi-Omics Biomarkers in Breast Cancer

> **Working Title & Disambiguation Notice:** Renamed from *MLOmics* (v2.0) to **ERBench-BRCA** to resolve a naming collision with the published pan-cancer database *MLOmics: Cancer Multi-Omics Database for Machine Learning* (Yang et al., *Scientific Data*, 2025), which covers 8,314 TCGA samples across 32 cancer types using mRNA, miRNA, DNA methylation, and CNV. See Section 2.1 for a formal comparison.

| Metadata Field | Specification |
| :--- | :--- |
| **Protocol Version** | **3.0** (supersedes v2.0; MIT/Broad-style methodological revision) |
| **Date** | 30 December 2026 |
| **Status** | Pre-Registration Draft — ready for timestamped lock prior to Phase 2 modeling |
| **Research Area** | Computational Biology, Biostatistics, Cancer Genomics, Machine Learning |
| **Primary Discovery Cohort** | TCGA-BRCA (NCI GDC Harmonized; pinned release UUIDs required before Phase 2) |
| **External Validation Cohorts** | METABRIC (Curtis et al., 2012; Pereira et al., 2016) & **Prospective** CPTAC-BRCA (Krug et al., 2020) |
| **Excluded Overlapping Cohort** | Retrospective CPTAC-BRCA (Mertins et al., 2016) — **excluded** (re-profiles TCGA-BRCA patients) |
| **Primary Outcome** | Clinical IHC Estrogen Receptor status (`ER_IHC`: Positive = 1, Negative = 0) |
| **Reporting Standards** | TRIPOD+AI (*BMJ*, 2024), PROBAST+AI (*BMJ*, 2025), DOME (*Nat. Methods*, 2021), FAIR4RS |

> [!IMPORTANT]
> **Numerical Placeholders:** Sample counts marked *approximately* (`~`) reflect published GDC, METABRIC, and CPTAC-BRCA literature estimates used strictly for pre-modeling planning and power calculations. Exact counts, file UUIDs, MD5 checksums, and platform overlap matrices must be locked during **Phase 1 (Data Audit)** and committed to the public repository before any model training or performance inspection begins.

---

## Summary of Major Revisions (v2.0 → v3.0)

| # | Defect in Protocol v2.0 | Resolution in Protocol v3.0 |
| :---: | :--- | :--- |
| 1 | **Naming collision** with Yang et al. (*Sci. Data*, 2025) *MLOmics* | Renamed to **ERBench-BRCA**; explicit scope differentiation added (§2.1). |
| 2 | **Unaddressed *ESR1*/ER-α ceiling effect & circularity** | Three-track design: **Track A** (full-feature + univariate *ESR1*/ER-α baselines), **Track B** (target-proxy-ablated primary complementarity test), **Track C** (discordant / ER-low / subgroup stress tests) (§5.2, §8.2). |
| 3 | **CPTAC-BRCA TCGA overlap hazard** | Explicitly restricts external validation to **prospective** CPTAC-BRCA (Krug et al., 2020, N = 122); **excludes** retrospective Mertins et al. (2016) (TCGA-BRCA overlap) (§6.2). |
| 4 | **Non-operationalized hypotheses ($H_0$–$H_5$)** | Pre-specified single primary comparator, explicit MCIDs, one-sided superiority tests, Holm–Bonferroni FWER control, and falsifiable $H_2$–$H_6$ (§3). |
| 5 | **Generic Student's t-test for all omics** | Modality-specific models: `limma-voom`/DESeq2 (RNA), `limma` on M-values (methylation), `limma`/Welch's t (RPPA), Fisher + TMB-adjusted logistic (mutations), `limma`/ordinal + purity/ploidy (CNV) (§10.2). |
| 6 | **Missing TCGA curation traps** | Adds barcode rules (`01A`/`01B`), male BRCA exclusion, Nottingham grade curation caveat (Heng et al., 2017 / Thennavan et al., 2021), HM27 vs. HM450 platform separation, ASCO/CAP 2010 (10% → 1%) & 2020 ER-low (1–10%) shifts, and MNAR missingness audit (§7). |
| 7 | **Unaddressed batch/TSS & purity confounding** | Bans full-dataset ComBat; adds TSS-vs-ER audit, Leave-TSS-Out CV sensitivity, and ASCAT3 purity/immune-score adjustment (§9, §12.3). |
| 8 | **Ambiguous validation split & DeLong misuse** | Locks **10×10 repeated stratified nested CV** (`inner 5-fold`), **Nadeau & Bengio (2003)** corrected resampled t-test, boundary-aware bootstrap for AUC ≥ 0.97, and Hanley–McNeil precision math (§12, §13.3). |
| 9 | **Missing modality pairs & modality drowning** | Full E0–E10 matrix (including non-RNA pairs), mandatory trivial/clinical/*ESR1* baselines, `IPF-Lasso`, `Block Forest`, `DIABLO`, `MOFA+`, and inner-OOF stacking (§11). |
| 10 | **Incomplete calibration & imbalance specs** | Adds **Van Calster (2019)** calibration hierarchy (Levels 1–3), Brier/IPA, log-loss, MCC, dual-perspective PR-AUC, DCA, and **prohibits default SMOTE** (§13.1–13.2). |
| 11 | **Undefined stability & biased enrichment** | Adds **Nogueira et al. (2018)** stability index $\hat{\Phi}$, stability selection, collinearity-aware SHAP caveats, matched background universe, and `missMethyl::gometh` probe-count bias correction (§14). |
| 12 | **Zero references & no governance/standards** | Adds TRIPOD+AI (2024) & PROBAST+AI (2025) mapping, risk register, phased Go/No-Go timeline, compute envelope, and 21 peer-reviewed references (§16–§21). |

---

## 1. Abstract

**Background:** Breast invasive carcinoma exhibits substantial molecular heterogeneity across DNA, RNA, protein, and epigenetic layers. Clinical estrogen receptor (ER) status determined by immunohistochemistry (IHC) guides prognosis and endocrine therapy. However, benchmarking whether multi-omics integration outperforms unimodal predictors on ER classification faces a severe methodological hazard: direct measurement of the assayed target receptor (*ESR1* mRNA, ER-α protein, and co-regulated *PGR*/PR) drives unimodal ROC-AUC close to 0.97–0.99, creating a ceiling effect and potential label-proxy circularity.

**Objectives:** **ERBench-BRCA** establishes a pre-registered, leakage-proof, TRIPOD+AI-aligned statistical and machine learning benchmark to determine (1) how five molecular layers—RNA expression, somatic mutations, copy-number alterations (CNA), reverse-phase protein array (RPPA) proteomics, and DNA methylation—compare individually and jointly against clinical and univariate *ESR1*/ER-α baselines, and (2) whether multi-omics integration captures complementary biological signal **beyond direct target proxies**.

**Methods:** Using curated female primary tumors from TCGA-BRCA (GDC harmonized; HM450 methylation separated from legacy HM27), we execute a **three-track design**: Track A (full-feature benchmark including *ESR1*/ER-α/PR), Track B (target-proxy-ablated confirmatory complementarity benchmark), and Track C (hard-case/discordant, ER-low, and subgroup stress tests). Evaluation uses **10×10 repeated stratified nested cross-validation** (`inner 5-fold` encapsulating all data-dependent preprocessing, feature screening, tuning, calibration, and stacking), paired with a Leave-TSS-Out sensitivity analysis to quantify site-level batch shortcuts. Multi-omics integration explicitly mitigates modality drowning via block-aware regularization (`IPF-Lasso`), `Block Forest`, latent-factor projection (`DIABLO`, `MOFA+`), and inner-OOF super-learner stacking. Statistical comparisons apply the **Nadeau–Bengio corrected resampled t-test** with Holm–Bonferroni control; calibration follows the Van Calster hierarchy (Levels 1–3). Feature stability uses the **Nogueira index** $\hat{\Phi}$, and enrichment enforces modality-matched backgrounds including `missMethyl::gometh` for HM450 probes.

**External Validation:** Strictly independent cohorts—**METABRIC** (microarray, 173-gene panel, CNA, RRBS methylation; no proteomics) and **prospective CPTAC-BRCA** (Krug et al., 2020; N = 122; TMT mass-spectrometry proteomics, WES, RNA-seq; no core methylation)—will separate frozen zero-shot transfer, recalibration, and effect-size concordance. Retrospective CPTAC-BRCA (Mertins et al., 2016) is explicitly excluded due to TCGA-BRCA patient overlap.

**Reproducibility:** All analysis code, pinned GDC/file manifests, container digests, automated leakage unit tests, and pre-registered lock decisions will be published via a versioned GitHub repository and Zenodo/OSF DOI without redistributing restricted patient-level data.

---

## 2. Background, Rationale, and Scientific Differentiation

### 2.1 Relation to Existing Multi-Omics Benchmarks

This protocol is distinct from the published **MLOmics** database (Yang et al., *Scientific Data*, 2025), which curates 8,314 pan-cancer TCGA samples across 32 tumor types with four layers (mRNA, miRNA, DNA methylation, CNV) for broad off-the-shelf benchmarking. **ERBench-BRCA** differs in five substantive respects:

1. **Modalities:** Adds **somatic mutations** and **RPPA functional proteomics** (treating mutations and CNA as distinct genomic blocks) while focusing on depth and biospecimen curation within TCGA-BRCA rather than pan-cancer breadth.
2. **Causal/Target Hygiene:** Explicitly confronts **label-proxy circularity** (*ESR1*/ER-α/PR) via a proxy-ablated benchmark track (Track B).
3. **Confounder Auditing:** Formally tests and adjusts for tumor purity, immune infiltration, Tumor Mutational Burden (TMB), tissue source site (TSS) batch effects, platform splits (HM27 vs. HM450), and missingness mechanisms (MCAR/MAR/MNAR).
4. **Statistical Inference:** Replaces ad-hoc fold averaging with variance-corrected resampled hypothesis testing, pre-specified MCIDs, proper scoring rules, calibration hierarchy assessment, and formal stability estimation.
5. **External Transportability:** Pre-specifies cross-platform validation on strictly non-overlapping cohorts (METABRIC; prospective CPTAC-BRCA).

It also builds directly on empirical lessons from multi-omics survival and classification benchmarks (e.g., Herrmann et al., *Brief. Bioinform.*, 2021; Rappoport & Shamir, *Nucleic Acids Res.*, 2018), which consistently find that naive concatenation of high-dimensional omics frequently **fails to outperform** well-regularized unimodal or clinical-only baselines unless block structure, dimensionality imbalance, and validation leakage are rigorously controlled.

### 2.2 The Biological Ceiling Effect & Why ER Status Requires Careful Framing

Estrogen receptor status (`ER_IHC`) directly assays nuclear **ER-α protein abundance** encoded by *ESR1*. Consequently:
- RNA-seq quantifies *ESR1* mRNA directly, and RPPA includes a validated **`ER-alpha` antibody** alongside the tightly ER-regulated downstream marker **`PR` (`PGR`)**.
- On bulk tumor profiles, a single univariate threshold on *ESR1* mRNA routinely separates IHC ER+ from ER− tumors with ROC-AUC ≈ 0.96–0.99.

Therefore, asking only *"Does multi-omics beat unimodal RNA on predicting ER status?"* risks a **scientifically trivial ceiling effect**: on $N \approx 650$–$750$ complete cases, a gain from 0.980 to 0.990 reflects roughly 1–3 reclassified tumors and cannot be separated from sampling noise or overfitting. **ERBench-BRCA** retains full-feature ER benchmarking (Track A) as an essential **reference standard and pipeline sanity check**, while elevating **target-proxy-ablated multi-omics complementarity (Track B)** and **discordant/ER-low behavior (Track C)** as the scientifically decisive tests.

### 2.3 Core Technical Challenges in Multi-Omics Benchmarking

| Challenge | Concrete Failure Mode in TCGA-BRCA | Protocol Countermeasure |
| :--- | :--- | :--- |
| **Dimensionality imbalance ("modality drowning")** | ~250k+ HM450 CpGs & ~15–20k genes drown out ~200 RPPA antibodies in standard L1/L2 or Random Forest splits. | Block-scaled early integration, `IPF-Lasso`, `Block Forest`, latent factors, inner-OOF stacking (§11.4). |
| **Incomplete modality overlap (MNAR)** | ~200 patients lack RPPA; ~311–343 early cases have HM27 instead of HM450; dropout may correlate with TSS/era/ER. | Dual cohort policy + explicit MCAR/MAR/MNAR missingness audit (§7.4). |
| **Batch & site shortcuts** | Tissue Source Sites (TSS) and sequencing plates may correlate with ER prevalence; random CV leaks site artifacts. | Ban global ComBat; run Leave-TSS-Out CV sensitivity (§9.2, §12.3). |
| **Tumor purity & immune confounding** | ER− (basal-like) tumors carry higher tumor-infiltrating lymphocytes (TILs); bulk profiles reflect mixtures. | Report ASCAT3 purity + immune score distributions; covariate-adjusted screening (§9.1, §10.2). |
| **Optimism & leakage** | Screening features, imputing, scaling, tuning, or fitting SMOTE/ComBat outside CV inflates AUC by 0.05–0.20. | Single nested CV pipeline object + automated leakage unit tests + label-permutation null (§12.4). |

---

## 3. Research Questions and Falsifiable Hypotheses

### 3.1 Research Questions

- **Primary RQ (Track B — Complementarity Beyond Target Proxies):** When direct receptor proxies (*ESR1*, ER-α, *PGR*/PR) are removed, does a pre-specified block-aware multi-omics model achieve practically and statistically superior classification of clinical ER status over the best pre-specified unimodal model on the identical patient cohort?
- **Benchmark Reference RQ (Track A — Full-Feature Ceiling):** With all molecular features retained, how do multi-omics models compare against the best unimodal model **and** against single-feature *ESR1* mRNA, single-feature ER-α RPPA, and clinical-only baselines?
- **Secondary RQs:** What is the unimodal predictive hierarchy? Which non-proxy molecular features remain reproducibly associated with ER status after confounder adjustment and FDR control? Do integrated models reduce fold-to-fold variance? Do identified features enrich biologically coherent pathways beyond matched background universes? How well do models and feature effect sizes transport to independent cohorts?

### 3.2 Confirmatory Hypotheses (Family-Wise Error Rate $\alpha = 0.05$, Holm–Bonferroni Adjusted)

To prevent post-hoc "winner's curse" selection across models and integration strategies, **one primary multi-omics architecture** (`M_multi*`: pre-specified **IPF-Lasso** across all 5 blocks, *selected strictly for statistical convexity, low variance, and native block-penalty handling before data modeling*) is contrasted against **one primary unimodal comparator** (`M_uni*`: **Elastic Net on RNA-seq**, fixed *a priori* based on established breast cancer literature; sensitivity comparisons against the empirically best unimodal modality are labeled *secondary/exploratory*).

| ID | Track | Estimand ($\Delta$) | Null Hypothesis ($H_0$) | Alternative Hypothesis ($H_1$) | MCID ($\delta_{\min}$) | Primary Test |
| :---: | :---: | :--- | :--- | :--- | :---: | :--- |
| **H1a** | **Track B** *(Primary biological complementarity)* | $\mathbb{E}[\text{ROC-AUC}(M_{\text{multi}}^*) - \text{ROC-AUC}(M_{\text{uni}}^*)]$ on common cohort, Tier B1 proxies ablated | $\Delta_B \le \delta_{\min, B}$ | $\Delta_B > \delta_{\min, B}$ | **0.02** | One-sided Nadeau–Bengio corrected resampled $t$-test ($M = 100$) |
| **H1b** | **Track A** *(Primary full-feature benchmark)* | $\mathbb{E}[\text{ROC-AUC}(M_{\text{multi}}^*) - \text{ROC-AUC}(M_{\text{uni}}^*)]$ on common cohort, full features | $\Delta_A \le \delta_{\min, A}$ | $\Delta_A > \delta_{\min, A}$ | **0.01** | One-sided Nadeau–Bengio corrected resampled $t$-test ($M = 100$) |

> [!NOTE]
> Testing **both** superiority against $0$ (statistical difference) and superiority against $\delta_{\min}$ (practical significance) distinguishes *"statistically distinguishable"* from *"meaningfully better."* Track A is expected to approach saturation; failure to reject $H_{0,A}$ is an informative, publishable **negative benchmark result**, not a protocol failure. **A parallel non-inferiority / difference test on Scaled Brier Score (IPA)** will be co-reported alongside ROC-AUC to capture calibration quality.

### 3.3 Secondary Hypotheses (Multiplicity-Controlled Within Each Family)

- **$H_2$ (Unimodal Hierarchy):** Pairwise differences in outer-CV ROC-AUC and Scaled Brier Score exist among individual modalities (E1–E4 + DNA split into mutations vs. CNA) on the common cohort ($H_0: \mu_i = \mu_j$; two-sided Nadeau–Bengio $t$-test, Holm–Bonferroni across all $\binom{5}{2} = 10$ pairs).
- **$H_3$ (Confounder-Adjusted Molecular Associations):** For each modality $m$, at least one non-proxy feature rejects $H_{0,f}: \beta_{f,\text{ER}} = 0$ after adjusting for tumor purity, age, and major technical batch covariates ($q < 0.05$, per-modality Benjamini–Hochberg; Benjamini–Yekutieli sensitivity).
- **$H_4$ (Prediction Stability / Variance Reduction):** Across repeated outer CV splits, $M_{\text{multi}}^*$ exhibits lower fold-to-fold variance in pooled-repeat Brier score (or ROC-AUC) than $M_{\text{uni}}^*$ ($H_0: \sigma^2_{\text{multi}} \ge \sigma^2_{\text{uni}}$; paired bootstrap ratio test on repeat-level variance, $\ge 5{,}000$ resamples).
- **$H_5$ (Biological Coherence vs. Matched Universe):** Positive control: under Track A RNA-seq differential expression, MSigDB `HALLMARK_ESTROGEN_RESPONSE_EARLY` and `HALLMARK_ESTROGEN_RESPONSE_LATE` achieve FDR $q < 0.01$ with positive normalized enrichment scores (NES > 0 in ER+ vs. ER−). Discovery test: under Track B, non-proxy ranked signatures enrich ≥ 1 MSigDB Hallmark/Reactome pathway ($q < 0.05$, exact tested-feature universe; `gometh` for HM450).
- **$H_6$ (External Transportability):** Effect sizes ($\hat{\beta}_f$ or moderated $t$-statistics) of top discovery features replicably measured in METABRIC and prospective CPTAC-BRCA show positive Spearman correlation ($\rho > 0$, permutation $p < 0.05$) with discovery effect sizes, and frozen Track A/B models maintain discrimination strictly above chance (95% DeLong/bootstrap CI lower bound > 0.50).

---

## 4. Study Objectives

1. **Cohort & Data Audit:** Construct a version-pinned, patient-level female primary TCGA-BRCA cohort with documented barcode resolution, ER-IHC adjudication, platform separation (HM450 vs. HM27), Nottingham grade source curation, and MCAR/MAR/MNAR missingness audit.
2. **Confounder Diagnostics:** Quantify tumor purity, immune infiltration, TMB, TSS, and plate confounding across modalities before any predictive modeling.
3. **Reference Baselines:** Benchmark trivial prevalence, clinical-only, univariate *ESR1* mRNA, and univariate ER-α RPPA baselines prior to multi-feature modeling.
4. **Controlled Multi-Omics Benchmark:** Execute Experiments E0–E10 across Tracks A and B under identical patients, identical outer splits, identical compute budgets, and zero-leakage nested CV.
5. **Hard-Case & Sensitivity Stress Tests:** Evaluate Track C subgroups (IHC–RNA discordant tumors, ER-low 1–10% where recoverable, HER2-stratified, HM27+HM450 union, male BRCA sensitivity, and Leave-TSS-Out CV).
6. **Inference, Calibration & Stability:** Report discrimination, proper scoring rules, Van Calster calibration hierarchy (Levels 1–3), DCA, variance-corrected hypothesis tests, and Nogueira feature stability $\hat{\Phi}$.
7. **Bias-Corrected Biology:** Perform modality-matched, covariate-adjusted biomarker screening, GSEA/Reactome/`gometh` enrichment, and degree-aware network analysis with strict non-causal framing.
8. **Independent External Validation:** Evaluate zero-shot transfer, recalibration, and effect-size concordance in METABRIC and prospective CPTAC-BRCA only.
9. **Open-Science Release:** Deliver a containerized, CI-tested, TRIPOD+AI-documented GitHub repository with Zenodo DOI, pre-registration lock, and negative-result transparency.

---

## 5. Study Design and Experimental Tracks

### 5.1 Overall Design

**ERBench-BRCA** is a retrospective, observational, computational diagnostic-benchmark and biomarker-discovery study using publicly available de-identified datasets. In compliance with **TRIPOD+AI (2024)**, **PROBAST+AI (2025)**, and **DOME (2021)**, model development, internal validation, and external validation follow locked pre-specified procedures. No clinical diagnostic claim or treatment recommendation is made.

### 5.2 Three-Track Benchmarking Architecture

| Track | Feature Scope | Scientific Purpose | Inference Role |
| :---: | :--- | :--- | :--- |
| **Track A** *(Full-Feature Reference)* | All QC-passed features across modalities (including *ESR1*, ER-α, *PGR*, PR) | Establish upper-bound discrimination; verify pipeline beats/matches univariate *ESR1* & ER-α; positive-control pathway check. | Co-primary estimand ($H_{1b}$), benchmark sanity check |
| **Track B** *(Target-Proxy-Ablated)* | **Tier B1 (Primary):** removes *ESR1* (all layers), ER-α RPPA, *PGR* (all layers), PR RPPA.<br>**Tier B2 (Sensitivity):** additionally removes canonical ER pioneer/luminal effectors (`FOXA1`, `GATA3`, `XBP1`, `CA12`, `SLC39A6`, `TFF1`, `AGR2`). | Test whether multi-omics integration captures **genome-/proteome-/epigenome-wide complementary biology** beyond direct assay proxies. | **Primary biological complementarity test ($H_{1a}$)** |
| **Track C** *(Hard-Case & Subgroup Stress Tests)* | Pre-specified slices: (i) IHC–RNA discordant cases (top-decile absolute residual of univariate *ESR1* model); (ii) ASCO/CAP 2020 ER-low (1–10% IHC) if pathology % is available; (iii) HER2+ vs. HER2− strata; (iv) Leave-TSS-Out CV. | Test where multi-omics genuinely matters clinically (ambiguous/borderline tumors) and audit site-shortcut fragility. | Exploratory / diagnostic stress test |

> [!TIP]
> **Optional Secondary Non-Ceiling Endpoints (Future/Extension Scope Only):** If ER classification reaches ceiling under Track A as anticipated, the *identical* ERBench-BRCA pipeline can later benchmark **PR status**, **HER2 status**, **PAM50 Basal vs. Non-basal**, or **Progression-Free Interval (PFI, PanCanAtlas CDR)**—tasks with greater predictive headroom where multi-omics comparisons carry substantially higher statistical power. These endpoints are **strictly outside** the primary confirmatory ER analysis unless separately pre-registered as Protocol v3.1.

---

## 6. Data Sources, Exact Pipelines, and Compatibility Matrix

### 6.1 Primary Discovery Dataset: TCGA-BRCA (NCI GDC Harmonized, GRCh38)

Exact GDC Data Release version, API query JSON, file UUIDs, and MD5 checksums will be pinned in `manifests/gdc_manifest.tsv` during Phase 1.

| Data Layer | GDC Workflow / Source | Platform & Reference | Approx. Unique Cases* | Key Technical Notes & Traps |
| :--- | :--- | :--- | :---: | :--- |
| **Clinical & Pathology** | GDC Clinical TSV + BCR XML + Biotab | Clinical IHC / Pathology | ~1,098 | Standard GDC XML **lacks structured Nottingham histologic grade**! Obtain curated grade from **Heng et al. (2017)** / **Thennavan et al. (2021)** supplementary tables if summarizing grade. |
| **RNA Expression** | `STAR - Counts` (unstranded raw counts + TPM) | Illumina HiSeq / GENCODE v36 (60,660 genes) | ~1,095 (~1,118 tumor, ~113 normal aliquots) | Retain primary solid tumor (`01`) only for modeling; use raw counts for `DESeq2`/`edgeR`/`limma-voom`, **never** FPKM for differential expression. |
| **Somatic Mutations** | `Aliquot Ensemble Somatic Variant Merging and Masking` (`.maf.gz`) | WES (GRCh38) | ~980–1,000 | Public masked MAF only; record variant callers; derive **TMB** per sample for confounder adjustment. |
| **Copy-Number Alterations** | `ASCAT3` allele-specific segments (primary) | Affymetrix SNP 6.0 (GRCh38) | ~1,060–1,084 aliquots | Also supplies **tumor purity & ploidy** estimates! Map segments to gene-level log2/copy-state values deterministically; document `ASCAT2` vs. `ASCAT3` release. |
| **Protein Abundance** | GDC RPPA / TCPA PanCanAtlas level-4 (`TCGA-RPPA-pancan-clean.txt`) | Reverse Phase Protein Array (~200–218 validated antibodies) | ~881 | **Directly contains `ER-alpha` and `PR` antibodies!** Audit antibody validation status (`Validated` / `Use with Caution` / `Under Evaluation`); verify aliquot-to-patient mapping. |
| **DNA Methylation** | `SeSAMe` pipeline (level-3 beta values) | **HM450** (~485k CpGs; primary) vs. **HM27** (~27k CpGs; legacy) | ~783 HM450 + ~343 HM27 aliquots (~1,097 combined) | **Do NOT naively merge HM27 and HM450** (drops ~94% of probes and introduces severe era/TSS batch confounding). Primary = **HM450 only**; union on shared probes = sensitivity analysis only. |

*\*Approximate published GDC/PanCanAtlas literature ranges; locked Phase 1 counts replace all approximate values.*

### 6.2 External Validation Datasets (Strictly Independent Cohorts Only)

| Cohort | Reference | Approx. Sample Size (ER+ / ER−) | Modalities Available | Platform / Alignment Gap vs. TCGA-BRCA | External Validation Role |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **METABRIC** | Curtis et al. (*Nature*, 2012); Pereira et al. (*Nat. Commun.*, 2016) | ~1,980 primary (~1,450–1,508 ER+ / ~350 ER−; *exact filtered count verified in Phase 1*) | Microarray RNA (Illumina HT-12), targeted DNA seq (**173-gene panel**), SNP6 CNA, RRBS methylation subset (~1,538 tumors); **NO proteomics** | Microarray ≠ RNA-seq; 173-gene panel ≠ WES; RRBS ≠ HM450; **zero RPPA overlap** | External validation of **RNA**, **CNA**, **restricted 173-gene mutations**, **RNA+CNA**, and gene-level **methylation concordance** (no 4-omics transfer claimed). |
| **CPTAC-BRCA (Prospective)** | Krug et al. (*Cell*, 2020) | **N = 122** treatment-naive primary (**~81 ER+ / ~39 ER−**, 120 with known ER) | Deep **TMT MS global proteomics**, phosphoproteomics, acetylomics, WES, RNA-seq; **NO core matched methylation array** | **TMT MS ≠ RPPA** (far deeper, ~10k proteins vs. ~200 antibodies; different dynamic range/missingness); small $N$ limits precision | External validation of **RNA**, **WES mutations**, **protein abundance concordance** (gene-mapped overlap of ~150–180 RPPA proteins), and **RNA+Protein concordance** (wide CIs expected). |
| **CPTAC-BRCA (Retrospective)** | Mertins et al. (*Nature*, 2016) | 105 TCGA tumors (77 high-QC proteomes) | iTRAQ proteomics + TCGA multi-omics | **100% patient overlap with TCGA-BRCA** | **STRICTLY EXCLUDED** from external validation to prevent catastrophic patient-level leakage! |

> [!CAUTION]
> **Preventing Silent Patient Overlap:** Before running any external validation script, cross-verify zero shared participant identifiers, study accession tags, or biospecimen provenance between TCGA-BRCA and both METABRIC and prospective CPTAC-BRCA. For prospective CPTAC-BRCA ($n_1 \approx 81, n_0 \approx 39$), report 95% confidence intervals explicitly; **do not** perform underpowered superiority claims for $\Delta\text{AUC} \le 0.02$ on this cohort.

---

## 7. Study Population, Eligibility, and Biospecimen Rules

### 7.1 Inclusion Criteria (Primary Cohort)
1. Confirmed TCGA-BRCA participant with identifiable 12-character barcode (`TCGA-XX-YYYY`).
2. **Female** sex (`sex == "female"` / `gender == "FEMALE"`). *Rationale:* ~12 male TCGA-BRCA cases exhibit distinct endocrine/hormonal biology and sex-chromosome methylation profiles; documented separately and tested only if overlap permits.
3. **Primary solid tumor** specimen only (TCGA sample-type code **`01`**).
4. Documented, unambiguous binary clinical ER IHC status (`Positive` or `Negative`).
5. **Treatment-naive** primary tumor (verify zero prior neoadjuvant systemic therapy flags per TCGA eligibility criteria; exclude any flagged exception).
6. Passes modality-specific QC requirements for at least one molecular layer.

### 7.2 Exclusion Criteria
1. Metastatic (`06`), recurrent (`02`), or solid-tissue normal (`11`) specimens from primary modeling.
2. Male participants in primary analysis (count and ER breakdown reported in CONSORT table).
3. Missing, `"Not Evaluated"`, `"Indeterminate"`, `"Equivocal"`, or irreconcilably conflicting ER IHC annotations.
4. Prior neoadjuvant therapy, synchronous contralateral duplicate entry, or unresolvable patient-to-specimen mapping.
5. Molecular aliquots failing pre-locked modality QC thresholds (§9.3).

### 7.3 Deterministic Duplicate-Specimen Tie-Breaking Rule
All downstream splits are strictly grouped at the **12-character patient barcode (`TCGA-XX-YYYY`)**. When a single patient has multiple eligible primary-tumor aliquots for a modality, select **exactly one** deterministically using the following locked precedence (never by outcome or model performance):
1. Prefer sample vial **`01A`** over `01B` / `01C` (FFPE-free / higher tissue integrity).
2. If tied, select the specimen with the **highest histopathologist tumor nuclei percentage** (or ASCAT3 purity where pathology nuclei % is absent).
3. If still tied, select the **highest aliquot QC metric** (RNA: library size; HM450: lowest failed-probe fraction; WES: mean target coverage; RPPA: highest valid antibody count).
4. If still tied, select the **lexicographically first** TCGA barcode.

### 7.4 Historical ER Assay Cutoffs & Missingness Mechanism Audit
- **ASCO/CAP Cutoff Drift (2010 & 2020):** Legacy TCGA cases accrued pre-2010 may have been scored using a **10%** IHC positivity threshold, whereas post-2010 cases use **1%** (ASCO/CAP 2010/2020). Where pathology XML/notes contain percentage staining (`percent_tumor_cells_staining_positive` or equivalent), extract it and flag **ER-low positive (1–10%)** cases for Track C sensitivity analysis; explicitly document the inability to retrospectively harmonize unrecorded percentage values as a measurement-error limitation.
- **Missingness Mechanism Audit (MCAR / MAR / MNAR):** For each modality (especially **RPPA dropout**, ~200 missing cases, and **HM450 vs. HM27 assignment**), fit a logistic regression predicting `observed (1/0)` from ER status, age, pathologic stage, histologic subtype (IDC/ILC/other), diagnosis year, and TSS (top sites grouped). Report odds ratios, AUC of missingness prediction, and Cramér's $V$. Any significant association ($q < 0.05$) triggers mandatory reporting of potential selection bias between the **modality-specific** and **common-cohort** benchmarks.

### 7.5 Dual Cohort Comparison Policy & Sample Flow

```mermaid
flowchart TD
    A["TCGA-BRCA GDC Cohort (~1,098 patients)"] --> B{"Primary Eligibility Filter"}
    B -->|Exclude| X1["Male (~12), missing/indeterminate ER (~30-50),\nneoadjuvant/duplicate/non-01 specimens"]
    B -->|Retain| C["Curated Female Primary ER-Labeled Cohort\n(Exact N locked in Phase 1)"]
    C --> D1["Modality-Specific Cohorts\n(RNA, Mut, CNV, RPPA, HM450)\n[Maximal statistical power per layer]"]
    C --> D2["Strict Complete-Case Common Cohort\n(RNA ∩ Mut ∩ CNV ∩ RPPA ∩ HM450)\n[Exact N ~ 600-750; FAIR integration test]"]
    C --> D3["Sensitivity: HM27+HM450 Shared-Probe Cohort\n& Pairwise-Overlap Cohorts"]
    D2 --> E["10x10 Repeated Stratified Nested CV\n(Inner 5-fold CV for all fitting)"]
    D1 --> F["Descriptive & Unimodal Capacity Benchmarks\n(Separate from H1a/H1b delta tests)"]
```

> [!WARNING]
> **Fair Comparison Rule:** Primary hypothesis tests ($H_{1a}, H_{1b}, H_2, H_4$) are executed **exclusively on the identical strict common-cohort patient set** (`D2`). Modality-specific cohorts (`D1`) are reported separately as capacity/data-availability benchmarks and are **never** subtracted directly against `D2` models.

---

## 8. Outcome Definition, Target-Proxy Lists, and Feature Representations

### 8.1 Primary Outcome Adjudication (`ER_IHC`)
- Binary target: **`ER_IHC = 1` (ER-Positive)**, **`ER_IHC = 0` (ER-Negative)**.
- Source precedence (locked before modeling): (1) GDC/BCR clinical XML `breast_carcinoma_estrogen_receptor_status`, cross-checked against (2) BCR biotab `er_status_by_ihc` and (3) GDC clinical TSV / PanCanAtlas clinical table. Any **conflict** between sources is manually inspected against source fields (and pathology record if available); unresolved conflicts are excluded and listed in `logs/er_adjudication_conflicts.tsv`.
- **Co-annotated receptor variables** (`PR_IHC`, `HER2_IHC`, PAM50 intrinsic subtype) are extracted strictly for descriptive Table 1 and sensitivity stratification—**never** included as model predictors in primary experiments (PR correlates ~0.80–0.85 with ER and leaks receptor biology).

### 8.2 Target-Proxy Ablation Lists (Track B)
- **Tier B1 — Direct Assayed Target & Immediate Clinical Proxy (Primary Track B):**
  - Gene symbol & Ensembl ID: **`ESR1`** (RNA, mutation, CNV, all promoter/gene-body HM450 probes annotated to `ESR1`), **`PGR`** (RNA, mutation, CNV, all HM450 probes annotated to `PGR`).
  - RPPA analytes: **`ER-alpha`** (total and phospho-ER-α variants, e.g., `ER-alpha_pS118`), **`PR`**.
- **Tier B2 — Extended Canonical ER Regulon (Sensitivity Track B):**
  - Tier B1 plus: **`FOXA1`**, **`GATA3`**, **`XBP1`**, **`CA12`**, **`SLC39A6`**, **`TFF1`**, **`AGR2`**, **`CCND1`** (all corresponding RNA/DNA/CNA/HM450/RPPA features, including `GATA3` protein and `FOXA1` if present on RPPA).
- *Note:* Exact Ensembl IDs, Illumina cg-probe IDs (via official Illumina HM450 manifest / Zhou et al. annotation), and TCPA antibody strings are exported to `config/proxy_ablation_manifest.json` during Phase 1 and verified by unit test prior to modeling.

### 8.3 Modality-Specific Feature Representations

| Modality | Raw Unit | Primary ML Representation | In-Fold Filtering / Normalization (Strictly Training Fold!) | Alternative Sensitivity Representation |
| :--- | :--- | :--- | :--- | :--- |
| **RNA-seq** | `STAR - Counts` (raw gene counts) | **Protein-coding genes**, library-size normalized **`log2(CPM + 1)`** (with optional TMM size factor learned on train) or frozen `VST` | Retain genes with CPM ≥ 1 in ≥ 20% of training samples; drop zero/near-zero variance; **z-score** using train μ, σ. | Top $k \in \{500, 2000, 5000\}$ most variable genes (unsupervised, train-only) or supervised `limma-voom` top-$k$. |
| **Somatic Mutations** | Masked MAF (GRCh38) | Binary gene-level matrix (`1` = ≥ 1 non-synonymous/truncating/splice variant) | Retain genes mutated in ≥ 2% (or ≥ 10 cases) of training samples; append log1p(TMB) as optional covariate sensitivity. | Cancer-driver-filtered panel (e.g., IntOGen / OncoKB BRCA drivers) or pathway-burden matrix. |
| **CNA** | `ASCAT3` allele-specific segments | Gene-level weighted mean **log2 copy-number ratio** relative to sample ploidy (continuous, outlier-winsorized at train p1/p99) | Drop constant genes / zero-variance; z-score on train μ, σ. | Discrete states (`-2, -1, 0, +1, +2`) or GISTIC2-like focal segment bins; arm-level aneuploidy score. |
| **RPPA Proteomics** | PanCanAtlas level-4 normalized intensities | Antibody-level continuous expression matrix (validated analytes only) | Exclude analytes with > 20% missingness in train; **median/KNN impute** (fit on train) + z-score on train μ, σ. | Include `"Use with Caution"` antibodies (sensitivity); total-protein-only (exclude phospho-antibodies). |
| **DNA Methylation (HM450)** | SeSAMe beta values $\beta \in [0, 1]$ | **M-values**: $M = \log_2\left(\frac{\text{clip}(\beta, \epsilon, 1-\epsilon)}{1 - \text{clip}(\beta, \epsilon, 1-\epsilon)}\right)$ with $\epsilon = 10^{-6}$, masked probes removed | **Pre-split static masking** (Zhou et al., 2017): drop chrX/chrY, SNP-overlapping, cross-reactive, non-CG (`ch`/`rs`) probes. **In-fold:** drop probes with > 20% NA in train, impute (train median), filter top-variance (e.g., 10,000–25,000 CpGs unsupervised) + z-score. | **Gene-promoter-aggregated** matrix (TSS1500/TSS200/5'UTR median M-value per gene) for biological comparability and lower $p/n$. |

---

## 9. Confounder Control and Quality Control Protocol

### 9.1 Tumor Purity and Microenvironment Confounding
- Extract **ASCAT3 tumor purity & ploidy** (and compute **ESTIMATE** stromal/immune scores from RNA-seq as a secondary tumor-microenvironment descriptor).
- Report purity/immune distributions stratified by ER+ vs. ER− in Table 1.
- Sensitivity check: run Track A/B **adjusted biomarker screening** including purity (+ immune score) and test whether classifier predicted probabilities correlate with tumor purity (Spearman $\rho$ within ER+ and ER− separately).

### 9.2 Batch Effects & Tissue Source Site (TSS) Auditing
- Extract TCGA **TSS code** (`barcode[5:7]`), sequencing plate/center, and batch IDs.
- Compute **Cramér's $V$** (with permutation $p$) between TSS and ER status, and variance explained ($R^2$) of top 5 principal components (PC1–PC5) per modality by TSS, plate, purity, and ER status.
- **Strict Prohibition on Global Batch Correction:** Fitting `ComBat`, `limma::removeBatchEffect`, or quantile normalization on the **full dataset prior to CV splitting** is **strictly forbidden** because it leaks test-set distribution (and, if `mod` includes ER, label information!) into training data.
- **Confounding Quantification:** Rather than risking over-correction of true biological-by-site variance, primary CV retains un-adjusted train-only-scaled data **while executing a mandatory Leave-TSS-Out / Stratified GroupKFold CV sensitivity analysis** (§12.3). Any performance drop > 0.03 ROC-AUC under Leave-TSS-Out flags substantive site-batch shortcutting.

### 9.3 Modality-Specific QC Thresholds (Locked Before Modeling)
- **RNA-seq:** Verify library size, GC/mapping QC flags in GDC STAR logs, zero duplicate-aliquot collisions, outlier PCA Mahalanobis distance audit (> 4 SD inspected manually, excluded *only* for documented technical artifact, never biological subtype).
- **Somatic Mutations:** Exclude hyper-mutated technical artifact samples *only* if flagged by GDC QC; retain genuine hypermutators (e.g., POLE/MSI-like) and run sensitivity excluding top 1% TMB.
- **CNA:** Verify ASCAT3 successful convergence / goodness-of-fit flag; document failed purity/ploidy fits.
- **RPPA:** Remove samples flagged by TCPA QC and duplicate vials; inspect missingness per sample (exclude sample if > 20% missing across panel).
- **HM450:** SeSAMe `pOOBAH` detection-p masking (standard GDC pipeline); exclude samples with > 20% masked probes after static Zhou et al. probe filtering.

---

## 10. Statistical Analysis Plan (SAP)

### 10.1 Descriptive Analysis (Table 1)
Summarize the full eligible cohort, each modality-specific cohort, and the strict common cohort using median (IQR) for continuous variables and $n$ (%) for categorical variables: age at diagnosis, pathologic TNM/AJCC stage, histologic subtype (IDC/ILC/mixed/other), **Nottingham grade (from Heng et al., 2017 / Thennavan et al., 2021 — explicitly noting missingness if uncurated)**, PR status, HER2 status, PAM50 subtype (if PanCanAtlas/curated), ASCAT3 purity & ploidy, TMB, diagnosis year era (pre-2010 vs. ≥ 2010), top TSS sites, and UpSet plot of 5-modality overlap.

### 10.2 Modality-Appropriate Differential Biomarker Screening (Exploratory & In-Fold)
Generic Student's $t$-tests are **not used**. All tests use **two-sided** alternatives, report **effect sizes + 95% CIs**, and fit **confounder-adjusted models** (covariates: `age`, `ASCAT3_purity`, and top batch factor / era where sample size permits; unadjusted comparisons reported as secondary):

| Modality | Statistical Model | Effect Size Reported | Distributional Rationale |
| :--- | :--- | :--- | :--- |
| **RNA-seq** | **`limma-voom`** empirical Bayes moderated $t$-test (sensitivity: `DESeq2` Wald test) | $\log_2$ fold change ($\log_2\text{FC}$) + 95% CI | Overdispersed NB counts with mean–variance heteroscedasticity; `voom` scales cleanly inside CV. |
| **DNA Methylation (HM450)** | **`limma`** moderated $t$-test on **M-values** (also report $\Delta\beta$ mean difference for interpretability) | $\Delta M$ + 95% CI and $\Delta\beta$ | $\beta$ is bounded $[0,1]$ and heteroscedastic near 0/1; $M$-values stabilize variance. |
| **RPPA Proteomics** | **`limma`** moderated $t$-test (unadjusted sensitivity: **Welch's** $t$-test, never Student's equal-variance $t$) | Standardized mean diff (Hedges' $g$) + 95% CI | Continuous relative log-intensities; empirical Bayes shares variance across ~200 proteins. |
| **Somatic Mutations** | **Logistic regression** (`ER ~ mutation + log1p(TMB) + age + purity`) with Firth bias reduction for sparse cells; unadjusted sensitivity: **Fisher's exact test** | Adjusted Odds Ratio (aOR) + 95% CI | Binary sparse counts; ER− tumors have higher baseline TMB, confounding raw mutation frequency. |
| **CNA** | **`limma`** moderated $t$-test on continuous gene-level $\log_2$ ratio adjusted for **ploidy + purity** (sensitivity: Mann–Whitney $U$ / proportional-odds model) | Purity/ploidy-adjusted $\Delta\log_2\text{CN}$ + 95% CI | Chromosomal instability (CIN) differs between ER+ and ER−; adjusting separates focal vs. global effects. |

*Strict Separation Rule:* Descriptive discovery-cohort screening tables are **never** fed into ML pipelines. Whenever univariate screening is used for predictive feature selection, it executes **exclusively inside each inner/outer training fold**.

### 10.3 Multiple Testing Control
- **Primary:** Benjamini–Hochberg (BH) false discovery rate (FDR) computed **separately within each modality** ($m_{\text{RNA}}, m_{\text{Meth}}, m_{\text{RPPA}}, m_{\text{Mut}}, m_{\text{CNV}}$), preventing ~250k HM450 CpGs from drowning out ~200 RPPA antibodies. Report exact $m_k$, $\pi_0$ estimate (Storey $q$-value diagnostic), and number of discoveries at $q < 0.05$ and $q < 0.01$.
- **Sensitivity (Dependence):** **Benjamini–Yekutieli (BY)** FDR for arbitrarily dependent tests (co-expression networks, correlated adjacent CpGs), plus **global pan-modality BH** across $\sum_k m_k$ tests.

### 10.4 Cross-Modal Correlation & Redundancy Analysis
- **Cis-regulatory concordance** (same gene across RNA ↔ CNA, RNA ↔ promoter methylation, RNA ↔ RPPA protein): Spearman $\rho$ and **partial Spearman $\rho$** adjusting for tumor purity, stratified by ER status.
- **Global cross-block structure:** Modified RV coefficient / regularized canonical correlation (rCCA) + unsupervised PCA/MOFA+ variance decomposition across modalities (strictly descriptive; **never** cited as predictive validation).

---

## 11. Machine Learning and Multi-Omics Integration Framework

### 11.1 Mandatory Baseline Ladder (Executed Before Complex Models)

| ID | Baseline Model | Features | Purpose |
| :---: | :--- | :--- | :--- |
| **B0** | Prevalence-only dummy classifier | None (intercept = training prevalence) | Floor sanity check (AUC = 0.50; Brier = $\pi(1-\pi)$) |
| **B1** | Clinical-only L2 Logistic Regression | Age, AJCC stage, histologic type *(excludes PR/HER2; sensitivity adds PR/HER2)* | Non-molecular clinical benchmark |
| **B2** | **Univariate *ESR1* mRNA** | `ESR1` log2-CPM only (logistic / threshold) | **Track A ceiling reference** — tests if multi-omics beats one gene! |
| **B3** | **Univariate ER-α RPPA** | `ER-alpha` antibody only (logistic / threshold) | **Track A direct protein target reference** |
| **B4** | Simple linear model (L2 Logistic) | Single modality (each block) | Ensures nonlinear models justify added complexity |

### 11.2 Candidate Learning Algorithms
1. **L2-regularized Logistic Regression** (low-variance linear anchor).
2. **Elastic Net** (`α ∈ [0.1, 1.0]`, tuned inside inner CV; primary unimodal comparator `M_uni*` on RNA-seq).
3. **Support Vector Machine** (Linear kernel primary; RBF kernel secondary; Platt probability calibration inside inner-OOF).
4. **Random Forest** (unimodal) / **`Block Forest`** (Hornung & Wright, 2019; block-aware feature-subsampling for multimodal).
5. **Gradient Boosting (`XGBoost` / `LightGBM`)** (depth-constrained trees to limit overfitting under $p \gg n$; exact hyperparameter search space fixed in `config/search_spaces.yaml`).
6. **Deep Learning Gate (Conditional — NOT Default):** Multi-omics neural architectures (e.g., modality-specific encoders with dropout + variational/contrastive fusion) will be added **only as an exploratory appendix experiment** if Phase 1 confirms complete-case $N \ge 600$ and a dedicated compute budget permits fair tuning; no DL model may enter confirmatory tests $H_{1a}/H_{1b}$.

### 11.3 Complete Experiment Matrix (E0–E10)

Treating somatic mutations (**Mut**) and copy-number alterations (**CNV**) as distinct genomic blocks gives **5 molecular blocks**: RNA, Mut, CNV, RPPA, HM450.

| Exp. | Molecular Blocks | Category | Purpose |
| :---: | :--- | :--- | :--- |
| **E0** | B0, B1, B2, B3 | Reference Baselines | Floor, clinical, and direct single-target benchmarks |
| **E1** | RNA only | Unimodal | Primary unimodal comparator (`M_uni*` = Elastic Net) |
| **E2a** | Mut only | Unimodal | Somatic mutation signal alone |
| **E2b** | CNV only | Unimodal | Copy-number signal alone |
| **E2** | Mut + CNV (DNA combined) | Genomic bimodal | Combined DNA alteration comparison vs. E2a/E2b |
| **E3** | RPPA only | Unimodal | Functional proteomics (~200 antibodies; Track A includes `ER-alpha`) |
| **E4** | HM450 Methylation only | Unimodal | Epigenetic regulation (chrX/Y masked) |
| **E5** | RNA + DNA (Mut, CNV) | Pairwise w/ RNA | Incremental genomic value over RNA |
| **E6** | RNA + RPPA | Pairwise w/ RNA | Incremental proteomic value over RNA *(also CPTAC-compatible)* |
| **E7** | RNA + HM450 | Pairwise w/ RNA | Incremental epigenetic value over RNA |
| **E8** | **DNA + HM450** *(non-RNA)* | Non-RNA pair | **Tests integration without RNA anchor** (critical for Track B!) |
| **E9** | **DNA + RPPA** & **RPPA + HM450** | Non-RNA pairs | Completes symmetric pairwise matrix |
| **E10** | **All 5 Blocks (RNA + Mut + CNV + RPPA + HM450)** | Full Multi-Omics | Primary multi-omics model (`M_multi*` = `IPF-Lasso`) |

### 11.4 Anti-Drowning Integration Strategies

| Strategy | Specific Methods | How Modality Drowning & Leakage Are Prevented |
| :--- | :--- | :--- |
| **Early (Naive)** | Simple concatenated z-scored matrices | Negative-control reference showing what happens *without* block awareness. |
| **Early (Block-Aware)** | **(i) L2-block-normalized concatenation** (divide each block by $\sqrt{p_m}$); **(ii) `IPF-Lasso` (Boulesteix et al., 2017)** *(primary `M_multi*` — separate L1 penalty $\lambda_m$ per block)*; **(iii) `Block Forest` (Hornung & Wright, 2019)** | Equalizes per-block norm/regularization or split-selection probability so 200-feature RPPA is not crushed by 25,000 CpGs. Penalty weights tuned **strictly inside inner CV**. |
| **Intermediate** | **(i) `DIABLO` / sGCCA** (`mixOmics`; supervised sparse latent components); **(ii) `MOFA+`** (unsupervised factor model fitted on train fold, projected onto validation fold) | Reduces blocks to matched low-dimensional latent factors ($K$ tuned in inner CV). **Projection step verified strictly unidirectional (train → val).** |
| **Late (Stacking)** | **Super Learner / Regularized Meta-Logistic** (non-negative weights, L2-penalized) | Meta-learner trains **strictly on inner-CV out-of-fold probabilities** from each unimodal base model — **never** on in-sample predictions (which over-weight overfitted blocks!). |

*Equal Compute & Tuning Budget Rule:* Every model family and integration strategy receives the **same inner-CV split count and comparable hyperparameter budget** (logged in `logs/compute_budget.csv`) so multimodal wins cannot reflect asymmetric tuning effort.

---

## 12. Validation Architecture, Power Analysis, and Leakage Prevention

### 12.1 Primary Internal Validation: 10×10 Repeated Stratified Nested Cross-Validation

We **do not** carve out a tiny 20% single hold-out test split inside TCGA-BRCA. On $N \approx 700$ complete cases (~23% ER−), a single 20% split leaves only **~32 ER− events**, inflating ROC-AUC variance by ~5× compared to the full cohort (§12.2) and providing negligible power to detect $\Delta\text{AUC} = 0.02$. Instead, **10×10 repeated stratified nested CV** ($R = 10$ repeats $\times$ $K_{\text{outer}} = 10$ folds $\Rightarrow M = 100$ outer evaluations; inner $K_{\text{inner}} = 5$-fold stratified CV) serves as the **primary unbiased internal estimator** (Varma & Simon, 2006), reserving METABRIC and prospective CPTAC-BRCA as true held-out external cohorts. *(Compute fallback locked pre-modeling if needed: 10×5-fold CV for expensive nonlinear models, keeping 10×10 for linear/`IPF-Lasso`.)*

```mermaid
flowchart TD
    D["Strict Common Cohort (Patient-ID Grouped, N ≈ 600–750)"] --> R["R = 10 Repeats × K = 10 Stratified Outer Folds\n(Same fixed split indices & seeds across E0–E10)"]
    R --> TR["Outer Train Fold (90% patients)\n[~540–675 patients]"]
    R --> VA["Outer Test Fold (10% patients)\n[UNTOUCHED until final fold scoring]"]
    TR --> IN["Inner 5-Fold Stratified CV\n(ALL fit steps encapsulated per inner split!)"]
    IN --> P1["1. NA drop & median/KNN imputation\n2. Unsupervised var filter / in-fold screening\n3. Scaling / L2-block norm\n4. Model fit & hyperparameter / IPF penalty tuning\n5. Inner-OOF stacking weights & Platt calibration\n6. Inner-OOF threshold choice (discrete metrics only)"]
    P1 --> REF["Refit winning config on full Outer Train\n(apply fitted pipeline to Outer Test)"]
    REF --> VA
    VA --> EV["Outer Test Scoring (M = 100 splits)\n+ Pooled OOF per repeat (10 × N predictions)"]
    EV --> INF["Nadeau–Bengio t-test (df = 99)\nVan Calster Calibration (pooled/repeat)\nNogueira Stability Φ across M = 100"]
```

### 12.2 Pre-Data-Audit Sample Size & Precision Analysis (Hanley–McNeil & Riley et al., 2020)

Using approximate planning parameters ($\pi_{\text{ER}-} = 0.23$; exact values recomputed via R `pmsampsize` once Phase 1 locks $N$):

| Scenario | $N$ (ER+ / ER−) | True AUC = 0.90: Approx. SE (95% CI half-width) | True AUC = 0.97: Approx. SE (95% CI half-width) | Implication |
| :--- | :---: | :---: | :---: | :--- |
| **TCGA Complete Cohort** *(pooled OOF)* | ~700 (539 / 161) | **0.011** (±0.022) | **0.006** (±0.011) | Adequate for $\Delta\text{AUC} \ge 0.02$ in Track B (depending on cross-model correlation $r$); **ceiling blocks** $\Delta = 0.02$ in Track A if uni AUC ≥ 0.985! |
| **Hypothetical 20% Hold-Out** *(rejected)* | ~140 (108 / 32) | **0.026** (±0.050) | **0.013** (±0.026) | **~5× higher variance**; severely underpowered for model comparisons and calibration curves. |
| **CPTAC-BRCA Prospective** *(external)* | 120 (81 / 39)* | **0.027** (±0.054) | **0.014** (±0.028) | At AUC = 0.80, SE ≈ 0.040 (±0.078). Powered for **direction & large effects**, *not* fine ΔAUC comparisons. |

*\*Published ER-annotated subset of N = 122 prospective cohort (Krug et al., 2020); verified in Phase 1.*

- **Riley et al. (2020) Overfitting Target (`pmsampsize`):** For high-dimensional modeling with $p \gg n$, classical unpenalized EPV rules fail completely; therefore **all** multi-omics models enforce strong shrinkage/regularization (global shrinkage factor target $S \ge 0.90$ checked via outer-OOF calibration slope!). Exact `pmsampsize` minimum sample size for low-dimensional baseline B1 ($p \approx 5$ clinical parameters) and expected shrinkage bounds will be logged in `reports/phase1_power_audit.md`.
- **Nadeau–Bengio Variance Inflation Factor:**
  - $10 \times 10$-fold ($M = 100$): $\frac{1}{M} + \frac{n_{\text{test}}}{n_{\text{train}}} = \frac{1}{100} + \frac{1}{9} = 0.121$ ($\sqrt{0.121} = 0.348$).
  - $10 \times 5$-fold ($M = 50$): $\frac{1}{50} + \frac{1}{4} = 0.270$ ($\sqrt{0.270} = 0.520$). *(Why 10×10 is preferred!)*

### 12.3 Sensitivity Validation: Leave-TSS-Out / Stratified GroupKFold
To measure whether apparent performance exploits hospital/site batch artifacts correlated with ER prevalence, run **5-fold Stratified GroupKFold grouped by `TSS`** (ensuring zero patients from any Tissue Source Site appear in both train and test, keeping ER prevalence balanced per fold). Report $\Delta_{\text{TSS}} = \text{AUC}_{\text{random-CV}} - \text{AUC}_{\text{TSS-grouped}}$.

### 12.4 Zero-Leakage Safeguards & Automated Verification Suite
Every pipeline script must pass **4 automated unit/control tests** before final results are accepted:
1. **Patient-ID Disjointness Assertion:** Runtime assertion verifying `set(train_patients) & set(val_patients) == set()` across every inner and outer split, and verifying `fit()` is invoked only on training indices.
2. **Label-Permutation Negative Control:** Randomly permute `ER_IHC` labels at the patient level **before** entering the entire nested CV pipeline (10 runs or 1 full `10×5` pass on E1 & E10). Expected: outer ROC-AUC centered at **0.50 ± 0.03** and **0 FDR < 0.05 discoveries**. Any AUC > 0.56 indicates silent leakage and halts execution.
3. **Synthetic Pure-Noise Control:** Replace feature matrices with i.i.d. $\mathcal{N}(0,1)$ noise ($p = 20{,}000$, identical $N$ and splits). Expected: AUC ≈ 0.50 and no spurious tuning gain.
4. **Positive-Control Check (Track A):** Track A RNA-seq must recover `ESR1` among the top 10 features and `HALLMARK_ESTROGEN_RESPONSE_EARLY/LATE` at FDR $q < 0.01$ with NES > 0. Failure flags label-inversion or indexing bugs.

### 12.5 Class Imbalance & Probability Calibration Policy
ER status in BRCA (~77% ER+, ~23% ER−) represents **mild (~3.3:1) imbalance**.
- **Prohibition on Default SMOTE / Random Oversampling:** Synthetic convex interpolation in $p \gg n$ omics generates biologically invalid mutation/CpG combinations and **severely distorts predicted probability calibration** (shifting calibration intercept toward 0.50).
- **Primary Policy:** Train on **natural cohort prevalence** without resampling (preserving calibrated posterior probabilities!). Report **cost-sensitive class weighting** (`class_weight='balanced'`) only as a secondary sensitivity check paired with **post-hoc calibration** (Platt scaling / logistic recalibration or temperature scaling fitted strictly on inner-OOF predictions).
- **Discrete Thresholds:** Selected **exclusively inside inner-OOF** optimizing pre-specified **Youden's $J$** (primary discrete threshold) or $F_1$ (secondary); never tuned on outer-test folds.

---

## 13. Model Evaluation, Calibration Hierarchy, and Formal Inference

### 13.1 Comprehensive Metric Suite

| Category | Metrics Reported | Notes & Conventions |
| :--- | :--- | :--- |
| **Discrimination (Primary)** | **ROC-AUC** (mean, SD across $M=100$, pooled-OOF per repeat, 95% CI) | Primary confirmatory metric for $H_{1a}, H_{1b}, H_2$. |
| **Strictly Proper Scoring** | **Brier Score**, **Scaled Brier Score (IPA)**, **Log-Loss (binary cross-entropy)** | Jointly penalizes poor discrimination *and* miscalibration; `IPA = 1 − Brier / Brier_null`. |
| **Imbalance-Aware** | **PR-AUC (Average Precision)** — reported for **both** `ER−` as positive event (random baseline ≈ 0.23) **and** `ER+` (baseline ≈ 0.77) | Prevents misleading high PR-AUC caused simply by high `ER+` prevalence! |
| **Calibration Hierarchy (Van Calster et al., 2019)** | **Level 1:** Calibration-in-the-large (intercept $\alpha$; $O/E$ ratio)<br>**Level 2:** Calibration slope ($\beta$; target = 1.0, $< 1$ signals overfitting)<br>**Level 3:** Flexible LOESS/spline calibration curve + **`Eavg` / `Emax`** | Computed on pooled-OOF predictions per repeat. **Hosmer–Lemeshow test is NOT used** as primary (poor power & arbitrary binning). |
| **Threshold-Dependent** | **MCC** (Matthews Correlation Coefficient), Balanced Accuracy, Sensitivity, Specificity, $F_1$, Confusion Matrix | Evaluated at **inner-OOF Youden's $J$** threshold; also report fixed 0.50 threshold for reference. |
| **Clinical Utility Context** | **Decision Curve Analysis (DCA)** net benefit curves (thresholds 0.05–0.95) | Contextualized strictly for *research benchmarking & IHC-discordance triage*, **not** clinical replacement of ER IHC. |

### 13.2 Formal Paired Statistical Comparisons

1. **Primary Method for Repeated Nested CV ($H_{1a}, H_{1b}, H_2$):** **Nadeau & Bengio (2003) corrected resampled $t$-test.** For paired differences $d_j = s_A^{(j)} - s_B^{(j)}$ across $M = R \times K$ outer splits with mean $\bar{d}$ and sample variance $s_d^2$:
   $$t_{\text{NB}} = \frac{\bar{d}}{\sqrt{\left(\frac{1}{M} + \frac{n_{\text{test}}}{n_{\text{train}}}\right) s_d^2}}, \qquad \text{df} = M - 1$$
   Naive paired $t$-tests across overlapping CV folds are **prohibited** (severe Type I error inflation).
2. **Paired DeLong's Test (Sun & Xu, 2014 fast algorithm):** Used **only** on (a) **external validation cohorts** (single evaluation per patient) and (b) single-repeat pooled-OOF sensitivity checks, **provided AUC < 0.97**.
3. **Ceiling-Boundary Safeguard (AUC ≥ 0.97):** Near 1.0, DeLong's asymptotic normal approximation degenerates. Whenever either comparator has AUC ≥ 0.97, switch to **paired stratified bootstrap** ($\ge 5{,}000$ resamples, BCa 95% CIs) and **paired sign-flip / permutation test** on out-of-fold predictions for uncertainty reporting.

---

## 14. Biomarker Stability, Explainability, and Biological Interpretation

### 14.1 Quantitative Feature Selection Stability
Across the $M = 100$ outer training folds, define the binary selection matrix $Z \in \{0, 1\}^{M \times d}$ (nonzero coefficient in Elastic Net/`IPF-Lasso`, or top-$k$ pre-specified rank for tree/kernel models) with selection frequency $\hat{p}_f = \frac{1}{M}\sum_{j=1}^M Z_{jf}$ and mean subset size $\bar{k} = \sum_{f=1}^d \hat{p}_f$. Compute the **Nogueira et al. (2018) stability estimator**:

$$\hat{\Phi}(Z) = 1 - \frac{\frac{1}{d}\sum_{f=1}^{d} \frac{M}{M-1}\hat{p}_f(1 - \hat{p}_f)}{\frac{\bar{k}}{d}\left(1 - \frac{\bar{k}}{d}\right)}$$

- $\hat{\Phi} = 0$ corresponds to random selection; $\hat{\Phi} = 1$ to perfect invariance. Report $\hat{\Phi}$ with **95% asymptotic CIs** (*explicitly noting overlapping CV folds induce positive dependence across subsets, making i.i.d.-assuming CIs **anti-conservative / overly narrow***), supplemented by pairwise **Jaccard / Kuncheva** index and **Spearman $\rho$** of full importance rankings.
- Apply **stability selection** (Meinshausen & Bühlmann, 2010): report features selected in **≥ 80%** of outer splits as *high-stability candidates* (sensitivity thresholds: 60%, 90%).

### 14.2 Collinearity-Aware Model Attribution
Tight co-expression within the luminal transcriptional program (e.g., *ESR1*–*GATA3*–*FOXA1*–*SLC39A6*) causes L1-penalized models to arbitrarily select one representative and suppress correlated partners. Therefore:
- Report **Elastic Net / `IPF-Lasso` standardized coefficients** across folds (mean, IQR, sign consistency %).
- Compute **grouped permutation importance** (permuting correlation clusters $|r| > 0.7$ jointly) and **TreeSHAP / KernelSHAP** summaries with explicit collinearity disclaimers.
- Never interpret *"feature A ranked above feature B"* as evidence that A is more biologically important or causal than a collinear partner B.

### 14.3 Bias-Corrected Pathway & Network Enrichment
- **RNA-seq & RPPA:** Ranked **`fgsea`** (MSigDB Hallmark, Reactome, KEGG; 10,000 permutations, BH $q < 0.05$) using **signed moderated $t$-statistics** against the **exact tested-feature background universe** (e.g., only the ~200 measured RPPA proteins, **not** all 20,000 human genes!).
- **HM450 DNA Methylation:** Mandatory **`missMethyl::gometh`** (Phipson et al., 2016) adjusting for the **number of CpG probes per gene** (preventing classic enrichment bias toward heavily probed neuronal/developmental genes!).
- **Somatic Mutations:** TMB-adjusted pathway mutation burden test (logistic regression per Reactome/Hallmark pathway adjusting for $\log(1+\text{TMB})$).
- **Protein–Protein Interaction Network:** STRING (pinned version, combined score ≥ 0.70, physical + functional channels separately), reporting **degree-matched permutation significance** so highly studied cancer hubs (e.g., *TP53*, *ESR1*) do not create trivial enrichment artifacts.
- **Strict Non-Causal Boundary:** Statistically associated, predictive, or stably selected features are described strictly as **candidate associative biomarkers**, never confirmed causal drivers, mechanisms, or clinically validated diagnostics.

---

## 15. External Validation and Transportability Protocol

1. **Pre-Validation Compatibility Audit:** Export `reports/external_compatibility.tsv` documenting exact gene symbol/Ensembl ID mapping (via HGNC versioned alias table), platform transformations, missing features (%), ER prevalence shift, and demographic differences (age, stage, ethnicity/ancestry where recorded) between TCGA-BRCA, **METABRIC**, and **prospective CPTAC-BRCA**.
2. **Harmonization Hygiene:** No target-label leakage! External feature harmonization uses **zero external ER labels**. Transformations evaluated separately: (a) **frozen TCGA training parameters** (ideal zero-shot); (b) **unsupervised cohort-level feature-wise z-scoring** (accounts for microarray/TMT scale shifts without seeing `ER_IHC` — *explicitly flagged as transductive cohort scaling, applicable to batch assays, not single-patient inference*).
3. **Three Distinct Evaluation Tiers (Never Conflated!):**
   - **Tier 1 — Zero-Shot Frozen Model Transfer:** Apply TCGA-trained model (re-fitted on complete common/matched feature intersection available in both cohorts!) directly to external data; report ROC-AUC, PR-AUC, Brier/IPA, calibration intercept ($O/E$), and calibration slope.
   - **Tier 2 — Label-Efficient Recalibration:** Separately fit **intercept-only** and **intercept + slope** logistic recalibration on external predictions (using internal cross-validation within the external cohort to avoid optimism); never present Tier 2 as zero-shot transfer.
   - **Tier 3 — Cross-Cohort Effect-Size Concordance:** Independently compute confounder-adjusted differential statistics inside METABRIC and prospective CPTAC-BRCA; report Spearman $\rho$ and **sign-concordance %** against TCGA-BRCA effect sizes (top-100 and all overlapping features).
4. **No Unsupported Claims:** METABRIC has **no RPPA** and uses RRBS methylation (not HM450) and a 173-gene panel (not WES); prospective CPTAC-BRCA uses TMT MS (not RPPA) and lacks core matched methylation. External validation claims are strictly restricted to the **exact matched modality/feature intersections**; unmappable modalities are marked *"Not Externally Validated."*

---

## 16. Pre-Registration, Reproducibility, Ethics, and Compute Governance

### 16.1 Pre-Registration & Artifact Pinning
- **Pre-Registration Lock:** Commit finalized Protocol v3.0 + Phase 1 locked manifest (`gdc_manifest.tsv`, `proxy_ablation_manifest.json`, `cohort_counts.json`, `search_spaces.yaml`, `split_seeds.json`) to GitHub and mint a **timestamped Zenodo/OSF Pre-Registration DOI** **prior to** running Phase 3 benchmark modeling. Any subsequent deviation requires a dated entry in `DEVIATIONS.md` with scientific rationale.
- **Reproducible Environment:** Containerized via **Docker / Singularity** (pinned digest) + lockfiles (`conda-lock.yml` / `uv.lock` for Python; `renv.lock` for R/`Bioconductor`). Workflow orchestrated via `Snakemake` or `Nextflow`.
- **Negative-Result Commitment:** All experiments E0–E10, including non-significant, negative, or failed external transfers, are reported in full.

### 16.2 Data Governance & Ethics
- TCGA-BRCA open-access harmonized files, TCPA level-4 RPPA, METABRIC (cBioPortal public release), and prospective CPTAC-BRCA (PDC/GDC public clinical/proteomic releases) contain de-identified secondary data. Confirm institutional determination regarding **human-subjects research exemption** prior to manuscript submission.
- **Zero Redistribution Policy:** No raw, controlled-access (dbGaP), or patient-level datasets are committed to GitHub. Only download scripts, pinned manifest IDs, checksums, and aggregate summary outputs are redistributed, adhering strictly to GDC, EGA/METABRIC, and CPTAC Data Use Agreements.

### 16.3 Computational Resource Envelope
- **Outer splits:** $10 \times 10 = 100$ (nested inside 5-fold inner CV = 500 fits per model-experiment-track cell).
- Linear / `IPF-Lasso` / `glmnet` / `limma-voom`: CPU-parallelizable (16–32 cores, 64 GB RAM; minutes to hours per track).
- Tree / `Block Forest` / `XGBoost` / `DIABLO` / `MOFA+`: Budgeted for HPC/cloud batch array (32–64 cores, 128 GB RAM; log actual wall-clock time per split in `logs/compute_budget.csv`). Apply the locked `10×5` compute fallback *only* if projected single-model runtime exceeds 48 CPU-node hours, decided before inspecting metrics.

---

## 17. Phased Execution Timeline, Go/No-Go Gates, and Risk Register

### 17.1 Phased Roadmap & Gates

| Phase | Core Deliverables | Go / No-Go Gate (Quantitative) | Est. Effort |
| :---: | :--- | :--- | :---: |
| **Phase 0** | Repo scaffold, Docker/`renv`/`uv` lockfiles, `Snakemake` DAG, CI leakage unit tests | All 4 synthetic unit tests pass (`assert` disjointness, null schema). | 1–2 wks |
| **Phase 1** | GDC/METABRIC/CPTAC downloads, pinned UUID/MD5 manifests, barcode/ER adjudication, HM450 vs. HM27 split, Nottingham grade curation, **MCAR/MAR/MNAR + TSS batch audit**, `pmsampsize` report | Exact common-cohort $N$ locked; zero TCGA–CPTAC overlap verified; **Pre-registration DOI minted.** | 2–3 wks |
| **Phase 2** | Table 1, SAP differential screening, baselines B0–B4, **label-permutation negative control**, **positive-control pathway check** | Permuted AUC ∈ [0.47, 0.53] & 0 FDR hits; Track A `HALLMARK_ESTROGEN_RESPONSE_EARLY` $q < 0.01$. | 2 wks |
| **Phase 3** | Full E1–E10 benchmark (Tracks A & B), Leave-TSS-Out CV, anti-drowning integrators, Nadeau–Bengio tests, calibration curves | All 500 inner/outer fits archived with seeds, OOF arrays, and runtime logs. | 3–4 wks |
| **Phase 4** | Nogueira stability $\hat{\Phi}$, SHAP/grouped importance, `fgsea`/`gometh`/STRING, Track C hard cases, METABRIC + prospective CPTAC-BRCA external validation | Full external feature-mapping audit; zero unvalidated modality claims. | 2–3 wks |
| **Phase 5** | Manuscript, TRIPOD+AI & PROBAST+AI completed checklists, public GitHub release + Zenodo archive *(optional dashboard)* | Independent clean-container dry run reproduces Table 1 & Figure 1–3 within `1e-6`. | 2–3 wks |

### 17.2 Risk Register

| Risk | Likelihood | Impact | Mitigation / Locked Fallback |
| :--- | :---: | :---: | :--- |
| Track A AUC saturates at 0.98–0.99 (zero room for $\Delta = 0.01$) | **High** | Low *(expected)* | Track B is pre-specified primary complementarity test; report Track A saturation explicitly with BCa bootstrap. |
| RPPA missingness shrinks 5-block common cohort below $N = 550$ | Medium | High | Report exact missingness bias audit; add **4-block cohort (no RPPA, $N$ much larger)** as pre-specified secondary analysis. |
| Strong TSS batch confounding ($\Delta_{\text{TSS}} > 0.03$) | Medium | High | Flag prominently; elevate Leave-TSS-Out estimates alongside primary random-CV estimates. |
| ASCO/CAP 2010 cutoff shift (10% vs. 1%) introduces label noise | High | Medium | Stratify era (pre-2010 vs. ≥ 2010) sensitivity; flag ER-low (1–10%) where pathology % exists. |
| `MOFA+` / `Block Forest` runtime exceeds budget at 10×10 nested CV | Medium | Low | Pre-specified fallback to `10×5` outer CV for heavy nonlinear methods only (logged before viewing metrics). |
| Prospective CPTAC-BRCA cross-platform TMT↔RPPA protein mismatch | High | Medium | Restrict comparison to overlapping proteins + report gene-level rank correlation & Tier 3 concordance rather than forcing biased frozen RPPA weights. |

---

## 18. Limitations, Non-Claims, and Scope Boundaries

1. **Observational, Not Causal:** Associations and SHAP/coefficient ranks do not establish causal tumorigenesis, mechanistic regulation, or therapeutic vulnerability.
2. **Research Benchmark, Not Clinical Assay:** Clinical IHC (plus confirmatory guidelines) remains the standard of care; this model is **not** intended for clinical diagnosis, patient triage, or treatment selection.
3. **Bulk-Tissue Averaging:** Bulk omics conflate tumor epithelium with stromal, adipose, and immune populations; purity/deconvolution adjustments reduce but cannot eliminate mixture effects.
4. **Incomplete Overlap & Selection Bias:** Requiring all five modalities reduces $N$ and may over-represent larger, fresher, or specific-TSS specimens.
5. **External Cohort Heterogeneity:** Differences in assay technology (microarray vs. RNA-seq; TMT MS vs. RPPA; RRBS vs. HM450; 173-gene panel vs. WES), patient ancestry, era, and cohort size limit direct apples-to-apples external transfer.
6. **Legacy Clinical Metadata:** Absence of uniform central pathology re-review for ER% (pre-2010 10% vs. ≥ 2010 1% cutoff) and incomplete Nottingham grade in standard GDC XMLs remain residual sources of label/covariate error.
7. **Temporal Scope:** Cross-sectional baseline primary tumors only; longitudinal clonal evolution, metastasis, and endocrine-therapy resistance are outside scope.

---

## 19. Pre-Modeling Lock Checklist (Auditable Sign-Off)

All 12 items below must be marked **`LOCKED`** in `config/preregistration_lock.yaml` (committed + Zenodo DOI minted) **before Phase 3 benchmark execution**:

| # | Decision Item | Required Output File / Artifact | Verification Criterion |
| :---: | :--- | :--- | :--- |
| 1 | GDC Data Release, UUIDs & MD5s | `manifests/gdc_manifest.tsv` | Exact checksums reproducible via `gdc-client` |
| 2 | External cohort provenance & overlap check | `reports/external_overlap_audit.tsv` | Zero TCGA participant overlap confirmed (Mertins 2016 excluded) |
| 3 | ER adjudication & conflict log | `logs/er_adjudication_conflicts.tsv` | Exact XML/biotab precedence + ASCO/CAP era flags |
| 4 | Cohort counts, sex filter & missingness audit | `reports/phase1_cohort_missingness.md` | Exact `D1`, `D2`, `D3` $N$ + MNAR logistic regressions |
| 5 | Deterministic duplicate-aliquot selection | `scripts/select_aliquots.py` | Unit-tested tie-breaker per §7.3 |
| 6 | Proxy ablation manifests (Tier B1 & B2) | `config/proxy_ablation_manifest.json` | All Ensembl, probe, & TCPA antibody strings enumerated |
| 7 | Modality-specific QC & feature representations | `config/qc_and_features.yaml` | HM450-only primary, Zhou mask version, M-value transform |
| 8 | Confounder / TSS / purity diagnostic report | `reports/phase1_batch_purity.md` | Cramér's $V$, PC $R^2$, ASCAT3 failure counts |
| 9 | Fixed CV split indices & RNG seeds | `config/split_seeds.json` | Patient-grouped `10×10` (+ `5-fold TSS-grouped`) splits |
| 10 | Hyperparameter search spaces & compute budget | `config/search_spaces.yaml` | Symmetric budgets across E0–E10 |
| 11 | Confirmatory test spec (`M_multi*`, `M_uni*`, MCID) | `config/stat_tests.yaml` | Holm–Bonferroni + Nadeau–Bengio + BCa threshold locked |
| 12 | Negative & positive control gate results | `logs/phase2_controls.json` | Permuted AUC ≈ 0.50; Track A estrogen Hallmark $q < 0.01$ |

---

## 20. Reporting & Risk-of-Bias Compliance Mapping

| Standard | Core Domain | Where Addressed in Protocol v3.0 |
| :--- | :--- | :--- |
| **TRIPOD+AI (2024)** *(27 items)* | Study design, title/abstract, data source, predictors/outcome, sample size, missing data, leakage prevention, hyperparameters, calibration + discrimination + utility, code/model access | Title/§1 (study type), §6–§8 (sources, outcomes, eligibility, proxies), §12.2 (`pmsampsize`/Hanley–McNeil), §7.4 (missingness), §11–§12 (pipeline, tuning, nested CV), §13 (AUC, Brier, Van Calster calibration, DCA), §16 (open code, DOI) |
| **PROBAST+AI (2025)** *(Development & Evaluation)* | Participants & data sources, predictors, outcome, analysis (low risk of bias across 4 domains) | §7 (unbiased deterministic selection, MNAR audit), §8.2 (proxy circularity transparency), §8.1 (blinded/pre-locked outcome adjudication), §12–§13 (nested CV, natural prevalence calibration, optimism control) |
| **DOME (2021)** | Data, Optimization, Model, Evaluation (ML in biology) | §6/§7/§16 (Data), §11.4/§12.1 (Optimization), §11.2/§14.2 (Model), §12.4/§13/§15 (Evaluation) |
| **FAIR4RS** | Findable, Accessible, Interoperable, Reusable research software | §16.1 (GitHub, Zenodo DOI, container digests, `Snakemake`/`Nextflow`, lockfiles, CI unit tests) |

---

## 21. References

1. Yang, Z., Kotoge, R., Piao, X., Chen, Z., Zhu, L., Gao, P., Matsubara, Y., Sakurai, Y., & Sun, J. (2025). MLOmics: Cancer Multi-Omics Database for Machine Learning. *Scientific Data*, 12. *(Disambiguates naming collision with v2.0.)*
2. Collins, G. S., Moons, K. G. M., Dhiman, P., et al. (2024). TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ*, 385, e078378.
3. Moons, K. G. M., Damen, J. A. A., Kaul, T., Riley, R. D., Collins, G. S., van Smeden, M., et al. (2025). PROBAST+AI: an updated quality, risk of bias, and applicability assessment tool for prediction models using regression or artificial intelligence methods. *BMJ*, 388, e082505.
4. Walsh, I., Fishman, D., Garcia-Gasulla, D., et al. (2021). DOME: recommendations for supervised machine learning validation in biology. *Nature Methods*, 18, 1122–1127.
5. Cancer Genome Atlas Network. (2012). Comprehensive molecular portraits of human breast tumours. *Nature*, 490, 61–70.
6. Curtis, C., Shah, S. P., Chin, S. F., et al. (2012). The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature*, 486, 346–352. *(METABRIC.)*
7. Pereira, B., Chin, S. F., Rueda, O. M., et al. (2016). The somatic mutation profiles of 2,433 breast cancers refines their genomic and transcriptomic landscapes. *Nature Communications*, 7, 11479. *(METABRIC 173-gene panel.)*
8. Krug, K., Jaehnig, E. J., Satpathy, S., et al. (2020). Proteogenomic landscape of breast cancer tumorigenesis and targeted therapy. *Cell*, 183, 1436–1456.e31. *(Prospective CPTAC-BRCA, N = 122 — independent.)*
9. Mertins, P., Mani, D. R., Ruggles, K. V., et al. (2016). Proteogenomics connects somatic mutations to signalling in breast cancer. *Nature*, 534, 55–62. *(Retrospective CPTAC-BRCA — TCGA overlap; EXCLUDED from external validation.)*
10. Heng, Y. J., Lester, S. C., Tse, G. M., et al. (2017). The molecular basis of breast cancer pathological phenotypes. *Journal of Pathology*, 241, 375–391. *(Curated TCGA-BRCA Nottingham grade.)*
11. Thennavan, A., Beca, F., Xia, Y., et al. (2021). Molecular analysis of TCGA breast cancer histologic types. *Cell Genomics*, 1, 100067. *(Extended TCGA-BRCA expert pathology annotations.)*
12. Allison, K. H., Hammond, M. E. H., Dowsett, M., et al. (2020). Estrogen and progesterone receptor testing in breast cancer: ASCO/CAP guideline update. *Journal of Clinical Oncology*, 38, 1346–1366. *(ER-low 1–10% category.)*
13. Riley, R. D., Ensor, J., Snell, K. I. E., et al. (2020). Calculating the sample size required for developing a clinical prediction model. *BMJ*, 368, m441.
14. Van Calster, B., McLernon, D. J., van Smeden, M., Wynants, L., & Steyerberg, E. W. (2019). Calibration: the Achilles heel of predictive analytics. *BMC Medicine*, 17, 230.
15. Nadeau, C., & Bengio, Y. (2003). Inference for the generalization error. *Machine Learning*, 52, 239–281.
16. Varma, S., & Simon, R. (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics*, 7, 91.
17. Herrmann, M., Probst, P., Hornung, R., Jurinovic, V., & Boulesteix, A.-L. (2021). Large-scale benchmark study of survival prediction methods using multi-omics data. *Briefings in Bioinformatics*, 22, bbaa167.
18. Hornung, R., & Wright, M. N. (2019). Block Forests: random forests for blocks of clinical and omics covariate data. *BMC Bioinformatics*, 20, 358.
19. Boulesteix, A.-L., De Bin, R., Jiang, X., & Fuchs, M. (2017). IPF-LASSO: Integrative L1-penalized regression with penalty factors for prediction based on multi-omics data. *Computational and Mathematical Methods in Medicine*, 2017, 7691937.
20. Nogueira, S., Sechidis, K., & Brown, G. (2018). On the stability of feature selection algorithms. *Journal of Machine Learning Research*, 18(174), 1–54.
21. Phipson, B., Maksimovic, J., & Oshlack, A. (2016). missMethyl: an R package for analyzing data from Illumina's HumanMethylation450 platform. *Bioinformatics*, 32, 286–288. *(Also see Zhou, Laird & Shen, Nucleic Acids Res., 2017, for HM450 probe masking and SeSAMe.)*
