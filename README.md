# Four-contrast Transcriptomics and Metabolomics Integration

An R secondary-analysis demonstration using independently generated fictional gene and metabolite data. The workflow illustrates differential-result screening, cross-contrast prioritization, over-representation analysis (ORA), preranked gene-set enrichment (GSEA), a descriptive marker sensitivity analysis and pathway-level multi-omics integration.

**All entities, measurements, annotations, pathway memberships and reaction links in this repository are synthetic.** They are not real gene identifiers, compounds, KEGG pathways, biological reactions or patient records. No biological or clinical conclusions are intended.

## Data

The source analysis used four transcriptomic and four metabolomic comparison tables, a metabolite annotation table and pathway classifications. This demonstration retains the comparison structure and sample counts but uses a reduced, independently generated feature universe: 3,000 fictional genes, 1,400 fictional metabolite features and 850 fictional compounds. The four contrasts have 2 vs 3, 2 vs 3, 3 vs 3 and 2 vs 3 fictional treatment/control samples, respectively, in each modality. RNA and metabolite sample IDs are deliberately distinct; there is no cross-modality subject matching.

The optional Python generator uses only the standard library and a fixed seed. It creates all inputs without reading any original study data. Each simulated secondary-analysis table contains log-intensity samples, their treatment-minus-control mean difference, a known-simulation-standard-error z statistic, two-sided normal P value and Benjamini–Hochberg (BH) adjusted P value. The z statistic uses the known generating noise standard deviation; that value would not be available for real data. This is not a DESeq2 or fitted OPLS-DA result. The metabolite `vip_proxy` is a simulated auxiliary score, not a fitted VIP statistic. A predefined fictional marker panel includes a simulated sample-composition perturbation to illustrate sensitivity analysis. The 24 dummy pathways and six themes are fixed before generating measurements.

| Input | Contents |
|---|---|
| `data/rna_1.csv` to `rna_4.csv` | Gene-level fictional sample intensities and secondary-analysis statistics |
| `data/metabolites_1.csv` to `metabolites_4.csv` | Metabolite-feature statistics and fictional sample intensities |
| `data/feature_annotation.csv` | Feature-to-compound mapping, annotation quality and ion-mode labels |
| `data/pathway_catalog.csv` | Fictional pathway identifiers and themes |
| `data/gene_pathways.csv`, `compound_pathways.csv` | Fixed dummy pathway membership tables |
| `data/marker_panel.csv` | Fixed fictional composition and reference marker lists |
| `data/reaction_catalog.csv` | Fictional within-pathway gene–compound links |

## Workflow

```mermaid
flowchart TD
    A[Synthetic comparison tables] --> B[RNA audit and differential screening]
    A --> C[Metabolite feature audit and differential screening]
    B --> D[Cross-contrast prioritization]
    C --> E[Cross-contrast and sample-direction prioritization]
    C --> F[Annotation-only compound representatives]
    F --> G[Compound-level BH and prioritization]
    D --> H[RNA ORA and preranked GSEA]
    D --> I[Marker exclusion and descriptive sensitivity]
    G --> J[Compound ORA and preranked GSEA]
    H --> K[Exact pathway and theme overlap]
    J --> K
    I --> L[Separate sensitivity results]
    K --> M[Fixed reaction-catalogue links]
    E --> N[Feature threshold sensitivity]
```

### Differential-result screening and cross-contrast prioritization

The input audit checks unique identifiers, shared feature sets, valid probabilities, sample-derived effects, z statistics and BH adjustment.

- RNA: strict differential results require adjusted P < 0.05 and absolute log2 fold change (LFC) at least 1.
- Metabolite features: strict results require BH-adjusted P < 0.05 and absolute LFC at least log2(1.2). The exploratory candidate list instead requires nominal P < 0.05, at least 1.2-fold change and simulated VIP proxy at least 1. A threshold grid illustrates sensitivity to these exploratory criteria without changing the primary thresholds.
- T1 prioritization requires a strict T1 result and an absolute T1 effect exceeding the largest absolute effect in T2–T4 by at least 0.5 (RNA) or log2(1.2) (metabolites). The metabolite rule also requires a dominance ratio of at least 1.3. The stricter T1-only priority additionally requires that none of T2–T4 passes the strict differential rule. An exploratory metabolite priority applies the corresponding candidate rule and the same dominance thresholds. A stable subset requires at least 75% of all treated–control sample-pair differences to agree in sign with the overall effect.
- A T1-prioritized entity is not proven T1-specific. A significance difference is not a tested difference between effects. The direction-consistency fraction is descriptive, not an independent validation or hypothesis test.

### Feature-to-compound mapping

Ambiguous and unannotated features are excluded from compound-set analysis, but retained in feature-level results. For uniquely annotated features, one representative per compound is fixed using descending annotation quality and ascending feature ID, before consulting any contrast's statistics. BH adjustment is recomputed across representative-compound P values per contrast; feature and representative-compound results remain separate. This avoids selecting the most significant feature of a compound, but the representative may discard information from other features.

### Enrichment and marker sensitivity

ORA uses the catalogue-covered tested gene or compound universe. The list, pathway memberships and universe are deduplicated, and the upper-tail hypergeometric probability is evaluated for every size-eligible pathway, including zero-hit pathways. BH adjustment is applied within each prespecified modality, contrast and list. The analysis retains strict and exploratory metabolite lists separately. ORA is non-directional; selecting both positive and negative effects does not establish pathway activation.

Preranked GSEA uses the signed z statistic and `fgsea::fgseaMultilevel`, with fixed seeds, one worker, a numerical P-value floor of 1e-10, maximum set size 500 and minimum size 5 for RNA or 3 for compounds. The same covered universe is ranked, rather than restricting to differential features. Report NES, pathway P values and within-contrast BH adjustments; non-evaluable results are explicitly recorded. GSEA is a competitive enrichment analysis under the simulated annotation structure, not a biological pathway measurement.

For T1 RNA, report the predefined marker expression profiles and compare priority-set ORA before and after excluding the composition-associated markers from both the selected set and the tested universe. A second descriptive sensitivity also retains only selected genes whose absolute T1 LFC stays at least 1 and keeps its direction after dropping either treatment sample. No new differential-expression P values are computed for this sensitivity. This is not an estimate of cellular contamination, sample purity or contamination-corrected expression.

### Multi-omics integration

Align RNA and compound GSEA results by exact dummy pathway ID and contrast; retain each modality's NES, adjusted P and availability separately. A pathway is described as supported in both modalities only if both within-modality adjusted P values are below 0.05. This is a descriptive overlap rule, not a combined hypothesis test or a controlled joint FDR. Theme convergence counts shared supported pathways. A separate ORA overlap compares the strict T1-prioritized RNA list with stable strict T1-prioritized compounds. Links in the fixed fictional reaction catalogue are flagged according to the two selected entity lists. No biological reaction mechanism, sample-level correlation, causal association or matched-subject prediction is inferred.

## Run

Open the extracted folder in R or Posit Cloud. Run from its root, with the `data/` directory present.

```r
source("install_packages.R")
source("run.R")
```

The only non-base R analysis dependency is `fgsea`. BiocManager installs it if needed. The workflow uses local data and dummy annotation mappings; it does not fetch KEGG or any other annotation service during analysis.

Tables, session information and eight PNG figures are written to `outputs/`. To redraw from completed results without refitting or rerunning enrichment:

```r
Sys.setenv(RESULT_DIR = "outputs", FIGURE_DIR = "outputs/figures")
source("05_visualization.R")
```

## Script organization

| Script | Purpose |
|---|---|
| `01_data.R` | Input validation, sample-direction checks and compound mapping |
| `02_differential.R` | Differential screening, cross-contrast priority, overlap and threshold grid |
| `03_enrichment.R` | ORA, preranked GSEA and marker sensitivity |
| `04_integration.R` | Exact pathway, theme and reaction-catalogue integration |
| `05_visualization.R` | Eight figures from stored results |
| `run.R` | Run all steps and export results |
| `generate_demo.py` | Regenerate independent fictional inputs |

## Example results

The full demonstration run used all four contrasts. Counts below are from the strict lists.

| Contrast | RNA | Metabolite features | Representative compounds |
|---|---:|---:|---:|
| T1 vs C1 | 385 | 160 | 127 |
| T2 vs C2 | 206 | 90 | 65 |
| T3 vs C3 | 181 | 97 | 86 |
| T4 vs C4 | 183 | 47 | 36 |

Among 1,400 metabolite features, 1,143 map uniquely, 109 are ambiguous and 148 are unmapped. The annotation-only rule yields 850 representative compounds. Strict T1-only priority with dominance retains 241 RNA genes; the stable strict T1-only priority retains 89 metabolite features and 73 representative compounds. The exploratory stable feature list contains 85 features, with 69 representative compounds in the corresponding compound list.

Of 192 modality-by-contrast pathway GSEA entries, 191 are evaluable. RNA PATH022 in T2 vs C2 is not evaluable and is retained with missing estimates; it is not evidence of a null effect. Twenty-five P values reach the configured numerical floor, so finer tail precision is not claimed. Both modalities meet their separate FDR thresholds for five pathways in T1 and three in each remaining contrast; all 14 supported pathway-contrast pairs have concordant NES signs. In the strict T1-priority ORA, three pathways meet both modality-specific FDR thresholds. The fictional catalogue contains 22 of 360 gene–compound links with both entities selected. These are descriptive results from constructed signals, not biological discoveries.

Six of the 241 RNA priority genes are composition markers. After excluding these and requiring leave-one-treatment-out effect stability, 196 priority genes remain (195 within the revised pathway universe). The same three pathways meet the ORA FDR threshold in the original and both sensitivity analyses.

### Differential screening and prioritization

![Differential counts](figures/differential_counts.png)

![T1 volcano plots](figures/T1_volcano.png)

![T1 priority effects](figures/T1_priority_effects.png)

### Enrichment and integration

![GSEA NES heatmap](figures/GSEA_NES_heatmap.png)

![Integrated pathways](figures/integrated_pathways.png)

### Sensitivity and overlap

![Cross-contrast overlap](figures/cross_contrast_overlap.png)

![Threshold sensitivity](figures/threshold_sensitivity.png)

![Marker sensitivity](figures/marker_sensitivity.png)

All eight figures and 18 selected result tables plus the session record are included in `figures/` and `example_results/`. The complete contrast-level and cross-comparison tables and marker-level sample profiles are recreated by `run.R`; the selected example tables alone are not sufficient to rerun the visualization script.

## Limitations and changes from the original workflow

This project is an adaptation of the secondary-analysis design rather than a reproduction of its source results. All feature identifiers, effects, sample intensities and annotations were generated independently. Real RNA-seq count modeling, normalization, dispersion estimation, DESeq2 refitting, real KEGG annotation queries, m/z-based Mummichog, experimental spectra and true biological marker evaluation are not reproduced. Mummichog requires meaningful mass/adduct and organism-specific annotation data, which are intentionally absent. Cross-modal subject correlations cannot be estimated from unmatched inputs. No real biomarker, target or pathway findings can be derived from the synthetic data.

Small group sizes and threshold sensitivity limit the interpretation of cross-contrast prioritization. All sensitivity and integration steps are exploratory. Within-list BH adjustments do not control false discoveries across the entire analysis or guarantee joint cross-omics error control. The simulated known-variance testing and VIP proxy are instructional, not a recommended substitute for upstream real omics analysis.

The complete workflow was executed in Posit Cloud using R 4.5.3 and fgsea 1.34.2, producing 30 CSV tables, eight figures and a session record. The example tables and figures are unchanged outputs of that run. The session record also lists packages already loaded in the working session. The only non-base R analysis dependency is fgsea.

Confirm permission to share adapted work-related methods before making the repository public. No original workbook, original sample identifier, actual pathway annotation, internal path or internal analysis result is included. No redistribution license is asserted.
