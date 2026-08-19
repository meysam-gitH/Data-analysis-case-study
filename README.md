# Breast Cancer Survival and Mutation Analysis (METABRIC)

Survival analysis of 1,979 breast cancer patients from the METABRIC cohort, linking molecular subtype and somatic mutations to outcome. Full analysis in [`notebook/metabric_survival_analysis.ipynb`](notebook/metabric_survival_analysis.ipynb); plain-language write-up in [`report.md`](report.md).

**Tools:** Python (pandas, statsmodels, matplotlib), Jupyter
**Methods:** Kaplan-Meier estimation, log-rank tests, Aalen-Johansen competing-risk estimation, Cox proportional hazards models, likelihood-ratio interaction tests, landmark analysis of non-proportional hazards

## The question

*TP53* is mutated in about 90% of Basal breast tumours and 12% of Luminal A. Basal tumours have a worse reputation. So when *TP53*-mutant tumours show worse survival, is that the mutation talking, or the subtype it travels with?

## The answer, and why the obvious analysis gets it wrong

A standard Cox model says *TP53* carries HR 1.28, that adjusting for subtype barely changes it (so no confounding), and that the effect is the same in every subtype (interaction p = 0.62).

All three conclusions are artifacts of a broken assumption. The model takes hazard ratios to be constant across 25 years of follow-up, and a formal test rejects that decisively (global p ≈ 7e-29). The *TP53* effect is confined to the first five years, so pooling dilutes everything toward null.

Restricting to the window where the effect lives:

| Model | Pooled (25 y) | First 5 years |
|-------|---------------|---------------|
| *TP53* crude | HR 1.29 | **HR 2.54** |
| + subtype | HR 1.25 | **HR 1.87** |
| + subtype, age, size, grade | HR 1.28 | **HR 1.78** |
| subtype × *TP53* interaction | p = 0.62 | **p = 0.011** |

Subtype *is* a substantial confounder. An inverse-probability-weighted estimate, which avoids the non-collapsibility problem that makes adjusted-vs-crude comparisons unreliable in Cox models, gives **1.61** for subtype plus age, size and grade together, and 1.70 for subtype alone — a larger drop than the regression ladder shows.

The stratified picture suggests the effect is modified by subtype:

| Group | *TP53* mutant | Early HR |
|-------|---------------|----------|
| Luminal A | 13% | **2.83** |
| Normal-like | 26% | 2.59 (wide CI, fails Bonferroni) |
| Luminal B | 26% | **2.46** |
| HER2-enriched | 71% | 1.24 (ns) |
| claudin-low | 59% | 0.76 (ns) |
| Basal | 90% | 0.59 (ns) |

*TP53* mutation is a robust early prognostic marker in the two luminal subtypes, on large samples with tight intervals. The Normal-like estimate points the same way but rests on 123 patients and does not survive correction for multiple testing.

**The effect-modification claim is fragile, and the notebook says so.** Leave-one-subtype-out shows it depends almost entirely on the Basal stratum: excluding Basal, the interaction p goes from 0.009 to 0.24. That stratum has 20 wild-type patients and 10 early events. The Basal null is mechanically explained (a variable present in 90% of a group cannot discriminate within it), but the HER2-enriched null is not — 60 wild-type patients and a CI of 0.72 to 2.13, which is imprecision rather than absence of effect.

![TP53 by subtype](figures/07_tp53_by_subtype.png)

## Time dependence

The same problem, more starkly, applies to Basal status: HR 2.11 in the first five years, then **0.59** afterwards, a significant reversal. Pooled, those average to 1.13 and non-significance.

Descriptively, Basal patients who survive five years do outlive Luminal A patients. Causally, that late figure is at least partly depletion of susceptibles: 38% of Basal patients die within five years against 12.5% of Luminal A, so the surviving risk sets are differently selected populations.

![Time dependence](figures/06_time_dependence.png)

## Full findings

| # | Finding | Evidence |
|---|---------|----------|
| 1 | Molecular subtype strongly predicts survival | log-rank p ≈ 1e-10 |
| 2 | Competing mortality is subtype-dependent | other-cause death 32% in LumA vs 15% in Basal (p ≈ 5e-4); naive KM overstates cancer death by up to 2.9 pp |
| 3 | *PIK3CA* (41%) and *TP53* (37%) dominate | matches published METABRIC frequencies |
| 4 | The two drivers are near mirror images by subtype | *TP53* 89% in Basal vs 12% in LumA |
| 5 | Proportional hazards is decisively violated | global test p ≈ 7e-29 |
| 6 | *TP53* is an early effect; none detectable later | HR 1.78 (0–5 y) vs 1.05 (0.85–1.29) later, interaction p = 0.0014 |
| 7 | Basal risk reverses direction over time | HR 2.11 early, 0.59 late, p < 1e-4; partly depletion of susceptibles |
| 8 | Subtype does confound *TP53*, visible only early | crude 2.54 → 1.87 adjusted, 1.61 by IPTW |
| 9 | Effect modification is suggested, not established | early interaction p = 0.011, but 0.24 excluding the 20-patient Basal stratum |
| 10 | Frequency ranking alone flags false drivers | *MUC16*, *AHNAK2*, *SYNE1* rank high on gene length, not selection |

![Survival by subtype](figures/02_km_subtype.png)

![Drivers by subtype](figures/05_drivers_by_subtype.png)

## Data

METABRIC study from [cBioPortal](https://www.cbioportal.org/study/summary?id=brca_metabric) (Curtis et al., *Nature* 2012; Pereira et al., *Nature Communications* 2016). Clinical tables and the mutation MAF are included under `data/raw/`. The panel is targeted, not whole-exome, so mutation frequencies apply only to sequenced genes.

Cohort: 2,509 rows → 1,980 with survival annotation → 1,979 with follow-up > 0. Subtype analyses use 1,973 (6 "NC" excluded). Median follow-up by reverse Kaplan-Meier is 196 months. Of 1,143 deaths, 646 were from disease, 496 from other causes, and 1 has no recorded cause.

## Limitations

The effect-modification result rests on the Basal stratum and does not survive its removal (p 0.009 → 0.24), so it is a hypothesis rather than a finding. The Basal late reversal is partly selection, not biology. The five-year landmark is conventional, not data-derived; a time-varying coefficient model would be more principled, though the split is verified to reproduce the saturated period-interaction model exactly. Six subtype-specific tests were run: the luminal results survive Bonferroni, the Normal-like result does not. Treatment was not randomised and is not modelled, which is the largest unresolved confounder. Competing risks are handled descriptively via cumulative incidence; a Fine-Gray model would extend this. Subtype calls are algorithmic and unstable near the Luminal A/B boundary. No external validation; TCGA-BRCA would be the natural replication cohort.

## Repo structure

```
├── data/raw/         # METABRIC clinical + mutation files (cBioPortal)
├── figures/          # all charts as PNG
├── notebook/
│   └── metabric_survival_analysis.ipynb
├── report.md         # plain-language write-up
└── requirements.txt
```

## Reproducing

```bash
pip install -r requirements.txt
jupyter notebook notebook/metabric_survival_analysis.ipynb
```
