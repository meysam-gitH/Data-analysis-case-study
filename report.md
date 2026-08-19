# Breast Cancer Survival and Mutation Analysis: METABRIC

**Author:** Meysam Zarei
**Tools:** Python (pandas, statsmodels, matplotlib), Jupyter
**Data:** METABRIC, 1,979 patients, via cBioPortal

## Summary

*TP53* is mutated in roughly 90% of Basal breast tumours and 12% of Luminal A. Basal tumours behave badly. So when *TP53*-mutant tumours show worse survival, the obvious suspicion is confounding: the mutation looks dangerous because it keeps company with a dangerous subtype.

I fit the standard model to check. It said *TP53* carries a hazard ratio of 1.28, that adjusting for subtype barely moves it, and that the effect is identical across subtypes. Read plainly: a real, modest, universal effect with no confounding.

Every part of that was an artifact of a broken assumption. Cox models assume hazard ratios stay put over time, and across 25 years of follow-up in this cohort they do not, decisively (p ≈ 7e-29). The *TP53* effect is confined to the first five years and is undetectable afterwards, so pooling the two periods averages a real effect with nothing and reports the average as if it described both.

Restricted to the first five years, the picture inverts. The crude hazard ratio is 2.54, not 1.28. Adjusting for subtype pulls it to 1.87, removing about a third of the log hazard ratio, so subtype *is* a substantial confounder after all. And the effect looks different across subtypes (interaction p = 0.011): around 2.8 in Luminal A and 2.5 in Luminal B, against estimates near or below 1 in Basal, HER2-enriched, and claudin-low, though those three are imprecise rather than demonstrated nulls.

That last result needs a caveat I put some effort into finding. Leave-one-subtype-out shows the interaction depends almost entirely on the Basal stratum: drop it and the p-value goes from 0.009 to 0.24. That stratum has 20 wild-type patients and 10 early events. So the honest reading is that *TP53* is a robust early risk marker in luminal breast cancer, and that effect modification by subtype is a plausible hypothesis this dataset cannot settle.

## What I did

METABRIC profiled about 2,500 primary breast tumours with follow-up past 25 years. I used three cBioPortal files: patient clinical data, sample-level pathology, and somatic mutation calls in MAF format.

Cohort construction was straightforward but not trivial. Of 2,509 rows, 529 carry a patient ID and nothing else, placeholders for samples profiled but never clinically annotated. One patient has zero follow-up. That leaves 1,979 patients and 1,143 deaths; subtype analyses use 1,973 after dropping six unclassified cases.

Two details that are easy to get wrong and that I handled explicitly. First, median follow-up is not the median of observed time. With 58% of patients dead, that statistic mostly measures survival; it reads 116 months, while the reverse Kaplan-Meier estimate of actual follow-up is 196 months. Second, of the 1,143 deaths, 646 were from breast cancer and 496 from other causes, with one unrecorded.

For mutations I kept only variants with protein-coding consequence, dropping silent, intronic, splice-region, flanking, and UTR calls, which retained 75% of the original 17,272 records.

## What the data shows

**Subtype predicts survival, and the curves cross.** The six PAM50 groups separate at p ≈ 1e-10. Basal tumours have the worst five-year survival, 61.6% against 87.5% for Luminal A, and then their curve flattens while the others keep falling. By 150 months Basal has crossed above both Luminal B and HER2-enriched. Crossing curves are a warning that no single hazard ratio can describe the comparison.

**Competing mortality is not evenly spread.** The convenient shortcut for handling non-cancer deaths is to censor them in a Kaplan-Meier on cancer deaths alone, which assumes censoring is independent of outcome. Here it plainly is not: other-cause death runs 32% in Luminal A against 15% in Basal (p ≈ 5e-4), tracking a nine-year gap in median age at diagnosis (63.4 vs 54.2). I estimated cumulative incidence with the Aalen-Johansen estimator instead. The naive approach overstates cancer mortality by 0.5 to 2.9 percentage points, worst in Luminal B where patients are oldest. Modest, but systematic and in the flattering direction.

**Two drivers dominate, and they are near mirror images.** *PIK3CA* is mutated in 41% of tumours, *TP53* in 37%, both matching published METABRIC figures. Their subtype distribution is close to complementary: *TP53* at 89% in Basal and 12% in Luminal A, *PIK3CA* at 16% and 58%.

Also worth flagging: the frequency ranking puts *MUC16*, *AHNAK2*, *SYNE1*, and *DNAH11* near the top. These are enormous genes that accumulate mutations in proportion to their length rather than through selection. A ranked frequency table presents them as breast cancer drivers, and they are not. Frequency alone is not driver discovery.

**The proportional hazards assumption fails, and it matters.** Splitting each patient's follow-up at five years and letting every coefficient differ between periods, the global test rejects proportionality at p ≈ 7e-29. Two terms in particular:

| Term | First 5 years | After 5 years | Pooled | Interaction p |
|------|---------------|---------------|--------|---------------|
| *TP53* mutation | 1.78 (1.39–2.29) | 1.05 (0.85–1.29) | 1.28 | 0.0014 |
| Basal vs Luminal A | 2.11 (1.43–3.10) | 0.59 (0.40–0.89) | 1.13 | < 1e-4 |

Basal status reverses direction outright: more than double the hazard early, then significantly protective among five-year survivors. Pooled, a 2.11 and a 0.59 average to 1.13 and non-significance. The model was not detecting the absence of an effect; it was cancelling two opposite ones.

Worth resisting the obvious biological reading of that late figure. 38% of Basal patients die within five years against 12.5% of Luminal A, so the two five-year risk sets are differently selected populations. Depletion of susceptibles produces a late hazard ratio below 1 on its own, without any individual's hazard changing. The descriptive claim holds, that Basal five-year survivors do better afterwards; a causal one does not follow.

**The confounding and the interaction were both hiding in the pooled estimate.** Re-running the adjustment sequence inside the early window:

| Model | Pooled | First 5 years |
|-------|--------|---------------|
| *TP53* crude | 1.29 | 2.54 |
| + subtype | 1.25 | 1.87 |
| + subtype, age, size, grade | 1.28 | 1.78 |

Pooled, adding subtype moves the estimate from 1.29 to 1.25, which reads as no confounding. In the early window it moves from 2.54 to 1.87, which is exactly the confounding the 89%-versus-12% split predicted. Both pooled estimates were being dragged toward 1 by the null late period.

There is a subtlety here that cuts both ways. Cox hazard ratios are non-collapsible: adding any strong prognostic covariate shifts the estimate toward the null even with zero confounding. So an unchanged ratio is not evidence of no confounding, and a changed ratio is not proof of confounding either. To separate them I re-estimated with inverse probability of treatment weighting, which compares two marginal quantities and sidesteps the issue entirely. It gives 1.61, a larger drop than the regression ladder showed. The confounding is real.

The interaction test tells the same story. Pooled it gives p = 0.62; in the early window, p = 0.011 for luminal versus non-luminal and p = 0.009 for the full six-way test. The stratified pattern is coherent:

| Group | *TP53* mutant | Early HR |
|-------|---------------|----------|
| Luminal A | 13% | 2.83 |
| Normal-like | 26% | 2.59 |
| Luminal B | 26% | 2.46 |
| HER2-enriched | 71% | 1.24 (ns) |
| claudin-low | 59% | 0.76 (ns) |
| Basal | 90% | 0.59 (ns) |

Where *TP53* mutation is uncommon it identifies a genuinely higher-risk group, on large samples with tight intervals. The nulls need more care than the pattern suggests. For Basal the explanation is mechanical: only 20 patients are wild-type, and a variable present in 90% of a group carries almost no information about it. But HER2-enriched has 60 wild-type patients and claudin-low has 69, so those are not demonstrated nulls, just imprecise ones. The HER2 interval runs from 0.72 to 2.13 and cannot exclude a doubling of hazard.

The tempting biological story is that *TP53* loss is a defining early event in basal-like tumorigenesis rather than a modifier of it, while in luminal disease it marks a departure from the usual *PIK3CA*-driven path. That story fits, but this dataset supports it as a hypothesis rather than a finding.

## Why this matters

The headline is not the biology, which is broadly consistent with the literature. It is that a violated proportional-hazards assumption did not merely widen confidence intervals or cost a little power. It produced three specific, confident, wrong conclusions: no confounding, no effect modification, and a hazard ratio of 1.28 that describes no actual period of follow-up.

Long-follow-up oncology cohorts routinely violate proportionality, and the violation tends to bite hardest where the clinical stakes are highest, in the early years when treatment decisions get made. Checking the assumption is not a box to tick at the end. Here it was the analysis.

## Limitations

The effect-modification result is fragile: excluding the Basal stratum, the interaction p goes from 0.009 to 0.24, so it rests on 20 wild-type patients and should be treated as a hypothesis. The Basal late "reversal" is at least partly depletion of susceptibles rather than biology, given the 3x differential in five-year mortality. The five-year landmark is conventional rather than data-derived; a time-varying coefficient model would be more principled, though I verified that the split reproduces the saturated period-interaction model exactly, so it is a valid landmark analysis. Six subtype-specific tests were run without formal correction: the two luminal results survive Bonferroni comfortably, the Normal-like result (p = 0.027, n = 123) does not. Treatment was not randomised and is not modelled, which leaves therapy as the largest unresolved confounder. Competing risks are handled descriptively through cumulative incidence while the regression models use overall survival; a Fine-Gray subdistribution model would close that gap. The panel is targeted rather than whole-exome. Subtype calls are algorithmic and unstable near the Luminal A/B boundary. And nothing here is externally validated.

## Next steps

Replicate the early-window *TP53* interaction in TCGA-BRCA; fit time-varying coefficient models instead of a hand-chosen landmark; run Fine-Gray models for cancer-specific death; and test whether the luminal *TP53* effect holds within treatment-homogeneous subgroups, where therapy confounding is less severe.

---

*Data: METABRIC (Curtis et al. 2012; Pereira et al. 2016) via cBioPortal.*
