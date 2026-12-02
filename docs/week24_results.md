# Week 24 efficacy results

All 254 ITT participants in the supplied ADADAS extract had a baseline ADAS-Cog total score. Week 24 was observed in 155 participants. It was missing for 21 of 86 (24.4%) on placebo, 35 of 84 (41.7%) on low dose, and 43 of 84 (51.2%) on high dose. [Availability by planned arm](../outputs/week24_missingness.csv)

| Analysis | Low dose vs placebo, points (95% CI) | High dose vs placebo, points (95% CI) |
|---|---:|---:|
| Observed Week 24 ANCOVA | −0.88 (−3.02 to 1.26) | −0.50 (−2.77 to 1.77) |
| Multiple imputation under MAR | −0.89 (−3.08 to 1.31) | −0.43 (−2.67 to 1.81) |
| Missing active-arm changes shifted +2 points | −0.05 (−2.26 to 2.15) | 0.61 (−1.65 to 2.86) |
| Missing active-arm changes shifted +4 points | 0.78 (−1.47 to 3.03) | 1.64 (−0.65 to 3.93) |

Negative differences favor xanomeline. Both observed-data estimates and both MAR estimates favored xanomeline numerically, with confidence intervals spanning zero. Under the +2-point shift, the high-dose estimate favored placebo, while the low-dose estimate was near zero. Under +4 points, both estimates favored placebo. Every interval still spanned zero. The direction of the point estimates therefore depends on the missing-data assumption. The amount and imbalance of missing Week 24 data limit interpretation.

These retrospective estimates use nominal intervals. Run [week24_analysis.R](../week24_analysis.R) after the main pipeline to reproduce the aggregate results. [Full treatment comparisons](../outputs/week24_treatment_effects.csv)
