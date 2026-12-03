::: {custom-style="Title"}
Response to the Associate Editor and Reviewers
:::

**Manuscript:** GENETICS-2026-310117, "Relatedness-aware calibration of genomic prediction intervals: kinship-aware conformal prediction across 10 plant and animal species"

Dear Dr. Sillanpää,

Thank you for the opportunity to revise our manuscript, and thank you and both reviewers for careful and constructive reviews. We have revised the manuscript substantially and re-ran the complete analysis pipeline. In brief:

1. We added a fully Bayesian GBLUP benchmark, fitted with BGLR in {{n_bayes_fits}} outer training sets, and discuss Bayesian predictive inference in the Introduction, Methods and Discussion (Reviewer 1, point 1).
2. All mathematics is now typeset as native, editable Word equations, and the key equations are numbered (Reviewer 1, point 2).
3. We analyze directly whether candidates with the same relatedness share an error distribution, using coverage and bias within each held-out group, and discuss linkage disequilibrium, genetic architecture and systematic bias (Reviewer 1, point 3).
4. We implemented the calibrated quantile level of Guan (2023) for KinCP (KinCP-LCP) and describe exactly which guarantees hold (Reviewer 1, point 4).
5. We revised the framing so that it states plainly what KinCP adds and what it does not: the advantage over the PEV-based intervals is consistent but small, and the calibration design matters more than the conformal construction (Reviewer 1, point 5; Reviewer 2, last point).
6. We added a Discussion section on genotype-by-environment interaction (Reviewer 1, point 6).
7. Following Reviewer 2, we refocused the paper on random versus leave-one-group-out validation and on the ablation. The leave-one-group-out regime now uses deployment groups defined for each dataset by a stated criterion, which are described in a new Table 1. We added a validation workflow figure (Figure 2), moved R3 and the other robustness analyses to the supplement, removed the selection section, and reduced the main text to 3 tables and 8 figures, with no result shown in 2 formats. The text is now written in prose throughout.

Because the main cluster-out regime changed, all results were regenerated; every number in the text is inserted automatically from the result files. The conclusions are unchanged in direction, but their framing is more conservative. All analyses added in this revision are listed as deviation D8 in File S1.

Below, reviewer comments are in italics and our responses follow. Line numbers refer to the clean revised manuscript. A marked version, in which revised text is highlighted, is also provided.

# Reviewer 1

*(1) This study addresses an important topic … Bayesian approaches to predictive uncertainty receive insufficient attention. … The authors should discuss how their proposed approach relates to these established methods and preferably include a fully Bayesian GBLUP (which can be implemented by well known software tools such as R/BGLR) as a benchmark. …*

We agree, and we have made both changes.

*Benchmark.* We added a fully Bayesian GBLUP interval (Methods, [[L:The fully Bayesian GBLUP interval]]; Equation 4). In every outer training set of the GBLUP analyses (for the 3 largest datasets in one or 3 of the 5 seeds, for compute reasons), we fitted GBLUP with BGLR (RKHS model with the genomic relationship matrix of the training set; default priors; 5,000 iterations, 1,000 burn-in, thinning 4). From the 1,000 posterior draws of the variance components we computed the posterior predictive distribution of each candidate's phenotype as a mixture of Gaussians, which integrates over the uncertainty of the variance components and of the genetic values, and took its 5% and 95% quantiles. The method was added to every main table and figure. The results are reported at [[L:Bayesian GBLUP intervals were]]. The Bayesian intervals were nearly identical to the frequentist PEV interval: the mean conditional coverage error was {{bayes_R1_cond}} (Bayesian) versus {{pev_R1_cond}} (PEV) under random cross-validation and {{bayes_R2_cond}} versus {{pev_R2_cond}} under leave-one-group-out validation, and the posterior mean heritability was closely correlated with the REML estimate (r = {{h2_bayes_reml_r}}). KinCP had a lower conditional error than the Bayesian interval in {{st_bayes_R2_cond_wins}} units under leave-one-group-out validation (Holm *P* {{st_bayes_R2_cond_p}}; Table 3), but the difference is small, and the corresponding comparison with the nearly identical PEV interval was not significant (*P* {{st_pev_R2_cond_p}}); we do not interpret it as a substantive difference.

*Discussion.* The Introduction now presents Bayesian posterior predictive inference as one of the 2 established routes to prediction intervals ([[L:Two established routes lead]]), citing Sorensen and Gianola (2002), de los Campos *et al.* (2013) and Pérez and de los Campos (2014). A new Discussion section, "Model-based and conformal intervals" ([[L:The fully Bayesian GBLUP interval and the frequentist]]), explains how KinCP relates to these methods. With several hundred or more training individuals, the variance components are well determined, so integrating over them changes the predictive distribution little. Bayesian and frequentist GBLUP intervals share the same model and so the same strengths (width that follows relatedness) and the same limitation (no mechanism to detect a misspecified model for a new group). KinCP uses the model to order and scale candidates but lets empirical residuals set the quantiles. As the reviewer notes, Bayesian intervals depend on model assumptions and require empirical checks of calibration. Our benchmark provides such a check.

*(2) Through the whole manuscript, the presentation of the mathematical formulas needs to significantly improve. Currently, many things are shown as underlying latex codes, but not as correct mathematical symbols.*

We apologize for this. In the submitted file, part of the mathematics was not converted from the source. In the revision, all displayed and inline mathematics is typeset as native, editable Microsoft Word equations, and the 10 key equations are numbered (Equations 1–10; e.g. the relatedness covariate, [[L:is the PEV of the genetic value in units]]). Figure legends and tables use proper symbols. We checked the final document for residual LaTeX code.

*(3) KinCP effectively assumes that, after accounting for the PEV score, prediction errors from its calibration pool are representative of errors for future candidates. However, two candidates with the same PEV may not have the same prediction-error distribution. They may differ in marker-QTL LD, genetic architecture, or systematic prediction bias.*

This is an important point, and we agree that the assumption holds only approximately. We made 3 changes.

First, the Methods now state the assumption explicitly as relatedness-conditional invariance and list the ways it can fail, including those named by the reviewer ([[L:What the guarantees cover]]).

Second, we quantified the failure in a new analysis. Under leave-one-group-out validation we computed, for every held-out group, the coverage of each method, its coverage within tertiles of *d*, and the group's mean residual, which measures systematic prediction bias for that group (Methods, [[L:Under R2 we also computed]]; Results, [[L:Coverage within held-out groups]]; File S1, Figure S2; File S2). Group-level bias was substantial: the median absolute mean residual of a held-out group was {{gs_bias_medabs}} phenotypic SD (maximum {{gs_bias_maxabs}}). Coverage varied between groups even within the same tertile of *d*, and groups with larger bias had lower coverage under every method. This confirms the reviewer's point: candidates with the same PEV need not share an error distribution, and the guarantee that KinCP approximates is conditional on relatedness, averaged over groups, not conditional on the group.

Third, a new Discussion section, "Same relatedness, different error distributions" ([[L:KinCP assumes that, after normalization]]), discusses the sources (LD between markers and causal loci, architecture, allele frequencies and group-level bias) and the consequences. It explains that these act as unobserved covariates that affect model-based and conformal intervals alike, and that additional covariates (principal components, group membership) could be used for localization or for conditional guarantees over richer function classes (Gibbs *et al.* 2025). On genetic architecture, the simulation contrasts 10 and 1,000 causal loci on real genotypes, which changes LD between markers and QTL ([[L:The contrast between 10 and 1,000 loci]]).

*(4) Different from publications the authors cite, KinCP uses kernel weights for residual d, which lacks theoretical guarantee. Furthermore, the localized-conformal paper the authors cited (Guan 2023) explicitly explains that the quantile level must be calibrated appropriately … But this manuscript does not clearly describe a calibration procedure with kinCP.*

We thank the reviewer for this correction. We have implemented the calibration of Guan (2023) for KinCP and rewritten the description of the guarantees.

*Calibrated level.* The new subsection "Calibration of the localized quantile" ([[L:Calibration of the localized quantile]]; Equation 8) defines the calibrated level: the smallest level τ such that, for at least (1 − α)(n + 1) of the n + 1 points, the score lies below the τ-quantile of the score distribution localized at that point. The candidate's score is unknown. We place it below all pool scores and drop the candidate's own term, which can only increase τ, so the interval contains the exact localized conformal interval. Guan's guarantee assumes calibration scores exchangeable with the candidate's, as in split conformal prediction; KinCP's cross-fitted pool departs from this, so we state that for KinCP-LCP the calibrated level makes the marginal guarantee approximate rather than exact ([[L:makes the marginal guarantee approximate rather than exact]]). We call this variant KinCP-LCP and report it in all main tables and figures. A version with one fixed bandwidth, which is exactly symmetric, is reported in File S2.

*Results.* The calibrated level was close to nominal (median {{lcp_tau_R1_med}} under random cross-validation and {{lcp_tau_R2_med}} under leave-one-group-out validation, for nominal 0.90), and KinCP-LCP and KinCP performed almost identically (Table 2; [[L:The calibrated level of]]). The Discussion explains why ([[L:showed that a localized conformal quantile at the nominal level does not]]): with a pool twice the size of the training set and a mass floor of 50 effective calibration points per localizer, the asymmetry that the calibration corrects is small. Without the floor, the exactly symmetric version gave infinite intervals for {{lcpfix_R2_inf}} of candidates under leave-one-group-out validation.

*Guarantees.* We now state that the calibrated level secures marginal coverage only under exchangeability, and that under deployment shift KinCP has no exact finite-sample guarantee. It relies on relatedness-conditional invariance, which we test empirically ([[L:What the guarantees cover]]). We no longer use the nominal-level KinCP as if it carried the guarantee of Guan (2023).

*(5) The particular conformal construction presented in the manuscript does not seem to demonstrate a clear advantage compared to related approaches.*

We agree, and the revision says so plainly. The results show 3 things. Against relatedness-blind conformal intervals (split conformal, CV+, normalized conformal), KinCP had a markedly lower mean conditional coverage error under leave-one-group-out validation ({{kincp_R2_cond}} against {{cvp_R2_cond}} for CV+ and {{scp_R2_cond}} for split conformal), but the paired differences varied between traits and were not significant after Holm correction (KinCP better than CV+ in {{st_cvp_R2_cond_wins}} units, *P* {{st_cvp_R2_cond_p}}; Table 3); we now report this explicitly ([[L:compare KinCP with each alternative unit by unit]]). Against the PEV-based Gaussian and Bayesian intervals the advantage is consistent but small: a mean reduction in conditional coverage error of {{gap_pev_R1_mean}} (random) and {{gap_pev_R2_mean}} (leave-one-group-out). Against a parametric calibration fitted to the same relatedness-diverse pool (CalPred-style, pool A), and under leave-one-group-out validation against CV+ with genomic-cluster folds, there is no significant difference (Holm *P* {{st_calp_R2_cond_p}} and *P* {{cp_st_gcvp_R2_p}}). The ablation shows that the relatedness-diverse pool has the largest effect, and that normalization and localization are partly interchangeable once the pool is in place ([[L:identifies the calibration pool as the component with the largest effect]]). The new Discussion section "What the conformal construction adds" ([[L:Given the relatedness-diverse pool, KinCP and a parametric]]) concludes that the calibration design (a pool of residuals spanning the relatedness of the candidates) and the PEV covariate are the main contribution, and the conformal construction is a convenient, assumption-light way to use them. We have adjusted the Abstract ([[L:Abstract]]), the Introduction ([[L:We regard the calibration design]]) and the Conclusions accordingly.

*(6) The work aims to focus on both animal and plant breeding. However, a major difference is that in plant breeding, the interactions between genetic and environmental factors is an important concern … However, this is not discussed at all in the manuscript.*

We agree that this was a gap, and we added a Discussion section, "Genotype-by-environment interaction" ([[L:In plant breeding a large part of the phenotypic variance]]). It explains that our analyses concern single-trait prediction of across-environment phenotypes. Most EasyGeSe phenotypes are best linear unbiased estimates of line means over tested environments, which the Methods now state explicitly ([[L:Most EasyGeSe phenotypes are adjusted means]]). G×E averaged over tested environments is therefore part of the residual that KinCP calibrates on, but the intervals make no statement about untested environments. The section then discusses the multi-environment prediction scenarios of Burgueño *et al.* (2012) and Jarquín *et al.* (2014) and how the calibration design extends to them. The relatedness covariate can come from a multi-environment GBLUP with genomic × environmental covariance (Jarquín *et al.* 2014) or marker × environment effects (Lopez-Cruz *et al.* 2015). The calibration pool can include folds that hold out environments as well as genomic groups. Localization can use both genetic and environmental distance. We also note G×E in animal breeding and list the single-environment scope among the limitations.

# Reviewer 2

*I really liked the idea of incorporating genomic relatedness into prediction intervals … The main area for improvement is focus. … The core of the paper is the contrast between R1 and R2, along with the ablation study. The rest could be briefly summarized in the main text and moved to the supplement.*

Thank you. We restructured the paper along these lines. The Results now consist of a description of the data and deployment groups, followed by 4 sections: calibration under random and leave-one-group-out validation, including the Bayesian and calibrated-level variants; paired comparisons; the ablation; and coverage within held-out groups. Two short sections then summarize generalization (other base predictors and simulation) and robustness. All other analyses are summarized in one paragraph each and reported in Files S1 and S2 ([[L:Robustness and supplementary analyses]]). The research-question list (RQ1–RQ5) was removed.

*(Major) R3 validation: It shows the same results as R1 … it could be removed or moved to the supplement.*

R3 was moved to the supplement (File S1, Figure S3; File S2) and is mentioned in a single sentence in the main text ([[L:Halving the training set]]).

*(Major) Selection analysis (RQ5): This is not a new validation … I suggest removing this section and adjusting RQ5 and Recommendation 4 in the Discussion.*

We removed the selection section and its figure and table from the main text, together with RQ5. The single new finding, that ranking by the lower bound did not increase the mean phenotype of the selected candidates, is now one sentence in the recommendations ([[L:Prediction intervals qualify rankings]]). The analysis remains in File S2. The recommendations were rewritten as a prose paragraph, and the former Recommendation 4 was merged into it.

*(Major) R2 and k: Using k = 5 across all species has no clear statistical or biological justification. In pine, one cluster has only 3 trees; in oyster, there are 4 real families, yet 5 clusters were used. … k should be defined for each dataset, specifying what each group represents … It may also be worth using the genomic relationship matrix to report the average relatedness within groups.*

We agree and have replaced the fixed k = 5 with deployment groups defined for each dataset by a stated rule ([[L:Deployment groups for leave-one-group-out validation]]):

* For eastern oyster the groups are the 4 F2 families identified in the data.
* For every other dataset, k is chosen from 2–10 by maximizing the mean silhouette width of k-means clusters on the first 10 genomic principal components (Rousseeuw 1987), a standard criterion for how well separated clusters are. Applied to oyster, this rule also selects k = 4.
* Groups smaller than max(20, 2% of n) are never held out and always stay in the training set, because coverage within relatedness quintiles cannot be estimated for them. This deals with the 3-tree pine cluster and similar small outlier groups.

The new Table 1 reports, for every dataset, k, the number and sizes of held-out groups, the mean genomic relationship within groups and between groups, and the mean largest relationship of a group member to any training individual. File S2 adds the silhouette curves and per-group statistics. The Results describe what the groups represent ([[L:In the inbred panels the groups correspond]]). The selected k ranged from {{grp_k_min}} to {{grp_k_max}} across the non-oyster datasets, and the mean relationship within held-out groups ranged from {{grp_gw_min}} to {{grp_gw_max}}, against {{grp_gb_min}} to {{grp_gb_max}} between groups. Group members were thus more closely related to each other than to the rest of the population in every dataset, although the contrast was weak in wheat and pig. In {{grp_n_kmax}} datasets the silhouette maximum lay at the upper end of the search range (*k* = 10), so these populations have no clearly preferred number of groups; we state this in the Results ([[L:the silhouette maximum lay at the upper end]]) and the Limitations. For most datasets the groups cannot be mapped to named heterotic groups or pedigrees, because EasyGeSe does not provide that information, and we say so explicitly. The original k = 5 regime and the k = 3 and k = 10 variants are retained in the supplement, so that the effect of the change can be assessed (deviation D8).

*(Minor) Method workflow: … a figure illustrating the validation workflow (R1, R2, R3, and the internal validation of KinCP) is missing.*

We added Figure 2, a validation workflow ([[L:Figure 2 summarizes the validation design]]). It shows the outer regimes and, within each outer training set, the GBLUP fit that supplies d and the variance components, the base predictor fit, the inner cross-fitting that builds the calibration pools, and the scoring of held-out candidates.

*(Major) Redundant tables and figures: Several tables show the same results as the figures (paired comparisons, ablation, other predictors, simulation, and sensitivity). It would be better to choose one format for each result and move the rest to the supplement.*

Each result is now shown in one format in the main text:

* Main tables: datasets and groups (Table 1); calibration summary (Table 2); paired tests on the primary endpoint (Table 3).
* Main figures: method (Figure 1); workflow (Figure 2); data and relatedness (Figure 3); conditional coverage (Figure 4); per-unit coverage (Figure 5); ablation (Figure 6); base predictors (Figure 7); simulation (Figure 8).
* Moved to File S2 only: the ablation, base-predictor, simulation, sensitivity and runtime tables, and the full statistics.
* Moved to File S1: the forest plot of paired tests, sensitivity, runtime, error analysis and selection figures, and the supplementary regimes.

The number of main-text tables fell from 9 to 3 and the number of figures from twelve to 8.

*(Minor) Too many bullet lists: The objectives, methods, and results are written as lists … There are also some awkward phrases, such as the mention of an "internal review".*

All bullet lists were converted to prose, including the objectives (Introduction, [[L:We evaluate KinCP against these alternatives]]), methods, results, recommendations and limitations. The phrase "internal review" and similar wording were removed, and the text was edited throughout.

*(Minor) Role of GBLUP with RKHS and LightGBM: With these predictors, relatedness (d) still comes from GBLUP, meaning a separate GBLUP model must be fitted. This is not clear in the text. It is also unclear which model provides the variances used in the margin: GBLUP or the predictor itself.*

We clarified this in the Methods ([[L:For RKHS and LightGBM, which have no prediction error variance]]) and in the legend of Figure 7. For RKHS and LightGBM, a separate GBLUP model is fitted by REML to the same training set. It supplies d and the variance components σ̂²_g and σ̂²_e used in the predictive standard deviation σ(d). The RKHS or LightGBM model supplies only the point prediction and the residuals. The computational cost of this extra fit is included in the runtime results (File S2).

*(Minor) PEV: The classic GBLUP PEV performs well in random validation and in the simulation, and in R2 it is already quite accurate. The advantage of KinCP over it is consistent, but small on average, and KinCP itself is built on PEV. The abstract and conclusions could make this clearer.*

We agree and have made this explicit in the Abstract, the Article Summary, the Results ([[L:The model-based intervals were already]]), the Discussion ([[L:Given that model-based intervals were already good]]) and the Conclusions ([[L:Model-based intervals from GBLUP, whether frequentist]]). We now state that the PEV-based intervals, frequentist and Bayesian, were already well calibrated in most settings, that KinCP's advantage over them is consistent but small, and that KinCP builds on the PEV. Its main benefits are robustness to the Gaussian model and applicability to any predictor.

# Additional changes

Beyond the reviewers' requests, we made the following changes:

* the dataset-specific groups also replace the fixed k = 5 in the simulation;
* the article now follows the GENETICS style (Abstract of at most 250 words without abbreviations, Article Summary, name–year citations, tables at the end of the text, figures as separate files with legends and alternative text, line and page numbers);
* the text follows GENETICS style (US spelling, numerals for numbers, abbreviations defined at first use, figure panels labeled a, b, …, figures with legends and alt text, and results reported once, in the Results);
* the use of a large language model is described in Materials and methods, as GENETICS requires ([[L:Use of a large language model]]).

Seven references were added (Rousseeuw 1987; Sorensen and Gianola 2002; Burgueño *et al.* 2012; de los Campos *et al.* 2013; Jarquín *et al.* 2014; Pérez and de los Campos 2014; Lopez-Cruz *et al.* 2015).

We thank the editor and reviewers again for comments that substantially improved the manuscript.

Sincerely,

Dr Divya Meena Sundaram (Divya Meena S; corresponding author), on behalf of both authors
