::: {custom-style="Title"}
Relatedness-aware calibration of genomic prediction intervals: kinship-aware conformal prediction across 10 plant and animal species
:::

::: {custom-style="Authors"}
P N Bhargav Teja^1^ and Divya Meena S^1,\*^
:::

::: {custom-style="Affiliation"}
^1^School of Computer Science and Engineering, Vellore Institute of Technology, Vellore 632014, Tamil Nadu, India
:::

**Running title:** Relatedness-aware genomic prediction intervals

**Keywords:** genomic prediction; genomic selection; prediction interval; conformal prediction; prediction error variance; Bayesian prediction; genomic relationship; uncertainty quantification

**\*Corresponding author:** Divya Meena S, School of Computer Science and Engineering, Vellore Institute of Technology, Vellore 632014, Tamil Nadu, India. E-mail: divyameena.s@vit.ac.in

# Abstract

Breeders selecting individual candidates from genomic predictions need prediction intervals that are reliable for candidates with different degrees of relatedness to the training population. We measure relatedness by the prediction error variance of genomic best linear unbiased prediction and propose kinship-aware conformal prediction, which calibrates intervals on residuals from random and genomic-group cross-validation within the training set, normalized by and localized in this measure. We compare it with frequentist and fully Bayesian model-based intervals, standard conformal intervals and a parametric calibration on 24 traits of barley, common bean, lentil, loblolly pine, eastern oyster, maize, pig, rice, soybean and wheat, under random cross-validation and leave-one-group-out validation with groups defined for each dataset, and in simulations with known genetic values. Conformal intervals that ignored relatedness over-covered close relatives and under-covered distant candidates; for candidates from held-out groups, nominal 90% split-conformal and cross-validation-based intervals covered 0.851 and 0.858 of phenotypes. Model-based intervals adapted to relatedness and were nearly calibrated there, covering 0.892 (frequentist) and 0.896 (Bayesian). Kinship-aware intervals covered 0.897 and had a lower relatedness-conditional coverage error (0.037, against 0.049 and 0.049). This advantage over model-based intervals was consistent but small. Relatedness-blind conformal intervals had larger errors on average (0.061 and 0.064), also with kernel and tree-based predictors, although paired differences varied between traits. A calibration set spanning close and distant relatives was the most important ingredient, and a parametric calibration on the same set performed equally well. Genomic prediction intervals should be validated conditionally on relatedness to the training population.

# Article summary

Breeders choose individual plants and animals on the basis of genomic predictions and need to know how uncertain each prediction is. This study compares ways of attaching uncertainty ranges to genomic predictions for 24 traits in 10 crop, tree and livestock species. Standard distribution-free ranges that ignore relatedness are too narrow for candidates that are only distantly related to the individuals used to build the prediction. Ranges from the classical mixed model adapt to relatedness and are nearly correct. A new kinship-aware calibration is slightly more accurate and also works for machine-learning predictors. Breeders should check uncertainty separately for close and distant relatives.


# Introduction

Genomic prediction uses genome-wide markers to predict the genetic merit or future phenotype of individuals that have been genotyped but not yet phenotyped (Meuwissen *et al.* 2001). It is now routine in animal and plant breeding (Crossa *et al.* 2017), and its methodological literature is dominated by point accuracy: the correlation between predicted and observed values, usually estimated by cross-validation. Selection decisions are made on individual candidates, however, and the reliability of an individual prediction varies widely, so 2 candidates with the same predicted value can carry very different risks. Uncertainty statements that are correct for the candidates actually being selected are therefore a prerequisite for risk-aware selection (Ahlinder and Waldmann 2026).

Quantitative genetics has long recognized that relatedness to the training population is the main determinant of individual prediction reliability. Accuracy decreases as the relationship between a candidate and the reference population decreases (Habier *et al.* 2007; Clark *et al.* 2012; Pszczola *et al.* 2012), and family relationships matter more than linkage disequilibrium *per se* (Wientjes *et al.* 2013). Random cross-validation in structured populations therefore overstates the accuracy expected for new families or sub-populations (Werner *et al.* 2020). In mixed-model theory these effects are summarized by the prediction error variance (PEV) of genomic best linear unbiased prediction (GBLUP) (Henderson 1975; VanRaden 2008), which yields Gaussian prediction intervals whose width grows as relatedness falls.

Two established routes lead from a genomic prediction model to a prediction interval. The first is model-based. Besides the frequentist PEV interval, Bayesian whole-genome regression gives the posterior predictive distribution of a future phenotype or breeding value, integrating over the uncertainty of all model parameters, including the variance components (Sorensen and Gianola 2002; de los Campos *et al.* 2013; Pérez and de los Campos 2014). Software such as the BGLR package (Bayesian generalized linear regression) makes fully Bayesian GBLUP routine (Pérez and de los Campos 2014), and posterior uncertainty is beginning to be propagated into selection decisions (Ahlinder and Waldmann 2026). Model-based intervals are as good as the model behind them, however. They assume that the linear mixed model, its Gaussian distributions and its genetic covariance hold for the candidates, and whether the resulting intervals are calibrated must be checked empirically. Model-based intervals are also unavailable for nonlinear or machine-learning predictors.

The second route is conformal prediction, which gives intervals with finite-sample coverage guarantees for any predictor (Vovk *et al.* 2022; Lei *et al.* 2018; Angelopoulos and Bates 2023). The guarantee rests on exchangeability between the calibration residuals and the residual of the new observation. Conformal and related calibrated intervals have been proposed for polygenic scores in human populations (Sun *et al.* 2021; Hou *et al.* 2024; Xu *et al.* 2025; Kodji *et al.* 2026), some with group-conditional calibration across ancestry groups (Sun *et al.* 2021; Kodji *et al.* 2026), and split-conformal intervals have been suggested for genomic selection on simulated data (Kumar 2026). In human polygenic scores, accuracy decays continuously with the genetic distance of an individual from the training data (Ding *et al.* 2023), which motivated context-specific calibration (Hou *et al.* 2024). Breeding populations are more extreme. They consist of families and closely related lines, and in the scenarios that matter most the candidates belong to new crosses, new families or new sub-populations. A calibration hold-out drawn at random from the training population is then more closely related to the remaining training individuals than the candidates are, and exchangeability fails along a known and measurable axis: relatedness to the training set. The statistical literature offers general tools for such situations, including normalized scores (Papadopoulos *et al.* 2002; Lei *et al.* 2018), weighted conformal prediction under covariate shift (Tibshirani *et al.* 2019; Barber *et al.* 2023), localized conformal prediction (Guan 2023), group-conditional guarantees (Vovk 2013; Dunn *et al.* 2023; Bhattacharyya and Barber 2026) and conditional guarantees over function classes (Gibbs *et al.* 2025). These tools need the right covariate and a calibration design in which their assumptions are plausible.

Here we connect these lines of work. We use the GBLUP prediction error variance, scaled by the genetic variance, as a genotype-only measure of each candidate's genomic relatedness to the training set; we call the approach kinship-aware, where kinship refers to genomic relationships. We propose kinship-aware conformal prediction (KinCP), which combines a calibration pool of out-of-fold residuals from random and genomic-cluster cross-fitting, so that it spans close and distant relatives, with nonconformity scores normalized by the PEV-implied predictive standard deviation and a conformal quantile localized in the relatedness covariate. Intervals are for the phenotype a candidate will express, which is the quantity breeders observe when they validate predictions. We regard the calibration design, a relatedness-diverse pool together with the PEV covariate, as the main contribution and KinCP as its distribution-free implementation. We do not claim a new conformal theorem, and we compare KinCP directly with the model-based alternatives, frequentist and fully Bayesian, and with a parametric calibration fitted to the same pool.

We evaluate KinCP against these alternatives on 24 traits from 10 plant and animal species in the EasyGeSe resource (Quesada-Traver *et al.* 2025). The core of the evaluation is the contrast between random cross-validation and leave-one-group-out validation, in which whole genomic groups, defined for each dataset by a stated criterion, are predicted from the remaining groups. We ask how miscalibrated standard frequentist, Bayesian and conformal intervals are across relatedness levels in these 2 regimes, whether KinCP restores coverage that holds across relatedness levels, which of its components are responsible, and whether the conclusions hold for nonlinear predictors and in simulations on real genotypes with known genetic values. The original design, endpoints and statistical tests were fixed before any model was fitted, and every later addition is listed as a deviation (File S1); in particular, the dataset-specific groups of the main leave-one-group-out regime, the Bayesian benchmark and the calibrated variant of KinCP were added in this revision in response to review (deviation D8).


# Materials and methods

## Data

We used the 10 datasets of EasyGeSe (Quesada-Traver *et al.* 2025; Zenodo record 15348871; license CC-BY 4.0) exactly as distributed; EasyGeSe documents their original sources and quality control. The species were barley (*Hordeum vulgare*), common bean (*Phaseolus vulgaris*), lentil (*Lens culinaris*; Haile *et al.* 2020), loblolly pine (*Pinus taeda*; Resende *et al.* 2012), eastern oyster (*Crassostrea virginica*), maize (*Zea mays*; Washburn *et al.* 2025), pig (*Sus scrofa*), rice (*Oryza sativa*; Zhao *et al.* 2011), soybean (*Glycine max*; Kaler *et al.* 2017) and wheat (*Triticum aestivum*; Gogna *et al.* 2022). Genotypes were recoded as allele dosages 0, 1 or 2; the wheat file, coded −2/0/2, was shifted to this scale and inbred panels coded 0/2 were kept as they were. Monomorphic markers were dropped, no further filtering or imputation was applied, and all 30 files were verified against the Zenodo MD5 checksums.

Traits were selected by a rule fixed in advance that does not look at results. A trait was eligible if it had at least 200 phenotyped individuals and at least 30 distinct values, and within each dataset we took up to 3 eligible traits with the largest number of records, breaking ties by column order. This gave 24 dataset × trait units (Table 1). Most EasyGeSe phenotypes are adjusted means (best linear unbiased estimates) across environments; the analyses therefore concern single-trait prediction of an across-environment phenotype. Near-duplicate genotypes, defined as distinct individuals with a standardized genomic relationship above 0.95, were counted, and a sensitivity analysis kept one individual per near-duplicate group.

## Genomic relationships and deployment groups

Let $\mathbf{X}$ be the $n \times m$ dosage matrix, $p_k$ the frequency of the counted allele at marker $k$ over all genotyped individuals, and $\mathbf{Z} = \mathbf{X} - \mathbf{1}\,2\mathbf{p}^{\top}$. The genomic relationship matrix (VanRaden 2008) is

$$\mathbf{G} = \frac{\mathbf{Z}\mathbf{Z}^{\top}}{2\sum_{k=1}^{m} p_k (1 - p_k)}. \qquad (1)$$

Allele frequencies and $\mathbf{G}$ use genotypes only. Selection candidates are genotyped before they are selected, so computing $\mathbf{G}$ over all individuals uses no phenotype information and is legitimate in deployment. Principal components (PCs) were taken from the relationship matrix of standardized genotypes.

Deployment groups for leave-one-group-out validation were defined for each dataset by a rule stated before the revised experiments were run. For eastern oyster, whose individuals belong to 4 F2 families encoded in the EasyGeSe identifiers, the groups were these families. For every other dataset we applied *k*-means clustering (10 restarts, fixed seed) to the first 10 PCs for *k* = 2, …, 10 and chose the *k* that maximized the mean silhouette width (Rousseeuw 1987), a standard measure of how well separated the clusters are. Groups with fewer than max(20, 0.02*n*) individuals are too small to estimate coverage within relatedness quintiles; they were never held out and stayed in every training set. Applied to oyster, the silhouette rule also selected *k* = 4. To describe what each group represents, we report for every dataset the number and sizes of the groups, the mean genomic relationship within groups and between each group and the rest of the population, and the mean, over group members, of the largest standardized relationship to any individual outside the group (Table 1; File S2, sheet S2_groups).

## Base predictors

Phenotypes were standardized in every outer fold with the mean and standard deviation (SD) of the training individuals only.

**GBLUP.** The model is $\mathbf{y} = \mathbf{1}\mu + \mathbf{g} + \mathbf{e}$ with $\mathbf{g} \sim N(\mathbf{0}, \sigma^2_g \mathbf{G})$ and $\mathbf{e} \sim N(\mathbf{0}, \sigma^2_e \mathbf{I})$. The variance components were estimated by restricted maximum likelihood (REML) on the training individuals with the spectral method of Kang *et al.* (2008): a grid search over $\log\delta$, $\delta = \sigma^2_e/\sigma^2_g$, followed by bounded Brent refinement.

**Reproducing kernel Hilbert space regression.** Reproducing kernel Hilbert space (RKHS) regression (Gianola and van Kaam 2008; de los Campos *et al.* 2010) uses the same mixed-model machinery with a Gaussian kernel $K_{ij} = \exp(-D^2_{ij}/\mathrm{median}(D^2))$, where $D^2_{ij} = G_{ii} + G_{jj} - 2G_{ij}$, and its own REML variance components for the point prediction.

**LightGBM.** Gradient-boosted trees (Ke *et al.* 2017) were fitted with hyper-parameters fixed in advance (500 trees, learning rate 0.05, 31 leaves, column subsampling 0.3, row subsampling 0.8, at least 10 samples per leaf) on at most 10,000 evenly spaced markers.

For RKHS and LightGBM, which have no prediction error variance of their own, a separate GBLUP model was fitted by REML to the same training set. This GBLUP fit supplies the relatedness covariate $d$ of Equation 2 and the variance components $\hat\sigma^2_g$ and $\hat\sigma^2_e$ used in the scale $\sigma(d)$ of Equation 3; the RKHS or LightGBM model supplies only the point prediction and the residuals.

## Relatedness covariate

For a training set $S$ (the outer training set $T$ or an inner subset of it) and a candidate $j$ with relationship vector $\mathbf{k} = \mathbf{G}_{S,j}$, let $\mathbf{V} = \mathbf{G}_{S,S} + \delta\mathbf{I}$. The prediction error variance of the GBLUP phenotype prediction, in universal-kriging form so that it includes the uncertainty of the estimated mean, is $\sigma^2_g d_j + \sigma^2_e$, with

$$d_j = G_{jj} - \mathbf{k}^{\top}\mathbf{V}^{-1}\mathbf{k} + \frac{\left(1 - \mathbf{1}^{\top}\mathbf{V}^{-1}\mathbf{k}\right)^2}{\mathbf{1}^{\top}\mathbf{V}^{-1}\mathbf{1}}. \qquad (2)$$

The quantity $d_j$ is the PEV of the genetic value in units of $\sigma^2_g$. It is small for candidates with many close relatives in $S$ and approaches $G_{jj}$ for unrelated candidates, and $1 - d_j/G_{jj}$ is the classical reliability. Because $d_j$ depends only on genotypes, on the training set and on $\delta$, it can be computed for any candidate and used with any base predictor. We write

$$\sigma(d) = \left(\hat\sigma^2_g\, d + \hat\sigma^2_e\right)^{1/2} \qquad (3)$$

for the PEV-implied predictive standard deviation, with variance components from the outer training set.

## Prediction-interval methods

Let $\hat y_j$ be the base prediction for candidate $j$ from the model fitted to the training set $T$. The nominal coverage was $1 - \alpha = 0.90$; $\alpha = 0.05$ and $0.20$ were used in sensitivity analyses. We compared KinCP with 9 alternatives, described below. In the paired tests the out-of-fold quantile interval is analyzed with the ablations, because it is KinCP without any of its components, and the calibrated variant KinCP-LCP (defined below) takes its place among the alternatives.

**Model-based intervals.** The Gaussian PEV interval (Gauss-PEV; GBLUP only) is $\hat y_j \pm z_{1-\alpha/2}\,\sigma(d_j)$, where $z_{1-\alpha/2}$ is the standard normal quantile and the variance components are the REML estimates. The fully Bayesian GBLUP interval (Bayesian GBLUP) uses the same model with a flat prior on $\mu$ and the default scaled-inverse chi-square priors of BGLR for $\sigma^2_g$ and $\sigma^2_e$ (Pérez and de los Campos 2014). We fitted it with the BGLR package (version 1.1.4; RKHS model with kernel $\mathbf{G}_{T,T}$; 5,000 iterations, 1,000 discarded as burn-in, every fourth draw kept, giving 1,000 posterior draws) to the training phenotypes of each outer fold. Given one posterior draw $(\sigma^{2(s)}_g, \sigma^{2(s)}_e)$, the posterior predictive distribution of a candidate's phenotype is Gaussian with mean $\hat y^{(s)}_j$, the GBLUP prediction at $\delta^{(s)} = \sigma^{2(s)}_e/\sigma^{2(s)}_g$, and variance $\sigma^{2(s)}_g d^{(s)}_j + \sigma^{2(s)}_e$, where $d^{(s)}_j$ is Equation 2 evaluated at $\delta^{(s)}$. The posterior predictive distribution is therefore the mixture

$$p(y_j \mid \mathbf{y}_T) \approx \frac{1}{S}\sum_{s=1}^{S} N\!\left(y_j;\; \hat y^{(s)}_j,\; \sigma^{2(s)}_g d^{(s)}_j + \sigma^{2(s)}_e\right), \qquad (4)$$

a Rao–Blackwellized form of sampling the candidates' genetic values, which BGLR would do if the candidates' phenotypes were coded as missing. The interval is formed by the $\alpha/2$ and $1 - \alpha/2$ quantiles of Equation 4. It differs from Gauss-PEV only by integrating over the uncertainty of the variance components and by the priors.

**Relatedness-blind intervals.** The homoscedastic Gaussian interval (Gauss-homosc) is $\hat y_j \pm z_{1-\alpha/2}\,s_r$, with $s_r$ the standard deviation of random 5-fold out-of-fold residuals in $T$. Split conformal prediction (SCP; Lei *et al.* 2018) refits the model on a random 80% of $T$ and uses the $\lceil (1-\alpha)(n_c+1)\rceil$-th smallest absolute residual of the remaining $n_c$ individuals as the half-width. NormCP is SCP with scores $|r_i|/\sigma(d_i)$ and half-width $\hat q\,\sigma(d_j)$, i.e. normalization without any change to the calibration set. CV+, the cross-validation version of the jackknife+ (Barber *et al.* 2021), uses random 5-fold cross-fitting in $T$: with $\hat y^{(-k(i))}_j$ the prediction for $j$ from the model fitted without the fold containing training individual $i$ and $R_i$ the absolute out-of-fold residual of $i$, the bounds are the $\lfloor \alpha(n+1)\rfloor$-th smallest value of $\{\hat y^{(-k(i))}_j - R_i\}$ and the $\lceil (1-\alpha)(n+1)\rceil$-th smallest value of $\{\hat y^{(-k(i))}_j + R_i\}$. The out-of-fold quantile interval (OOF-quantile) places the conformal quantile of absolute random-fold out-of-fold residuals around $\hat y_j$; it mirrors the cross-validated residual quantiles of PredInterval (Xu *et al.* 2025) and is also KinCP with none of its components.

**Parametric calibration.** CalPred-style calibration, in the spirit of Hou *et al.* (2024), models a residual as $r \sim N\left(m_0 + m_1 c,\; \exp\{2(a + bc)\}\right)$, where the context $c$ is the standardized $\log d$, and is fitted by maximum likelihood either to the random-fold residuals ("random pool") or to the relatedness-diverse pool used by KinCP ("pool A").

## Kinship-aware conformal prediction

KinCP has 3 components (Figure 1).

*A, calibration pool.* Two cross-fitting schemes are run inside $T$: random 5-fold, and genomic-cluster folds obtained by *k*-means (10 restarts) with $k = \min\{5, \max(2, \lfloor |T|/20 \rfloor)\}$ on the training individuals' PC scores. The inner clustering is part of the method; it is fixed in advance and uses only the training set. Its purpose is only to generate calibration residuals for weakly related individuals, not to reproduce the deployment groups; a variant whose inner folds matched the deployment groups did not reduce the conditional error (File S2). Each scheme yields an out-of-fold residual $r_i$ for every training individual, and $d_i$ is computed with Equation 2 relative to the inner training subset that produced it. The pool $\{(r_i, d_i)\}$ has $2|T|$ members and contains residuals of close relatives (random folds) and of distant relatives (cluster folds).

*B, normalized scores.* The nonconformity score of pool member $i$ is

$$s_i = \frac{|r_i|}{\sigma(d_i)}. \qquad (5)$$

*C, localization.* For candidate $j$, pool member $i$ receives the weight

$$w_i(j) = \exp\!\left\{-\frac{(\log d_i - \log d_j)^2}{2h_j^2}\right\}, \qquad (6)$$

and the candidate's own weight, 1, is placed at $+\infty$ (Tibshirani *et al.* 2019; Guan 2023). KinCP's quantile is

$$\hat q_j(\tau) = \inf\left\{ s : \frac{\sum_i w_i(j)\,\mathbf{1}[s_i \le s]}{\sum_i w_i(j) + 1} \ge \tau \right\} \qquad (7)$$

with $\tau = 1 - \alpha$, and the interval is $\hat y_j \pm \hat q_j(\tau)\,\sigma(d_j)$. The default bandwidth is $h = 0.5\,\mathrm{SD}(\log d_i)$. It is widened by a factor of 1.25 (at most 60 times) for each candidate until $\sum_i w_i(j) \ge 50$, which prevents uninformative infinite intervals for candidates outside the pool's range of $d$ (deviation D1). The bandwidth depends only on genotype-derived covariates, never on outcomes. The ablations removed every non-empty subset of A, B and C: without A the pool contains random-fold residuals only, without B the scores are $|r_i|$ with unit scale, and without C the quantile is unweighted.

**Calibration of the localized quantile.** Using the nominal level $\tau = 1 - \alpha$ in Equation 7 does not by itself guarantee coverage, because the kernel is centered on the candidate and the weights are therefore not symmetric between the candidate and the pool members (Guan 2023). Guan (2023) showed that marginal coverage is restored under exchangeability by a data-dependent level. For pool member $i$, let $F_i$ be the distribution of the $n + 1$ scores (the $n$ pool scores and the candidate's) weighted by the localizer centered on $d_i$, and let $Q(\tau; F)$ denote its $\tau$-quantile. The calibrated level is the smallest $\tau$ such that

$$\sum_{i=1}^{n+1} \mathbf{1}\!\left[ s_i \le Q(\tau; F_i) \right] \ge (1-\alpha)(n+1), \qquad (8)$$

and the interval is $\hat y_j \pm \hat q_j(\tau)\,\sigma(d_j)$, which has marginal coverage of at least $1 - \alpha$ when the $n + 1$ pairs $(d, s)$ are exchangeable (Guan 2023). The candidate's score in Equation 8 is unknown. We placed it below every pool score in each $F_i$ and dropped the candidate's own term from the sum. Both choices can only increase $\tau$, so the resulting interval contains the exact localized conformal interval. The guarantee of Guan (2023) assumes calibration scores that are exchangeable with the candidate's score, as in split conformal prediction. KinCP's cross-fitted pool departs from this assumption (see below), so for KinCP-LCP the calibrated level makes the marginal guarantee approximate rather than exact. We call this calibrated variant KinCP-LCP and report it alongside KinCP. With the default bandwidth floor the localizer of each pool member is widened as for the candidates, which makes the construction symmetric only approximately (a candidate changes a pool member's weight sum by at most 1 out of at least 50); a version with one fixed bandwidth, which is exactly symmetric, is reported in File S2.

**What the guarantees cover.** Exchangeability between pool members and candidates is exactly what fails when candidates are less related to the training set than the calibration individuals are. Our design assumption is weaker: the conditional distribution of the normalized score given $d$ is the same for pool members and candidates, and only the distribution of $d$ differs (relatedness-conditional invariance). Under this assumption, weighting pool members by the density ratio of $d$ gives finite-sample marginal coverage (Tibshirani *et al.* 2019), and localization in $d$, as in Equation 7, approximates coverage conditional on $d$ (Guan 2023). KinCP departs from these conditions in 3 further ways: the pool residuals come from models trained on subsets of $T$ while the interval is centered on the full-training-set prediction, as in the cross-validated residual quantiles of PredInterval, which has no CV+-type guarantee; each training individual contributes 2 dependent residuals; and the invariance assumption holds only approximately, for example when candidates with the same $d$ differ in the linkage disequilibrium between markers and causal loci or in systematic prediction bias. KinCP therefore has no exact finite-sample guarantee under deployment shift. Its design choices are aimed at making the invariance assumption plausible: cross-fitting with genomic clusters places calibration residuals at the levels of $d$ that candidates actually reach, and normalization by $\sigma(d)$ removes the first-order dependence of the residual scale on relatedness. We therefore evaluated calibration empirically, conditionally on $d$, on an independent relatedness measure and within held-out groups.

## Validation design and leakage control

Figure 2 summarizes the validation design. In random cross-validation (R1) we used the 5 5-fold EasyGeSe assignments, giving 25 outer folds per unit. In leave-one-group-out validation (R2) each dataset-specific group (see above) was held out in turn, and the analysis was repeated with 5 seeds for all stochastic components; the seeds share the outer folds and differ only in inner randomness. R1 and R2 are the main analyses. The supplementary analyses were: the cluster-out regime of the original pre-specified design, with *k* = 5 *k*-means clusters in every dataset, and variants with *k* = 3 and *k* = 10 (GBLUP, 1 seed); R1 with the training set randomly reduced to 50% (R3); near-duplicate removal; and the simulation described below. RKHS was run on R1 (first repeat) and R2 (2 seeds), and LightGBM on R1 (first repeat) and R2 (1 seed), but not on maize, for compute reasons (deviation D5). The LightGBM analyses under R1 and the RKHS and LightGBM analyses under the *k* = 5 cluster-out regime were carried over unchanged from the original analysis, which preceded KinCP-LCP, so KinCP-LCP is not available for them; all other analyses were re-run for this revision (deviation D8). Bayesian GBLUP was fitted in every GBLUP outer fold of R1 and R2, except that for the 3 largest datasets it was fitted in the first seed only (maize) or the first 3 seeds (barley, pig), for compute reasons (deviation D8); because every individual is tested once in each seed, its metrics for these datasets are computed from the seeds in which it was fitted.

Phenotype scaling, REML, Bayesian model fitting, hyper-parameters, cross-fitting, calibration scores and the variance components in $\sigma(d)$ used training individuals only; inner cross-fitting reused the outer-fold $\delta$ (deviation D3). Seeds {11, 22, 33, 44, 55} were fixed in advance and tied to repeats. The R1 repeats re-use the same individuals, so they are not independent replicates. Test folds with fewer than 5 individuals were skipped. Split conformal fits its model on 80% of the training set by construction. LightGBM hyper-parameters were not tuned, which may limit its point accuracy but affects all interval methods equally, because they share the base predictor.

## Simulation with known genetic values

Additive traits were simulated on the real genotypes of loblolly pine, pig and maize with heritability $h^2 \in \{0.2, 0.5, 0.8\}$ and 10 or 1,000 quantitative trait loci (QTL), drawn among markers with minor-allele frequency above 0.01, with standard-normal effects; there were 5 replicates per setting. Genetic values were scaled to variance $h^2$ and environmental noise had variance $1 - h^2$. Each replicate was analyzed with GBLUP under R1 (seeded random 5-fold) and R2 (dataset-specific groups). The contrast between 10 and 1,000 loci changes the genetic architecture and the linkage disequilibrium between markers and causal loci, which is one source of differences between candidates with the same $d$.

## Endpoints and statistical analysis

For each unit, regime and base predictor, test records were pooled over folds and repeats. The endpoints were marginal coverage and its absolute deviation from 0.90; the relatedness-conditional coverage error (CE), which is the primary endpoint,

$$\mathrm{CE} = \frac{1}{5}\sum_{b=1}^{5} \left| \widehat{\mathrm{cov}}_b - (1-\alpha) \right|, \qquad (9)$$

where $\widehat{\mathrm{cov}}_b$ is the coverage within quintile $b$ of $d$; the coverage in the worst quintile; the mean width in phenotypic standard deviations; and the interval score (IS) (Gneiting and Raftery 2007),

$$\mathrm{IS}_\alpha(l, u; y) = (u - l) + \frac{2}{\alpha}(l - y)\,\mathbf{1}[y < l] + \frac{2}{\alpha}(y - u)\,\mathbf{1}[y > u], \qquad (10)$$

a proper scoring rule that trades width against misses. A perfectly calibrated method still shows a conditional error from binomial sampling within quintiles; as a reference we report its expected value for one pass over the data. Under R1 each individual is tested in 5 repeats, so pooled R1 errors can fall below this single-pass floor. Because the primary endpoint bins candidates by $d$, which is also KinCP's localization variable, we repeated it on quintiles of the maximum standardized genomic relationship to the training set, a relatedness measure that KinCP does not use. Under R2 we also computed each method's coverage within every held-out group and the group's mean residual, a measure of systematic prediction bias for that group.

The unit of analysis was the dataset × trait combination. KinCP was compared with each alternative by two-sided Wilcoxon signed-rank tests (Wilcoxon 1945) paired by unit, with *P*-values Holm-adjusted (Holm 1979) within each family defined by base predictor × endpoint × comparison set (alternatives or ablations), across the 2 main regimes. Effect sizes were the median paired difference (alternative minus KinCP; positive values favor KinCP) with 95% percentile-bootstrap confidence intervals (CIs) (10,000 resamples; Efron 1979) and the matched-pairs rank-biserial correlation (Kerby 2014). Traits from the same dataset share genotypes, so units are not fully independent; we therefore also report species-level tests (traits averaged within species) and per-species results (see Results).

## Software, reproducibility and pre-specification

The analysis used Python 3 with NumPy, SciPy, scikit-learn and LightGBM, and R with BGLR, on a 4-core CPU without a GPU. A single command regenerates every result, table and figure from the public data, and every number in this article is inserted automatically from the generated result files. The study design was committed to version control before any model was fitted. File S1 lists all deviations from it. Deviations D1–D5 were made for compute reasons or found in a pipeline smoke test; D6 and D7 (exploratory variants and robustness analyses) were added after the main results had been seen; and D8 lists the analyses added in this revision at the request of the reviewers: Bayesian GBLUP, the calibrated variant KinCP-LCP, the dataset-specific deployment groups, which replace the pre-specified *k* = 5 clusters as the main cluster-out regime, and the within-group analysis.

**Use of a large language model.** Between October and December 2026 the authors used Claude, a large language model developed by Anthropic (model and version: [AUTHORS: INSERT MODEL NAME AND VERSION]; accessed through the Claude Code command-line agent, Anthropic), as an interactive coding and editing assistant. The authors gave instructions in natural language, for example to implement a specified method, run the pre-specified analyses, check text against the result files or edit a paragraph; the model wrote and ran Python and R code in the project repository and proposed text, and all code is included in File S3. Every number in the article is inserted automatically from the result files generated by that code. The authors designed the study, reviewed and tested the code, checked all results and text, and take full responsibility for the content, including its accuracy and the attribution of sources.


# Results

## Datasets, deployment groups and relatedness

The 24 traits came from datasets of 324 to 4,421 genotyped individuals and 4,782 to 201,896 polymorphic markers (Table 1). The deployment groups differed between datasets in number and in distinctness. The silhouette criterion selected between 3 and 10 groups for the 9 datasets without known families, and the 4 F2 families of eastern oyster were used as they are. In every dataset, members of a held-out group were more closely related to each other than to members of other groups: the mean genomic relationship within groups ranged from 0.06 to 1.03 across datasets, against -0.40 to -0.01 between groups (Table 1). The contrast was weakest in wheat (0.06 against -0.01) and pig (0.12 against -0.03), whose populations are only weakly structured, and strongest in barley, lentil and rice. In loblolly pine, for example, the rule produced 10 clusters, of which 7 were large enough to be held out; the 3 small clusters (1, 2 and 14 trees) stayed in every training set, so very small outlier groups no longer define a held-out fold. In 5 datasets (lentil, loblolly pine, maize, soybean and wheat) the silhouette maximum lay at the upper end of the search range, *k* = 10; these populations have no clearly preferred number of groups, and their groups are best read as a partition into 10 genomic sub-populations rather than as natural units. In the inbred panels the groups correspond to genetically distinct sub-populations of the panel, but EasyGeSe provides no pedigree or heterotic-group labels with which they could be matched.

GBLUP predictive ability under random cross-validation ranged from 0.29 to 0.90 (median 0.62) and fell to a median of 0.37 under leave-one-group-out validation, the familiar loss of accuracy for weakly related candidates (Habier *et al.* 2007; Clark *et al.* 2012; Werner *et al.* 2020). Candidates in held-out groups had systematically larger values of the relatedness covariate *d* than candidates in random cross-validation (Figure 3), so random cross-validation under-represents the weakly related candidates for which uncertainty matters most. Several panels contain many near-identical genotypes: 2,600 pairs above a standardized relationship of 0.95 in barley, 192 in soybean, 116 in maize and 37 in lentil.

## Calibration under random and leave-one-group-out validation

Under random cross-validation (R1), all methods reached close to nominal marginal coverage (Table 2). Mean coverage was 0.906 for KinCP, 0.903 for split conformal prediction (SCP), 0.910 for CV+, 0.905 for Gauss-PEV and 0.911 for Bayesian GBLUP. Marginal coverage concealed a systematic pattern, however. Relatedness-blind intervals over-covered the candidates most closely related to the training set and under-covered the least related ones (Figure 4): SCP covered 0.921 in the closest quintile of *d* and 0.880 in the most distant, and CV+ 0.931 and 0.881.

Under leave-one-group-out validation (R2), the relatedness-blind intervals also lost marginal coverage. Mean coverage was 0.851 for SCP, 0.858 for CV+, 0.852 for the homoscedastic Gaussian interval and 0.849 for the out-of-fold residual quantile, and it fell below 0.85 in 10 of 24 units with SCP and in 9 with CV+ (Figure 5). These methods calibrate on residuals of relatives that are closer to the training set than the candidates are, so their intervals were too narrow for new groups, and the shortfall was largest in the least-related quintile (CV+ covered 0.896 in the closest and 0.815 in the most distant quintile).

The model-based intervals were already well calibrated in most settings. Gauss-PEV, which uses the relatedness information of Equation 2 through its variance, had a conditional coverage error of 0.020 under R1 and 0.049 under R2, with mean coverage 0.892 under R2. Bayesian GBLUP intervals were nearly identical to Gauss-PEV: coverage 0.911 and 0.896, conditional error 0.022 and 0.049 under R1 and R2, and slightly wider intervals (2.77 against 2.74 phenotypic SD under R2). The posterior mean heritability agreed closely with the REML estimate (correlation across units 0.98; median difference -0.009), so integrating over the uncertainty of the variance components changed the predictive distribution little. Both model-based intervals were poorly calibrated for some units under R2; the lowest coverage was 0.803 for Gauss-PEV (pine rootnum).

Under R1, KinCP and KinCP-LCP had the lowest mean conditional coverage error (0.017). Under R2, KinCP, KinCP-LCP and CalPred-style calibration on the same pool shared the lowest mean conditional error (0.037; Table 2). Under R2 its marginal coverage was 0.897 (SD over units 0.027; minimum 0.848), and its worst-quintile coverage was 0.836, against 0.824 for Gauss-PEV and 0.771 for CV+. Its intervals were wider than those of the relatedness-blind conformal methods (2.75 against 2.46 phenotypic SD for CV+), as required to reach coverage. The calibrated level of Guan (2023), used by KinCP-LCP, was close to the nominal level (median 0.898 under R1 and 0.898 under R2 for nominal 0.90), and KinCP-LCP and KinCP had almost the same coverage (0.895 and 0.897 under R2) and conditional error (0.037 and 0.037).

On the interval score, which trades width against misses, KinCP's mean under R2 (3.68) was lower than that of CV+ (3.77) and Gauss-PEV (3.72), but the paired differences were not significant (Holm *P* = 1.000 and = 1.000); only SCP had a significantly worse interval score (*P* < 0.001). The benefit of KinCP is therefore mainly coverage close to the nominal level across relatedness, not a better trade-off between sharpness and coverage. Averaged over units, KinCP covered 0.893 in the closest and 0.898 in the most distant quintile of *d* under R2, but within units the coverage of the worst quintile remained below nominal, and the conditional error exceeded the error expected from binomial sampling alone (0.022).

## Paired comparisons

The paired tests on the primary endpoint (Table 3; File S1, Figure S1) compare KinCP with each alternative unit by unit, with Holm correction across the 9 alternatives (Methods) and both regimes. Against the relatedness-blind conformal intervals the mean difference in conditional error under R2 was large, but it varied between units. KinCP had a lower error than CV+ in 17/24 units (median paired difference 0.010, 95% CI 0.001 to 0.029; Holm *P* = 0.082) and than SCP in 17/24 (*P* = 0.104), so after correction for multiple testing these differences were not significant. Under R1 the differences were smaller but more consistent (CV+: 20/24 units, *P* = 0.003; SCP: *P* = 0.047). Against the model-based intervals the advantage was consistent in direction but small. KinCP had a lower error than Gauss-PEV in 16/24 units under R2 (median difference 0.006, 95% CI 0.000 to 0.021; *P* = 0.082) and in 15/24 units under R1 (*P* = 0.263), and than Bayesian GBLUP in 18/24 units under R2 (*P* = 0.018) and 15/24 under R1 (*P* = 0.063). That only the comparison with Bayesian GBLUP reached significance reflects small, consistent differences between 2 nearly identical intervals, not a substantive difference in their calibration. The mean reduction in conditional error relative to Gauss-PEV was 0.003 under R1 and 0.012 under R2. Against a CalPred-style parametric calibration fitted to the same relatedness-diverse pool, KinCP did not differ (R2 median difference -0.002, 95% CI -0.004 to 0.005; *P* = 0.855). The same calibration fitted to a random pool had a higher mean error under R2 (0.057), but the paired difference was not significant (*P* = 0.220).

Traits from the same species share genotypes. Treating species rather than traits as the unit (10 units; traits averaged within species) gave the same direction: under R2 KinCP had a lower conditional error than CV+ in 9/10 species (Holm *P* = 0.438) and than Gauss-PEV in 6/10 species (Holm *P* = 0.504); with 10 units these tests have limited power (File S2). Because the primary endpoint bins candidates by *d*, which KinCP also uses for localization, we repeated it on quintiles of the maximum genomic relationship to the training set. Under R2 the conclusions were unchanged (conditional error 0.034 for KinCP, 0.059 for CV+ and 0.046 for Gauss-PEV), whereas under R1 all methods were similar on this measure (File S2).

## Ablation

The ablation (Figure 6) identifies the calibration pool as the component with the largest effect. Without component A, so that the pool contained random-fold residuals only, the R2 conditional error rose from 0.037 to 0.049 (Holm *P* = 0.028) and coverage fell to 0.891; under R1 the same variant was as good as the full method (0.015), because a random-fold pool already covers the relatedness range of random-CV candidates. Without localization (A + B) the R2 error was 0.043 (*P* = 0.310). Without normalization (A + C) it was 0.033, slightly lower than with all 3 components (*P* = 0.443), whereas under R1 removing either normalization or localization increased the error slightly (0.020 and 0.023 against 0.017; *P* = 0.046 for both). Once the pool spans the relatedness range, normalization and localization are therefore partly interchangeable, but at least one of them is needed. We kept normalization because removing it increased the error under R1 and did not significantly reduce it under R2, and because it puts the scores of close and distant relatives on a common scale when the localizer must be widened: A alone gave 0.042 under R2 and 0.035 under R1, where pooling residuals of close and distant relatives without either over-covered (coverage 0.928). With no component, which is the out-of-fold residual quantile, the R2 error was 0.066 (*P* = 0.031).

## Coverage within held-out groups

Coverage within held-out groups shows how far candidates with the same relatedness differ in their error distribution. The mean residual of a held-out group, a measure of systematic prediction bias for that group, had a median absolute value of 0.277 phenotypic SD and a maximum of 1.821 (File S1, Figure S2). Coverage varied between groups within units: the mean standard deviation of group coverage was 0.082 for KinCP, 0.080 for Gauss-PEV, 0.080 for Bayesian GBLUP and 0.095 for CV+, and it remained 0.105 for KinCP and 0.102 for Gauss-PEV within the same tertile of *d*. Groups with larger absolute bias had lower coverage under each of the 7 methods analyzed (Spearman correlation -0.40 to -0.25; -0.253 for KinCP and -0.329 for Gauss-PEV). The mean lowest group coverage per unit was 0.745 for KinCP, 0.744 for Gauss-PEV and 0.693 for CV+. Relatedness-conditional calibration therefore holds on average over groups, but not for every group.

## Other base predictors and simulation

The pattern was similar for nonlinear predictors that have no prediction error variance of their own (Figure 7). For these predictors *d* and the variance components came from a separate GBLUP fit to the same training set. With RKHS regression under R2, coverage was 0.896 for KinCP against 0.851 for CV+ and 0.844 for SCP, with conditional errors of 0.038 for KinCP and 0.067 for CV+ (Holm *P* = 0.039). With LightGBM (21 units, maize excluded), coverage was 0.895 for KinCP against 0.863 for CV+ and 0.838 for SCP, with conditional errors of 0.038 for KinCP and 0.061 for CV+, a difference that was not significant in the paired test (*P* = 0.651; LightGBM was run with 1 seed). As with GBLUP, KinCP and CalPred-style calibration on pool A did not differ for either predictor (RKHS *P* = 1.000; LightGBM *P* = 1.000).

In simulations with known additive genetic values on the real genotypes of loblolly pine, pig and maize (180 analyses; Figure 8), the Gaussian PEV interval is correctly specified and served as the reference. It covered 0.899 under R1 and 0.899 under R2, and KinCP 0.900 and 0.900, whereas CV+ covered 0.884 and SCP 0.877 under R2. Mean worst-quintile coverage under R2 was 0.875 for KinCP and 0.875 for Gauss-PEV. KinCP thus approached the correctly specified model without using its distributional assumptions. The PEV interval was calibrated for both 10 and 1,000 causal loci (R2 conditional error 0.016 and 0.017; File S2). The relatedness covariate was itself calibrated for the genetic values: by quintile of *d*, the realized mean squared error of the genetic-value prediction divided by $\hat\sigma^2_g d$ ranged from 1.00 to 1.02 under R1 and from 0.98 to 1.05 under R2 (1 indicates perfect calibration).

## Robustness and supplementary analyses

Robustness and supplementary analyses are reported in Files S1 and S2 and summarized here. Halving the training set (R3) left the picture of R1 unchanged (conditional error 0.014 for KinCP, 0.024 for CV+ and 0.017 for Gauss-PEV; File S1, Figure S3). Under the cluster-out regime of the original design, with 5 *k*-means clusters in every dataset (R2k5), the conclusions were the same as under R2 (conditional error 0.036 for KinCP, 0.052 for Gauss-PEV, 0.050 for Bayesian GBLUP and 0.079 for CV+), and they did not depend on the number of clusters (*k* = 3: KinCP 0.041, CV+ 0.095; *k* = 10: 0.033 and 0.058). Removing near-duplicate genotypes did not change the results (R2 coverage 0.898 for KinCP and 0.864 for CV+). KinCP was insensitive to its bandwidth (R2 conditional error 0.035 to 0.042 for multipliers 0.25 to 2) and to the size of the mass floor (0.037 and 0.037 for floors of 25 and 100), but the floor itself is needed: with a fixed bandwidth and no floor, KinCP gave infinite intervals for 0.072 of candidates under R2, and the exactly symmetric KinCP-LCP with a fixed bandwidth for 0.070 (File S1, Figure S4). Exploratory variants whose inner folds matched the deployment groups or that used group-conditional (Mondrian) quantiles within quintiles of *d* did not reduce the R2 conditional error (0.041 and 0.040, against 0.038 for KinCP on the same runs; File S2). At nominal levels of 0.95 and 0.80, KinCP's R2 coverage was 0.947 and 0.795. CV+ with genomic-cluster folds was competitive under R2 (conditional error 0.043 against 0.038 for KinCP on the same runs; *P* = 0.178), although it over-covered (coverage 0.922) but conservative under R1 (coverage 0.944), and rescaling each method's intervals by the single factor that gives nominal pooled coverage on the test data, an oracle no real method can use, showed that under R2 the failure of relatedness-blind intervals is mainly one of overall width (File S2).

Building KinCP's 2 calibration pools requires 10 additional model fits per training set; their median cost relative to 1 outer GBLUP fit was 1.8 times, and computing all interval methods from the pools took at most 11 s per fold. One BGLR fit took a median of 1.6 s (maximum 329 s, for maize), about 92 times the cost of the REML fit (timings from R1, in which no BGLR fit was reused). In a controlled benchmark with 3,500 maize training individuals on 1 thread, 1 REML fit took 10.0 s, both pools 7.3 s and the KinCP intervals for 300 candidates 0.07 s (File S1, Figure S5).


# Discussion

Uncertainty statements for genomic predictions are useful only if they are calibrated for the candidates being selected. Across 10 species and 3 predictors, relatedness to the training population was the axis along which prediction intervals lost calibration. Conformal intervals calibrated on random hold-outs were too wide for close relatives and too narrow for weakly related candidates, and when the candidates formed a new genomic group their marginal coverage fell below the nominal level. The model-based intervals, frequentist and Bayesian, adapted their width to relatedness through the prediction error variance and were already well calibrated in most settings. Kinship-aware calibration reduced the remaining conditional error further, consistently but by a small absolute margin, and extended relatedness-adapted intervals to predictors that have no prediction error variance of their own.

## Relatedness as the variable that breaks exchangeability

A conformal guarantee is only as good as the exchangeability between the calibration residuals and the residual of a new individual. In breeding data the main source of non-exchangeability is not an unknown covariate shift but a known and computable quantity. Quantitative-genetic theory has long shown that the reliability of a genomic prediction is governed by the relationship of the candidate to the reference population (Habier *et al.* 2007; Clark *et al.* 2012; Pszczola *et al.* 2012; Wientjes *et al.* 2013), and the GBLUP prediction error variance summarizes this relationship as one number per candidate that is available before phenotyping. It plays the role that genetic distance or context plays for human polygenic scores (Ding *et al.* 2023; Hou *et al.* 2024). In breeding populations, however, the dominant structure is family relatedness, and the training set typically contains full- and half-sibs of some candidates and no relatives of others, so relatedness to the training set varies much more within one deployment than in largely unrelated human cohorts.

The problem goes beyond the known optimism of random cross-validation for accuracy (Werner *et al.* 2020): uncertainty statements calibrated on random hold-outs are miscalibrated in a relatedness-dependent way even when their marginal coverage is nominal. Adopting the relatedness covariate is not enough to correct this. Normalizing the scores by it (NormCP) or fitting a heteroscedastic model to random-fold residuals (CalPred-style with a random pool) still left larger errors than KinCP under leave-one-group-out validation (Table 2). The calibration residuals must also span the relatedness range of the candidates, and genomic-cluster cross-fitting inside the training set achieves this without any phenotypes of the candidates.

## Model-based and conformal intervals

The fully Bayesian GBLUP interval and the frequentist PEV interval were almost indistinguishable in our analyses (Table 2). With several hundred to several thousand training individuals, the posterior distributions of the variance components were concentrated, and integrating over them changed the predictive distribution little; the posterior mean heritability and the REML estimate were closely correlated across units (Results). Both intervals rest on the same Gaussian mixed model and inherit its strengths and weaknesses. Their width follows the prediction error variance, so they were far better calibrated across relatedness than relatedness-blind conformal intervals, and under random cross-validation and in simulations with additive Gaussian traits they were close to nominal. When the genetic covariance of the training set does not describe a new group well, or the trait is not Gaussian, a model-based interval has no mechanism to detect the misfit, and its coverage for that group is whatever the model implies. The Bayesian interval is in this sense not a different answer to the calibration problem but a more complete version of the same model-based answer; its posterior predictive distribution is coherent under the model but, as for any model-based statement, its calibration has to be checked empirically (Sorensen and Gianola 2002; de los Campos *et al.* 2013).

Given that model-based intervals were already good, the advantage of KinCP over them must be stated precisely. KinCP reduced the relatedness-conditional coverage error relative to Gauss-PEV and Bayesian GBLUP in most units and regimes, but the mean reduction in either regime (Results) was smaller than the error that binomial sampling alone produces within quintiles of *d*. This single-pass reference is only a guide, because the pooled R1 and R2 errors combine several repeats or seeds. For GBLUP users who validate the PEV interval under the deployment they care about, the PEV interval may therefore be adequate. KinCP is more useful in 3 situations: when the base predictor is not a linear mixed model, as with RKHS regression or gradient boosting, for which no PEV interval exists; when the distribution of the prediction errors departs from the Gaussian model; and when the intervals must be valid without relying on a model that may be misspecified for the candidates. Because KinCP uses the PEV of GBLUP to define relatedness and to scale its scores, it builds on rather than replaces the model-based approach; it uses the model only to order and scale the candidates and lets the empirical residuals determine the quantiles.

## Same relatedness, different error distributions

KinCP assumes that, after normalization by the PEV-implied standard deviation, the distribution of the prediction errors depends on a candidate only through *d*. This assumption is not exactly true. Two candidates with the same *d* can differ in the linkage disequilibrium between markers and causal loci, in the genetic architecture of the trait within their group, in allele frequencies, and in systematic prediction bias, for example when a held-out group has a different mean that the model cannot predict from its relatives. All of these act as unobserved covariates. The leave-one-group-out analysis quantifies their effect. Held-out groups differed substantially in their mean residual, a direct measure of group-level bias, and coverage varied between groups even within the same tertile of *d* (Results; File S1, Figure S2). Groups with larger bias had lower coverage under every method. The guarantee that KinCP approximates is therefore conditional on relatedness, averaged over the groups that candidates come from, and not conditional on the group. A candidate group that is systematically mispredicted will be under-covered by KinCP, by the PEV interval and by the Bayesian interval alike, because none of them observes the bias before the group is phenotyped.

Two consequences follow. First, the conditional error that remained under leave-one-group-out validation is not a failure of the localization that a finer kernel could fix. On average over units KinCP was close to nominal in every quintile of *d*, but within a unit the worst-covered quintile was below nominal, and exploratory variants that matched the inner folds to the deployment groups or used group-conditional (Mondrian) quantiles within quintiles of *d* did not reduce the conditional error (Results; File S2). Second, a practical response is to add covariates that predict such differences. The weighted and localized conformal frameworks accommodate several covariates, and conditional guarantees over richer function classes (Gibbs *et al.* 2025) could include group membership, ancestry proportions or principal components alongside *d*. Group-conditional calibration across ancestry groups, as used for polygenic scores (Sun *et al.* 2021; Kodji *et al.* 2026), is the special case in which the groups are known in advance. In simulations with known genetic values, where the additive Gaussian model holds by construction, the PEV interval was calibrated for both 10 and 1,000 causal loci (Results), which suggests that differences in genetic architecture alone matter less than systematic group effects that the model does not represent.

## Calibration of the localized quantile

Guan (2023) showed that a localized conformal quantile at the nominal level does not guarantee coverage, because the kernel centered on the candidate weights the candidate and the pool members asymmetrically, and derived the calibrated level that restores marginal coverage under exchangeability. We implemented this calibration (KinCP-LCP, Equation 8). In our data the calibrated level was close to the nominal level (Results), and KinCP and KinCP-LCP gave nearly identical intervals and calibration (Table 2). Two features of KinCP explain why the correction was small: the pool is large (twice the size of the training set) and the mass floor guarantees an effective sample size of at least 50 for every localizer, so the asymmetry that the calibration corrects is small. Without the mass floor, the exactly symmetric version of KinCP-LCP with a fixed bandwidth produced infinite intervals for a substantial share of candidates under leave-one-group-out validation (Results), because candidates at the edge of the pool's range of *d* have little local calibration mass. The calibrated level secures marginal coverage only under exchangeability; under deployment shift the relevant property is the relatedness-conditional invariance discussed above, which no choice of level can secure. Because the cross-fitted pool is not exactly exchangeable with the candidates, even KinCP-LCP has only an approximate marginal guarantee. We report both versions and recommend KinCP-LCP when the closest available approximation to the guarantee of Guan (2023) is wanted.

## What the conformal construction adds

Given the relatedness-diverse pool, KinCP and a parametric heteroscedastic Gaussian calibration fitted to the same pool (CalPred-style, pool A) performed similarly, and under leave-one-group-out validation CV+ with genomic-cluster folds was also competitive. The particular conformal construction therefore does not by itself give a large advantage over related approaches. What made the difference was the calibration design, a pool of residuals that spans the relatedness range of the candidates, together with the PEV-based relatedness covariate. A parametric calibration on pool A requires a Gaussian error model and a log-linear variance function; CV+ with genomic-cluster folds requires the deployment regime to be known in advance and was conservative for close relatives under random cross-validation. KinCP needs neither assumption and was calibrated in both regimes without being told which regime applied. These are modest practical advantages, and we regard pool A and the PEV covariate as the main methodological recommendation and KinCP as a convenient, assumption-light way to use them. The calibrated methods improved the interval score little over the better relatedness-blind intervals, because narrower intervals that miss more often can score similarly; when an interval is meant as a statement of risk that holds for the candidates at hand, coverage across relatedness is the relevant criterion.

## Genotype-by-environment interaction

In plant breeding a large part of the phenotypic variance of a line can be due to genotype-by-environment (G×E) interaction, and the error of predicting a line's phenotype in a new environment includes this interaction (Burgueño *et al.* 2012; Jarquín *et al.* 2014). Our analyses concerned single-trait prediction of an across-environment phenotype: most EasyGeSe phenotypes are best linear unbiased estimates of line means over the environments in which the lines were tested, and the intervals cover these means. G×E variance averaged over the tested environments is thus part of the residual that KinCP calibrates on, but the intervals make no statement about performance in a new or untested environment.

Multi-environment genomic prediction distinguishes the prediction of tested lines in untested environments, of untested lines in tested environments and of untested lines in untested environments (Burgueño *et al.* 2012; Jarquín *et al.* 2014). Each of these deployment scenarios moves the candidates away from the training data along an environmental as well as a genetic axis, and the uncertainty of the prediction grows accordingly. The calibration design studied here extends naturally to them. The relatedness covariate can be computed from a multi-environment GBLUP model, for example with a genomic relationship matrix combined with an environmental covariance matrix (Jarquín *et al.* 2014) or with marker × environment interaction effects (Lopez-Cruz *et al.* 2015), so that *d* reflects both genomic relatedness and environmental similarity to the training data. The calibration pool can be built by cross-fitting with folds that hold out environments as well as genomic groups, so that it contains residuals of predictions into new environments. Localization can also use both the genetic and the environmental distance of a candidate. Testing these extensions requires multi-environment data with environment-level records, which the benchmark used here does not provide. In animal breeding G×E is usually smaller but is relevant for populations evaluated across production systems or countries, and the same considerations apply.

## Practical recommendations

We make 3 recommendations. First, the calibration of prediction intervals should be reported conditionally on relatedness and not only as marginal coverage, because random cross-validation can show nominal marginal coverage while misstating the uncertainty of distant candidates. Second, the validation design should match the intended deployment: when candidates may come from new families or sub-populations, intervals should be validated by leave-one-group-out validation with groups that represent these units, defined by a stated criterion as in this study, and calibration residuals should be generated by cross-fitting with both random and genomic-group folds. Third, the GBLUP prediction error variance is a useful relatedness covariate even when the point predictor is a kernel or tree model; with GBLUP, the classical PEV interval or its Bayesian counterpart is a reasonable default once it has been checked under a deployment-matched design, and KinCP provides a distribution-free alternative when that check fails or when another predictor is used. Such interval validation complements the linear regression (LR) method (Legarra and Reverter 2018), which validates the population-level accuracy and dispersion of predictions, whereas our endpoints assess individual-level calibration conditional on relatedness. Prediction intervals qualify rankings; they do not replace them, and in an exploratory analysis ranking candidates by lower interval bounds did not increase the mean phenotype of the selected candidates (File S2).

## Limitations

Coverage was assessed for observed phenotypes, the quantity that breeders observe, and not for true breeding values, which are unknown in real data; the simulation reports calibration for known genetic values only as a diagnostic. KinCP's coverage under deployment shift is approximate, as discussed above, and under leave-one-group-out validation the worst-covered quintile of a unit remained below nominal. The deployment groups are proxies for new families or sub-populations; except for the eastern oyster families they were defined from genomic clusters, several datasets yielded few groups, and in 5 datasets the silhouette criterion did not identify a clearly preferred number of groups, so coverage under R2 is itself estimated with sizable error. Temporal deployment across breeding cycles, which also involves G×E and selection effects, could not be studied because the public datasets lack cycle information. Some EasyGeSe phenotypes are adjusted means estimated with all lines and environments, so test and training phenotypes may share adjusted environmental effects; this applies equally to all methods. Traits from the same species share genotypes, so the 24 units are not fully independent, although the pattern was consistent across species (Figure 5). LightGBM was not run on maize, the RKHS and LightGBM analyses used fewer seeds than GBLUP, and Bayesian GBLUP was fitted in fewer seeds for the 3 largest datasets, all for compute reasons. All computations used dense relationship matrices; for national evaluations with hundreds of thousands of genotyped animals the PEV would need the approximations used in large-scale evaluation (Misztal *et al.* 2013), and the calibration pools would need to be built on subsamples. Finally, only single-trait, one-step prediction intervals were evaluated; multi-trait, multi-environment and selection-conditional guarantees (Jin and Candès 2023) are natural extensions.

## Conclusions

Relatedness to the training population is the variable along which genomic prediction intervals lose calibration. Model-based intervals from GBLUP, whether frequentist or fully Bayesian, already adapt to relatedness through the prediction error variance and were close to calibrated in most settings, whereas relatedness-blind conformal intervals were not. Kinship-aware conformal prediction uses the prediction error variance as a relatedness covariate and calibrates it on residuals from random and genomic-cluster cross-fitting. Its advantage over the model-based intervals was consistent but small; its main benefits are that it does not depend on the Gaussian mixed model for its quantiles and that it gives relatedness-adapted intervals for any predictor. The calibration design, a pool of residuals that spans the relatedness of the candidates, matters more than the choice between conformal and parametric calibration, and validation under a deployment-matched design matters most of all.


# Data availability

All genotype and phenotype data are publicly available from EasyGeSe (Quesada-Traver *et al.* 2025; Zenodo record 15348871, https://zenodo.org/records/15348871, CC-BY 4.0). The complete code (Python package, BGLR interface in R, experiment runner, analysis scripts, tests and configuration), the per-job results and the scripts that regenerate every table, figure and number in this article are provided as File S3 and will be deposited on Zenodo with a DOI on acceptance. File S1 contains supplementary methods and figures, the pre-specified study design and the log of deviations from it. File S2 contains the supplementary tables, including per-unit results for every method, base predictor and regime, and the deployment groups of every dataset.

# Acknowledgments

We thank the data generators and the EasyGeSe curators for making the benchmark data openly available, and 2 anonymous reviewers and the Associate Editor for comments that substantially improved the manuscript. The use of a large language model for code and editing is described in Materials and methods.

# Funding

This research received no specific grant from any funding agency.

# Conflicts of interest

The authors declare no conflicts of interest.


# Literature cited

::: {custom-style="Bibliography"}
Ahlinder J, Waldmann P. 2026. Uncertainty-aware breeding decisions: MCMC-based optimum contribution selection increases breeding decision robustness. GENETICS. 234(2):iyag205. doi:10.1093/genetics/iyag205

Angelopoulos AN, Bates S. 2023. Conformal Prediction: A Gentle Introduction. Foundations and Trends® in Machine Learning. 16(4):494–591. doi:10.1561/2200000101

Barber RF, Candès EJ, Ramdas A, Tibshirani RJ. 2021. Predictive inference with the jackknife+. The Annals of Statistics. 49(1):486–507. doi:10.1214/20-aos1965

Barber RF, Candès EJ, Ramdas A, Tibshirani RJ. 2023. Conformal prediction beyond exchangeability. The Annals of Statistics. 51(2):816–845. doi:10.1214/23-aos2276

Bhattacharyya A, Barber RF. 2026. Group-weighted conformal prediction. Electronic Journal of Statistics. 20(1):1171–1199. doi:10.1214/26-ejs2506

Burgueño J, de los Campos G, Weigel K, Crossa J. 2012. Genomic prediction of breeding values when modeling genotype × environment interaction using pedigree and dense molecular markers. Crop Science. 52(2):707–719. doi:10.2135/cropsci2011.06.0299

Clark SA, Hickey JM, Daetwyler HD, van der Werf JH. 2012. The importance of information on relatives for the prediction of genomic breeding values and the implications for the makeup of reference data sets in livestock breeding schemes. Genetics Selection Evolution. 44(1):4. doi:10.1186/1297-9686-44-4

Crossa J, Pérez-Rodríguez P, Cuevas J, Montesinos-López O, Jarquín D, de los Campos G, Burgueño J, González-Camacho JM, Pérez-Elizalde S, Beyene Y, et al. 2017. Genomic Selection in Plant Breeding: Methods, Models, and Perspectives. Trends in Plant Science. 22(11):961–975. doi:10.1016/j.tplants.2017.08.011

de los Campos G, Gianola D, Rosa GJM, Weigel KA, Crossa J. 2010. Semi-parametric genomic-enabled prediction of genetic values using reproducing kernel Hilbert spaces methods. Genetics Research. 92(4):295–308. doi:10.1017/s0016672310000285

de los Campos G, Hickey JM, Pong-Wong R, Daetwyler HD, Calus MPL. 2013. Whole-genome regression and prediction methods applied to plant and animal breeding. GENETICS. 193(2):327–345. doi:10.1534/genetics.112.143313

Ding Y, Hou K, Xu Z, Pimplaskar A, Petter E, Boulier K, Privé F, Vilhjálmsson BJ, Olde Loohuis LM, Pasaniuc B. 2023. Polygenic scoring accuracy varies across the genetic ancestry continuum. Nature. 618(7966):774–781. doi:10.1038/s41586-023-06079-4

Dunn R, Wasserman L, Ramdas A. 2023. Distribution-Free Prediction Sets for Two-Layer Hierarchical Models. Journal of the American Statistical Association. 118(544):2491–2502. doi:10.1080/01621459.2022.2060112

Efron B. 1979. Bootstrap Methods: Another Look at the Jackknife. The Annals of Statistics. 7(1):1–26. doi:10.1214/aos/1176344552

Gianola D, van Kaam JBCHM. 2008. Reproducing Kernel Hilbert Spaces Regression Methods for Genomic Assisted Prediction of Quantitative Traits. GENETICS. 178(4):2289–2303. doi:10.1534/genetics.107.084285

Gibbs I, Cherian JJ, Candès EJ. 2025. Conformal prediction with conditional guarantees. Journal of the Royal Statistical Society Series B: Statistical Methodology. 87(4):1100–1126. doi:10.1093/jrsssb/qkaf008

Gneiting T, Raftery AE. 2007. Strictly Proper Scoring Rules, Prediction, and Estimation. Journal of the American Statistical Association. 102(477):359–378. doi:10.1198/016214506000001437

Gogna A, Schulthess AW, Röder MS, Ganal MW, Reif JC. 2022. Gabi wheat a panel of European elite lines as central stock for wheat genetic research. Scientific Data. 9(1):538. doi:10.1038/s41597-022-01651-5

Guan L. 2023. Localized conformal prediction: a generalized inference framework for conformal prediction. Biometrika. 110(1):33–50. doi:10.1093/biomet/asac040

Habier D, Fernando RL, Dekkers JCM. 2007. The Impact of Genetic Relationship Information on Genome-Assisted Breeding Values. GENETICS. 177(4):2389–2397. doi:10.1534/genetics.107.081190

Haile TA, Heidecker T, Wright D, Neupane S, Ramsay L, Vandenberg A, Bett KE. 2020. Genomic selection for lentil breeding: Empirical evidence. The Plant Genome. 13(1):e20002. doi:10.1002/tpg2.20002

Henderson CR. 1975. Best Linear Unbiased Estimation and Prediction under a Selection Model. Biometrics. 31(2):423–447. doi:10.2307/2529430

Holm S. 1979. A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics. 6(2):65–70. https://www.jstor.org/stable/4615733

Hou K, Xu Z, Ding Y, Mandla R, Shi Z, Boulier K, Harpak A, Pasaniuc B. 2024. Calibrated prediction intervals for polygenic scores across diverse contexts. Nature Genetics. 56(7):1386–1396. doi:10.1038/s41588-024-01792-w

Jarquín D, Crossa J, Lacaze X, Du Cheyron P, Daucourt J, Lorgeou J, Piraux F, Guerreiro L, Pérez P, Calus M, et al. 2014. A reaction norm model for genomic selection using high-dimensional genomic and environmental data. Theoretical and Applied Genetics. 127(3):595–607. doi:10.1007/s00122-013-2243-1

Jin Y, Candès EJ. 2023. Selection by prediction with conformal p-values. Journal of Machine Learning Research. 24. https://arxiv.org/abs/2210.01408

Kaler AS, Dhanapal AP, Ray JD, King CA, Fritschi FB, Purcell LC. 2017. Genome‐Wide Association Mapping of Carbon Isotope and Oxygen Isotope Ratios in Diverse Soybean Genotypes. Crop Science. 57(6):3085–3100. doi:10.2135/cropsci2017.03.0160

Kang HM, Zaitlen NA, Wade CM, Kirby A, Heckerman D, Daly MJ, Eskin E. 2008. Efficient Control of Population Structure in Model Organism Association Mapping. GENETICS. 178(3):1709–1723. doi:10.1534/genetics.107.080101

Ke G, Meng Q, Finley T, Wang T, Chen W, Ma W, Ye Q, Liu TY. 2017. LightGBM: a highly efficient gradient boosting decision tree. Advances in Neural Information Processing Systems. 30. https://papers.nips.cc/paper_files/paper/2017/hash/6449f44a102fde848669bdd9eb6b76fa-Abstract.html

Kerby DS. 2014. The Simple Difference Formula: An Approach to Teaching Nonparametric Correlation. Comprehensive Psychology. 3:11.IT.3.1. doi:10.2466/11.it.3.1

Kodji E, Attaoua R, Haloui M, Hishmih C, Seitz M, Woodward M, Hussin JG, Hamet P, Tremblay J. 2026. Improving the reliability of polygenic risk score-based prediction for cardiovascular and renal complications across ancestries in type 2 diabetes using Mondrian Cross-Conformal Prediction. PLOS Computational Biology. 22(8):e1014670. doi:10.1371/journal.pcbi.1014670

Kumar P. 2026. Calibrated genomic selection [data paper and code]. Zenodo. doi:10.5281/zenodo.22962591

Legarra A, Reverter A. 2018. Semi-parametric estimates of population accuracy and bias of predictions of breeding values and future phenotypes using the LR method. Genetics Selection Evolution. 50(1):53. doi:10.1186/s12711-018-0426-6

Lei J, G’Sell M, Rinaldo A, Tibshirani RJ, Wasserman L. 2018. Distribution-Free Predictive Inference for Regression. Journal of the American Statistical Association. 113(523):1094–1111. doi:10.1080/01621459.2017.1307116

Lopez-Cruz M, Crossa J, Bonnett D, Dreisigacker S, Poland J, Jannink J-L, Singh RP, Autrique E, de los Campos G. 2015. Increased prediction accuracy in wheat breeding trials using a marker × environment interaction genomic model. G3: Genes, Genomes, Genetics. 5(4):569–582. doi:10.1534/g3.114.016097

Meuwissen THE, Hayes BJ, Goddard ME. 2001. Prediction of Total Genetic Value Using Genome-Wide Dense Marker Maps. GENETICS. 157(4):1819–1829. doi:10.1093/genetics/157.4.1819

Misztal I, Tsuruta S, Aguilar I, Legarra A, VanRaden P, Lawlor T. 2013. Methods to approximate reliabilities in single-step genomic evaluation. Journal of Dairy Science. 96(1):647–654. doi:10.3168/jds.2012-5656

Papadopoulos H, Proedrou K, Vovk V, Gammerman A. 2002. Inductive Confidence Machines for Regression. Lecture Notes in Computer Science. 2430:345–356. doi:10.1007/3-540-36755-1_29

Pérez P, de los Campos G. 2014. Genome-wide regression and prediction with the BGLR statistical package. GENETICS. 198(2):483–495. doi:10.1534/genetics.114.164442

Pszczola M, Strabel T, Mulder H, Calus M. 2012. Reliability of direct genomic values for animals with different relationships within and to the reference population. Journal of Dairy Science. 95(1):389–400. doi:10.3168/jds.2011-4338

Quesada-Traver C, Ariza-Suarez D, Studer B, Yates S. 2025. EasyGeSe – a resource for benchmarking genomic prediction methods. BMC Genomics. 26(1):953. doi:10.1186/s12864-025-12129-0

Resende MFR, Muñoz P, Resende MDV, Garrick DJ, Fernando RL, Davis JM, Jokela EJ, Martin TA, Peter GF, Kirst M. 2012. Accuracy of Genomic Selection Methods in a Standard Data Set of Loblolly Pine (Pinus taeda L.). GENETICS. 190(4):1503–1510. doi:10.1534/genetics.111.137026

Rousseeuw PJ. 1987. Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. Journal of Computational and Applied Mathematics. 20:53–65. doi:10.1016/0377-0427(87)90125-7

Sorensen D, Gianola D. 2002. Likelihood, Bayesian, and MCMC methods in quantitative genetics. Springer, New York. doi:10.1007/b98952

Sun J, Wang Y, Folkersen L, Borné Y, Amlien I, Buil A, Orho-Melander M, Børglum AD, Hougaard DM, Lotta LA, et al. 2021. Translating polygenic risk scores for clinical use by estimating the confidence bounds of risk prediction. Nature Communications. 12(1):5276. doi:10.1038/s41467-021-25014-7

Tibshirani RJ, Barber RF, Candès EJ, Ramdas A. 2019. Conformal prediction under covariate shift. Advances in Neural Information Processing Systems. 32. https://papers.nips.cc/paper_files/paper/2019/hash/8fb21ee7a2207526da55a679f0332de2-Abstract.html

VanRaden P. 2008. Efficient Methods to Compute Genomic Predictions. Journal of Dairy Science. 91(11):4414–4423. doi:10.3168/jds.2007-0980

Vovk V. 2013. Conditional validity of inductive conformal predictors. Machine Learning. 92(2-3):349–376. doi:10.1007/s10994-013-5355-6

Vovk V, Gammerman A, Shafer G. 2022. Algorithmic Learning in a Random World. Springer, Cham (2nd edition). doi:10.1007/978-3-031-06649-8

Washburn JD, Varela JI, Xavier A, Chen Q, Ertl D, Gage JL, Holland JB, Lima DC, Romay MC, Lopez-Cruz M, et al. 2025. Global genotype by environment prediction competition reveals that diverse modeling strategies can deliver satisfactory maize yield estimates. GENETICS. 229(2):iyae195. doi:10.1093/genetics/iyae195

Werner CR, Gaynor RC, Gorjanc G, Hickey JM, Kox T, Abbadi A, Leckband G, Snowdon RJ, Stahl A. 2020. How Population Structure Impacts Genomic Selection Accuracy in Cross-Validation: Implications for Practical Breeding. Frontiers in Plant Science. 11:592977. doi:10.3389/fpls.2020.592977

Wientjes YCJ, Veerkamp RF, Calus MPL. 2013. The Effect of Linkage Disequilibrium and Family Relationships on the Reliability of Genomic Prediction. GENETICS. 193(2):621–631. doi:10.1534/genetics.112.146290

Wilcoxon F. 1945. Individual Comparisons by Ranking Methods. Biometrics Bulletin. 1(6):80–83. doi:10.2307/3001968

Xu C, Ganesh SK, Zhou X. 2025. Statistical construction of calibrated prediction intervals for polygenic score-based phenotype prediction. Nature Genetics. 57(11):2891–2900. doi:10.1038/s41588-025-02360-6

Zhao K, Tung CW, Eizenga GC, Wright MH, Ali ML, Price AH, Norton GJ, Islam MR, Reynolds A, Mezey J, et al. 2011. Genome-wide association mapping reveals a rich genetic architecture of complex traits in Oryza sativa. Nature Communications. 2(1):467. doi:10.1038/ncomms1467
:::

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

# Tables

::: {custom-style="TableCaption"}
**Table 1** Datasets, traits and deployment groups. Near-duplicate pairs are distinct individuals with standardized genomic relationship above 0.95. Groups: number of genomic groups *k* chosen for the dataset (eastern oyster: the 4 F2 families; other datasets: *k*-means on 10 genomic principal components with *k* maximizing the mean silhouette width), and in brackets the number of groups large enough to be held out (at least max(20, 0.02*n*) individuals; smaller groups always remain in the training set). G within and G between are the mean genomic relationships of held-out individuals with members of their own group and of the other groups; Max. rel. outside is the mean, over held-out individuals, of the largest standardized relationship to any training individual.
:::

| Species | Traits | n | Markers | Near-duplicate pairs | Groups k (held out) | Held-out group sizes | G within | G between | Max. rel. outside |
|---|---|---|---|---|---|---|---|---|---|
| Barley (*Hordeum vulgare*) | BaMMV, BaYMV | 1438 | 176,064 | 2600 | 9 (9) | 228/355/91/125/139/101/180/160/59 | 1.029 | -0.144 | 0.528 |
| Common bean (*Phaseolus vulgaris*) | DF, DPM, PHI | 444 | 16,707 | 0 | 7 (7) | 79/47/49/183/38/21/27 | 0.199 | -0.028 | 0.298 |
| Eastern oyster (*Crassostrea virginica*) | mm | 372 | 20,745 | 2 | 4 (4) | 122/63/94/93 | 0.587 | -0.198 | 0.155 |
| Lentil (*Lens culinaris*) | DTF, VEG, DTM | 324 | 23,590 | 37 | 10 (8) | 39/36/38/23/28/50/61/23 | 0.893 | -0.113 | 0.438 |
| Loblolly pine (*Pinus taeda*) | rootnum, rootnumbin, c5c6 | 926 | 4,782 | 0 | 10 (7) | 149/186/154/72/167/106/75 | 0.161 | -0.024 | 0.281 |
| Maize (*Zea mays*) | Yield_Mg_ha, Grain_Moisture, Plant_Height_cm | 4421 | 201,896 | 116 | 10 (10) | 612/302/694/576/238/705/524/387/207/176 | 0.448 | -0.048 | 0.510 |
| Pig (*Sus scrofa*) | PFAI | 1709 | 39,308 | 4 | 4 (4) | 839/130/239/501 | 0.115 | -0.031 | 0.165 |
| Rice (*Oryza sativa*) | Plant_height, Culm_habit, Flag_leaf_length | 352 | 27,232 | 2 | 3 (3) | 215/54/83 | 0.974 | -0.404 | 0.264 |
| Soybean (*Glycine max*) | C13, Wilt | 346 | 20,526 | 192 | 10 (6) | 58/32/35/38/109/22 | 0.367 | -0.060 | 0.230 |
| Wheat (*Triticum aestivum*) | EW, GH, GPE | 371 | 12,546 | 6 | 10 (6) | 76/57/32/69/43/24 | 0.059 | -0.011 | 0.293 |

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

::: {custom-style="TableCaption"}
**Table 2** Calibration of 90% prediction intervals with the GBLUP base predictor. Values are mean ± SD over the 24 dataset × trait units. Cond. error, the primary endpoint, is the mean over quintiles of *d* of the absolute difference between coverage and 0.90. Worst-quintile cov. is the lowest quintile coverage. Width is in phenotypic SD units; lower interval scores are better. R1, random cross-validation; R2, leave-one-group-out validation. Results for further variants and regimes are given in File S2.
:::

| Regime | Method | Coverage | Cond. error | Worst-quintile cov. | Width (SD units) | Interval score |
|---|---|---|---|---|---|---|
| R1 | Gauss-PEV | 0.905 ± 0.010 | 0.020 ± 0.008 | 0.876 ± 0.016 | 2.397 ± 0.565 | 3.183 ± 0.746 |
| R1 | Bayesian GBLUP | 0.911 ± 0.010 | 0.022 ± 0.008 | 0.882 ± 0.016 | 2.444 ± 0.550 | 3.174 ± 0.754 |
| R1 | Gauss-homosc | 0.907 ± 0.011 | 0.027 ± 0.012 | 0.867 ± 0.024 | 2.449 ± 0.576 | 3.210 ± 0.751 |
| R1 | SCP | 0.903 ± 0.009 | 0.025 ± 0.011 | 0.863 ± 0.025 | 2.481 ± 0.593 | 3.278 ± 0.774 |
| R1 | NormCP | 0.903 ± 0.009 | 0.019 ± 0.007 | 0.873 ± 0.016 | 2.455 ± 0.587 | 3.253 ± 0.771 |
| R1 | CV+ | 0.910 ± 0.006 | 0.025 ± 0.011 | 0.870 ± 0.018 | 2.446 ± 0.553 | 3.197 ± 0.764 |
| R1 | OOF-quantile | 0.904 ± 0.004 | 0.025 ± 0.011 | 0.864 ± 0.018 | 2.409 ± 0.555 | 3.207 ± 0.747 |
| R1 | CalPred-style, random pool | 0.902 ± 0.012 | 0.020 ± 0.008 | 0.874 ± 0.015 | 2.376 ± 0.557 | 3.190 ± 0.743 |
| R1 | CalPred-style, pool A | 0.904 ± 0.017 | 0.022 ± 0.009 | 0.873 ± 0.019 | 2.418 ± 0.546 | 3.205 ± 0.733 |
| R1 | KinCP | 0.906 ± 0.009 | 0.017 ± 0.007 | 0.880 ± 0.016 | 2.410 ± 0.539 | 3.197 ± 0.739 |
| R1 | KinCP-LCP (calibrated level) | 0.903 ± 0.010 | 0.017 ± 0.007 | 0.877 ± 0.016 | 2.386 ± 0.531 | 3.196 ± 0.739 |
| R2 | Gauss-PEV | 0.892 ± 0.047 | 0.049 ± 0.025 | 0.824 ± 0.089 | 2.739 ± 0.666 | 3.722 ± 0.657 |
| R2 | Bayesian GBLUP | 0.896 ± 0.046 | 0.049 ± 0.025 | 0.828 ± 0.091 | 2.768 ± 0.661 | 3.718 ± 0.657 |
| R2 | Gauss-homosc | 0.852 ± 0.059 | 0.066 ± 0.044 | 0.761 ± 0.118 | 2.448 ± 0.587 | 3.794 ± 0.637 |
| R2 | SCP | 0.851 ± 0.059 | 0.064 ± 0.046 | 0.770 ± 0.117 | 2.528 ± 0.635 | 3.909 ± 0.665 |
| R2 | NormCP | 0.890 ± 0.049 | 0.049 ± 0.027 | 0.829 ± 0.091 | 2.865 ± 0.793 | 3.867 ± 0.727 |
| R2 | CV+ | 0.858 ± 0.053 | 0.061 ± 0.040 | 0.771 ± 0.110 | 2.463 ± 0.560 | 3.769 ± 0.642 |
| R2 | OOF-quantile | 0.849 ± 0.055 | 0.066 ± 0.043 | 0.761 ± 0.114 | 2.420 ± 0.564 | 3.798 ± 0.650 |
| R2 | CalPred-style, random pool | 0.874 ± 0.058 | 0.057 ± 0.038 | 0.797 ± 0.105 | 2.673 ± 0.669 | 3.847 ± 0.939 |
| R2 | CalPred-style, pool A | 0.899 ± 0.027 | 0.037 ± 0.015 | 0.839 ± 0.044 | 2.765 ± 0.513 | 3.659 ± 0.671 |
| R2 | KinCP | 0.897 ± 0.027 | 0.037 ± 0.014 | 0.836 ± 0.047 | 2.750 ± 0.541 | 3.683 ± 0.673 |
| R2 | KinCP-LCP (calibrated level) | 0.895 ± 0.027 | 0.037 ± 0.014 | 0.834 ± 0.046 | 2.730 ± 0.540 | 3.681 ± 0.673 |

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

::: {custom-style="TableCaption"}
**Table 3** Paired comparison of the relatedness-conditional coverage error (CE) of KinCP with each alternative (GBLUP base predictor). Median difference is alternative minus KinCP (positive values favor KinCP), with a 95% bootstrap confidence interval. KinCP better gives the number of units in which KinCP had the lower error. *P* values are from two-sided Wilcoxon signed-rank tests, Holm-adjusted over the 9 alternatives in both regimes (18 tests).
:::

| Regime | Alternative | Median CE, alternative | Median CE, KinCP | Median difference (95% CI) | KinCP better (units) | Holm P |
|---|---|---|---|---|---|---|
| R1 | Gauss-PEV | 0.019 | 0.016 | 0.001 (-0.001 to 0.005) | 15/24 | 0.263 |
| R1 | Bayesian GBLUP | 0.020 | 0.016 | 0.002 (0.000 to 0.006) | 15/24 | 0.063 |
| R1 | Gauss-homosc | 0.026 | 0.016 | 0.006 (0.003 to 0.013) | 19/24 | 0.005 |
| R1 | SCP | 0.022 | 0.016 | 0.004 (0.000 to 0.009) | 17/24 | 0.047 |
| R1 | NormCP | 0.018 | 0.016 | 0.000 (-0.000 to 0.004) | 12/24 | 0.830 |
| R1 | CV+ | 0.026 | 0.016 | 0.005 (0.003 to 0.010) | 20/24 | 0.003 |
| R1 | CalPred-style, random pool | 0.017 | 0.016 | 0.003 (-0.000 to 0.006) | 15/24 | 0.220 |
| R1 | CalPred-style, pool A | 0.021 | 0.016 | 0.004 (0.001 to 0.010) | 17/24 | 0.071 |
| R1 | KinCP-LCP (calibrated level) | 0.015 | 0.016 | -0.000 (-0.001 to 0.000) | 6/24 | 0.330 |
| R2 | Gauss-PEV | 0.047 | 0.035 | 0.006 (0.000 to 0.021) | 16/24 | 0.082 |
| R2 | Bayesian GBLUP | 0.047 | 0.035 | 0.008 (0.001 to 0.017) | 18/24 | 0.018 |
| R2 | Gauss-homosc | 0.048 | 0.035 | 0.012 (0.002 to 0.060) | 18/24 | 0.063 |
| R2 | SCP | 0.045 | 0.035 | 0.009 (0.000 to 0.047) | 17/24 | 0.104 |
| R2 | NormCP | 0.042 | 0.035 | 0.007 (-0.001 to 0.020) | 16/24 | 0.131 |
| R2 | CV+ | 0.046 | 0.035 | 0.010 (0.001 to 0.029) | 17/24 | 0.082 |
| R2 | CalPred-style, random pool | 0.050 | 0.035 | 0.005 (-0.000 to 0.028) | 17/24 | 0.220 |
| R2 | CalPred-style, pool A | 0.039 | 0.035 | -0.002 (-0.004 to 0.005) | 11/24 | 0.855 |
| R2 | KinCP-LCP (calibrated level) | 0.036 | 0.035 | 0.000 (0.000 to 0.001) | 13/24 | 0.830 |

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

# Figures and legends

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig1_KinCP_schematic.png){width=6.5in}

**Figure 1** Kinship-aware conformal prediction (KinCP). (A) Random and genomic-cluster cross-fitting inside the training set produce a pool of out-of-fold residuals, each with its relatedness covariate *d* (the GBLUP prediction error variance in units of the genetic variance, Equation 2), computed relative to the inner training subset. (B) Residuals are divided by the predictive standard deviation implied by *d* (Equation 3). (C) For each candidate, the conformal quantile is computed with Gaussian kernel weights in log *d* (Equations 6 and 7); the candidate's own unit weight is placed at +∞.

*Alt text:* Flow diagram. Genotypes and training phenotypes feed an outer model fit. Two cross-fitting schemes, random and genomic-cluster folds, produce residuals and relatedness values, which are normalized and kernel-weighted to give an interval for each candidate.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig2_validation_workflow.png){width=6.5in}

**Figure 2** Validation workflow. Each dataset × trait unit is analyzed under random 5-fold cross-validation (R1, 5 repeats) and under leave-one-group-out validation (R2), in which each genomic group, defined for the dataset by the rule in the Methods, is predicted in turn from the remaining groups. Within each outer training set, the base predictor and the GBLUP model that supplies *d* and the variance components are fitted once; the calibration pools of KinCP and of the comparison methods are built by cross-fitting inside the outer training set only; intervals are then computed for the held-out candidates and scored on their observed phenotypes.

*Alt text:* Flow chart from the genotype and phenotype data through the 2 outer validation regimes, the fits inside each outer training set, the interval methods and the evaluation metrics.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig3_data_relatedness.png){width=6.5in}

**Figure 3** Datasets and relatedness of test candidates. (a) Number of genotyped individuals and polymorphic markers in each dataset. (b) Distribution of the relatedness covariate *d* (log10 scale) for test candidates under random cross-validation (R1) and leave-one-group-out validation (R2), for the first selected trait of each dataset. Boxes show the interquartile range and whiskers 1.5 times the interquartile range. Larger *d* means weaker relatedness to the training set.

*Alt text:* Left: horizontal bars of sample sizes for 10 species, from about 320 to 4,400 individuals. Right: paired box plots per species; candidates in held-out groups have systematically larger d than candidates in random cross-validation.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig4_conditional_coverage.png){width=6.5in}

**Figure 4** Coverage of 90% prediction intervals by quintile of relatedness to the training set (GBLUP base predictor) under (a) random cross-validation (R1) and (b) leave-one-group-out validation (R2). Points are means over 24 dataset × trait units with 95% bootstrap confidence intervals. Q1 contains the candidates most closely related to the training set and Q5 the least related. The dashed line marks the nominal 0.90.

*Alt text:* Two panels of line plots, one for random cross-validation and one for leave-one-group-out validation, showing coverage across 5 relatedness quintiles for 6 interval methods. Relatedness-blind conformal intervals decline from the closest to the most distant quintile; the PEV-based, Bayesian and kinship-aware intervals stay closer to 0.90.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig5_unit_coverage.png){width=6.5in}

**Figure 5** Marginal coverage of 90% intervals for every dataset × trait unit under (a) random cross-validation (R1) and (b) leave-one-group-out validation (R2), GBLUP base predictor.

*Alt text:* Dot plot with one row per species and trait and one column per regime, showing the coverage of each interval method around the nominal 0.90.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig6_ablation.png){width=6.5in}

**Figure 6** Ablation of KinCP (GBLUP base predictor). A, relatedness-diverse calibration pool; B, PEV-normalized scores; C, localization in log *d*. Panels show (a) random cross-validation (R1) and (b) leave-one-group-out validation (R2). Bars show the mean relatedness-conditional coverage error over units with 95% bootstrap confidence intervals; each row keeps the components listed.

*Alt text:* Horizontal bar charts for the 2 validation regimes comparing the full method with every subset of its 3 components.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig7_base_predictors.png){width=6.5in}

**Figure 7** Calibration with 3 base predictors: GBLUP, reproducing kernel Hilbert space regression (RKHS) and gradient-boosted trees (LightGBM). (a) Marginal coverage and (b) relatedness-conditional coverage error under R1 and R2. Means over units with 95% bootstrap confidence intervals. For RKHS and LightGBM, *d* and the variance components come from a separate GBLUP fit to the same training set.

*Alt text:* Two panels of grouped point estimates by base predictor and regime, comparing split conformal, CV+, CalPred-style and KinCP intervals.

```{=openxml}
<w:p><w:r><w:br w:type="page"/></w:r></w:p>
```

![](/home/user/rp_c_2/Target_Journal_Submission/manuscript/revision_figures/embedded_200dpi/Fig8_simulation.png){width=6.5in}

**Figure 8** Simulation with known genetic values on real loblolly pine, pig and maize genotypes (additive traits with 10 or 1,000 QTL and heritability 0.2, 0.5 or 0.8; 5 replicates). (a) Worst-quintile coverage and (b) relatedness-conditional coverage error by regime and heritability. Means with 95% bootstrap confidence intervals.

*Alt text:* Two panels of point estimates by regime and heritability comparing interval methods; in this correctly specified setting the Gaussian PEV interval is the reference.