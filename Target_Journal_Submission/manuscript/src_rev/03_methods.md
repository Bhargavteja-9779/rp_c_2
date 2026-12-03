# Materials and methods

## Data

We used the ten datasets of EasyGeSe [@quesada2025; Zenodo record 15348871; licence CC-BY 4.0] exactly as distributed; EasyGeSe documents their original sources and quality control. The species were barley (*Hordeum vulgare*), common bean (*Phaseolus vulgaris*), lentil [*Lens culinaris*; @haile2020], loblolly pine [*Pinus taeda*; @resende2012], eastern oyster (*Crassostrea virginica*), maize [*Zea mays*; @washburn2025], pig (*Sus scrofa*), rice [*Oryza sativa*; @zhao2011], soybean [*Glycine max*; @kaler2017] and wheat [*Triticum aestivum*; @gogna2022]. Genotypes were recoded as allele dosages 0, 1 or 2; the wheat file, coded −2/0/2, was shifted to this scale and inbred panels coded 0/2 were kept as they were. Monomorphic markers were dropped, no further filtering or imputation was applied, and all 30 files were verified against the Zenodo MD5 checksums.

Traits were selected by a rule fixed in advance that does not look at results. A trait was eligible if it had at least 200 phenotyped individuals and at least 30 distinct values, and within each dataset we took up to three eligible traits with the largest number of records, breaking ties by column order. This gave {{n_units}} dataset × trait units (Table 1). Most EasyGeSe phenotypes are adjusted means (best linear unbiased estimates) across environments; the analyses therefore concern single-trait prediction of an across-environment phenotype. Near-duplicate genotypes, defined as distinct individuals with a standardised genomic relationship above 0.95, were counted, and a sensitivity analysis kept one individual per near-duplicate group.

## Genomic relationships and deployment groups

Let $\mathbf{X}$ be the $n \times m$ dosage matrix, $p_k$ the frequency of the counted allele at marker $k$ over all genotyped individuals, and $\mathbf{Z} = \mathbf{X} - \mathbf{1}\,2\mathbf{p}^{\top}$. The genomic relationship matrix [@vanraden2008] is

$$\mathbf{G} = \frac{\mathbf{Z}\mathbf{Z}^{\top}}{2\sum_{k=1}^{m} p_k (1 - p_k)}. \qquad (1)$$

Allele frequencies and $\mathbf{G}$ use genotypes only. Selection candidates are genotyped before they are selected, so computing $\mathbf{G}$ over all individuals uses no phenotype information and is legitimate in deployment. Principal components (PCs) were taken from the relationship matrix of standardised genotypes.

Deployment groups for leave-one-group-out validation were defined for each dataset by a rule stated before the revised experiments were run. For eastern oyster, whose individuals belong to four F2 families encoded in the EasyGeSe identifiers, the groups were these families. For every other dataset we applied *k*-means clustering (10 restarts, fixed seed) to the first ten PCs for *k* = 2, …, 10 and chose the *k* that maximised the mean silhouette width [@rousseeuw1987], a standard measure of how well separated the clusters are. Groups with fewer than max(20, 0.02*n*) individuals are too small to estimate coverage within relatedness quintiles; they were never held out and stayed in every training set. Applied to oyster, the silhouette rule also selected *k* = 4. To describe what each group represents, we report for every dataset the number and sizes of the groups, the mean genomic relationship within groups and between each group and the rest of the population, and the mean, over group members, of the largest standardised relationship to any individual outside the group (Table 1; File S2, sheet S2_groups).

## Base predictors

Phenotypes were standardised in every outer fold with the mean and standard deviation of the training individuals only.

**GBLUP.** The model is $\mathbf{y} = \mathbf{1}\mu + \mathbf{g} + \mathbf{e}$ with $\mathbf{g} \sim N(\mathbf{0}, \sigma^2_g \mathbf{G})$ and $\mathbf{e} \sim N(\mathbf{0}, \sigma^2_e \mathbf{I})$. The variance components were estimated by restricted maximum likelihood (REML) on the training individuals with the spectral method of @kang2008: a grid search over $\log\delta$, $\delta = \sigma^2_e/\sigma^2_g$, followed by bounded Brent refinement.

**RKHS regression.** Reproducing kernel Hilbert space regression [@gianola2008; @delos2010] uses the same mixed-model machinery with a Gaussian kernel $K_{ij} = \exp(-D^2_{ij}/\mathrm{median}(D^2))$, where $D^2_{ij} = G_{ii} + G_{jj} - 2G_{ij}$, and its own REML variance components for the point prediction.

**LightGBM.** Gradient-boosted trees [@ke2017] were fitted with hyper-parameters fixed in advance (500 trees, learning rate 0.05, 31 leaves, column subsampling 0.3, row subsampling 0.8, at least 10 samples per leaf) on at most 10,000 evenly spaced markers.

For RKHS and LightGBM, which have no prediction error variance of their own, a separate GBLUP model was fitted by REML to the same training set. This GBLUP fit supplies the relatedness covariate $d$ of Equation 2 and the variance components $\hat\sigma^2_g$ and $\hat\sigma^2_e$ used in the scale $\sigma(d)$ of Equation 3; the RKHS or LightGBM model supplies only the point prediction and the residuals.

## Relatedness covariate

For a training set $S$ (the outer training set $T$ or an inner subset of it) and a candidate $j$ with relationship vector $\mathbf{k} = \mathbf{G}_{S,j}$, let $\mathbf{V} = \mathbf{G}_{S,S} + \delta\mathbf{I}$. The prediction error variance of the GBLUP phenotype prediction, in universal-kriging form so that it includes the uncertainty of the estimated mean, is $\sigma^2_g d_j + \sigma^2_e$, with

$$d_j = G_{jj} - \mathbf{k}^{\top}\mathbf{V}^{-1}\mathbf{k} + \frac{\left(1 - \mathbf{1}^{\top}\mathbf{V}^{-1}\mathbf{k}\right)^2}{\mathbf{1}^{\top}\mathbf{V}^{-1}\mathbf{1}}. \qquad (2)$$

The quantity $d_j$ is the PEV of the genetic value in units of $\sigma^2_g$. It is small for candidates with many close relatives in $S$ and approaches $G_{jj}$ for unrelated candidates, and $1 - d_j/G_{jj}$ is the classical reliability. Because $d_j$ depends only on genotypes, on the training set and on $\delta$, it can be computed for any candidate and used with any base predictor. We write

$$\sigma(d) = \left(\hat\sigma^2_g\, d + \hat\sigma^2_e\right)^{1/2} \qquad (3)$$

for the PEV-implied predictive standard deviation, with variance components from the outer training set.

## Prediction-interval methods

Let $\hat y_j$ be the base prediction for candidate $j$ from the model fitted to the training set $T$. The nominal coverage was $1 - \alpha = 0.90$; $\alpha = 0.05$ and $0.20$ were used in sensitivity analyses. We compared KinCP with nine alternatives, described below. In the paired tests the out-of-fold quantile interval is analysed with the ablations, because it is KinCP without any of its components, and the calibrated variant KinCP-LCP takes its place among the alternatives.

**Model-based intervals.** The Gaussian PEV interval (Gauss-PEV; GBLUP only) is $\hat y_j \pm z_{1-\alpha/2}\,\sigma(d_j)$, where $z_{1-\alpha/2}$ is the standard normal quantile and the variance components are the REML estimates. The fully Bayesian GBLUP interval (Bayesian GBLUP) uses the same model with a flat prior on $\mu$ and the default scaled-inverse chi-square priors of BGLR for $\sigma^2_g$ and $\sigma^2_e$ [@perez2014]. We fitted it with the BGLR package (version 1.1.4; RKHS model with kernel $\mathbf{G}_{T,T}$; 5,000 iterations, 1,000 discarded as burn-in, every fourth draw kept, giving 1,000 posterior draws) to the training phenotypes of each outer fold. Given one posterior draw $(\sigma^{2(s)}_g, \sigma^{2(s)}_e)$, the posterior predictive distribution of a candidate's phenotype is Gaussian with mean $\hat y^{(s)}_j$, the GBLUP prediction at $\delta^{(s)} = \sigma^{2(s)}_e/\sigma^{2(s)}_g$, and variance $\sigma^{2(s)}_g d^{(s)}_j + \sigma^{2(s)}_e$, where $d^{(s)}_j$ is Equation 2 evaluated at $\delta^{(s)}$. The posterior predictive distribution is therefore the mixture

$$p(y_j \mid \mathbf{y}_T) \approx \frac{1}{S}\sum_{s=1}^{S} N\!\left(y_j;\; \hat y^{(s)}_j,\; \sigma^{2(s)}_g d^{(s)}_j + \sigma^{2(s)}_e\right), \qquad (4)$$

a Rao–Blackwellised form of sampling the candidates' genetic values, which BGLR would do if the candidates' phenotypes were coded as missing. The interval is formed by the $\alpha/2$ and $1 - \alpha/2$ quantiles of Equation 4. It differs from Gauss-PEV only by integrating over the uncertainty of the variance components and by the priors.

**Relatedness-blind intervals.** The homoscedastic Gaussian interval (Gauss-homosc) is $\hat y_j \pm z_{1-\alpha/2}\,s_r$, with $s_r$ the standard deviation of random five-fold out-of-fold residuals in $T$. Split conformal prediction [SCP; @lei2018] refits the model on a random 80% of $T$ and uses the $\lceil (1-\alpha)(n_c+1)\rceil$-th smallest absolute residual of the remaining $n_c$ individuals as the half-width. NormCP is SCP with scores $|r_i|/\sigma(d_i)$ and half-width $\hat q\,\sigma(d_j)$, i.e. normalisation without any change to the calibration set. CV+ [@barber2021] uses random five-fold cross-fitting in $T$: with $\hat y^{(-k(i))}_j$ the prediction for $j$ from the model fitted without the fold containing training individual $i$ and $R_i$ the absolute out-of-fold residual of $i$, the bounds are the $\lfloor \alpha(n+1)\rfloor$-th smallest value of $\{\hat y^{(-k(i))}_j - R_i\}$ and the $\lceil (1-\alpha)(n+1)\rceil$-th smallest value of $\{\hat y^{(-k(i))}_j + R_i\}$. The out-of-fold quantile interval (OOF-quantile) places the conformal quantile of absolute random-fold out-of-fold residuals around $\hat y_j$; it mirrors the cross-validated residual quantiles of PredInterval [@predinterval] and is also KinCP with none of its components.

**Parametric calibration.** CalPred-style calibration, in the spirit of @hou2024, models a residual as $r \sim N\left(m_0 + m_1 c,\; \exp\{2(a + bc)\}\right)$, where the context $c$ is the standardised $\log d$, and is fitted by maximum likelihood either to the random-fold residuals ("random pool") or to the relatedness-diverse pool used by KinCP ("pool A").

## Kinship-aware conformal prediction

KinCP has three components (Figure 1).

*A, calibration pool.* Two cross-fitting schemes are run inside $T$: random five-fold, and genomic-cluster folds obtained by *k*-means (10 restarts) with $k = \min\{5, \max(2, \lfloor |T|/20 \rfloor)\}$ on the training individuals' PC scores. The inner clustering is part of the method; it is fixed in advance and uses only the training set. Its purpose is only to generate calibration residuals for weakly related individuals, not to reproduce the deployment groups; a variant whose inner folds matched the deployment groups did not reduce the conditional error (File S2). Each scheme yields an out-of-fold residual $r_i$ for every training individual, and $d_i$ is computed with Equation 2 relative to the inner training subset that produced it. The pool $\{(r_i, d_i)\}$ has $2|T|$ members and contains residuals of close relatives (random folds) and of distant relatives (cluster folds).

*B, normalised scores.* The nonconformity score of pool member $i$ is

$$s_i = \frac{|r_i|}{\sigma(d_i)}. \qquad (5)$$

*C, localisation.* For candidate $j$, pool member $i$ receives the weight

$$w_i(j) = \exp\!\left\{-\frac{(\log d_i - \log d_j)^2}{2h_j^2}\right\}, \qquad (6)$$

and the candidate's own weight, 1, is placed at $+\infty$ [@tibshirani2019; @guan2023]. KinCP's quantile is

$$\hat q_j(\tau) = \inf\left\{ s : \frac{\sum_i w_i(j)\,\mathbf{1}[s_i \le s]}{\sum_i w_i(j) + 1} \ge \tau \right\} \qquad (7)$$

with $\tau = 1 - \alpha$, and the interval is $\hat y_j \pm \hat q_j(\tau)\,\sigma(d_j)$. The default bandwidth is $h = 0.5\,\mathrm{SD}(\log d_i)$. It is widened by a factor of 1.25 (at most 60 times) for each candidate until $\sum_i w_i(j) \ge 50$, which prevents uninformative infinite intervals for candidates outside the pool's range of $d$ (deviation D1). The bandwidth depends only on genotype-derived covariates, never on outcomes. The ablations removed every non-empty subset of A, B and C: without A the pool contains random-fold residuals only, without B the scores are $|r_i|$ with unit scale, and without C the quantile is unweighted.

**Calibration of the localised quantile.** Using the nominal level $\tau = 1 - \alpha$ in Equation 7 does not by itself guarantee coverage, because the kernel is centred on the candidate and the weights are therefore not symmetric between the candidate and the pool members [@guan2023]. @guan2023 showed that marginal coverage is restored under exchangeability by a data-dependent level. For pool member $i$, let $F_i$ be the distribution of the $n + 1$ scores (the $n$ pool scores and the candidate's) weighted by the localiser centred on $d_i$, and let $Q(\tau; F)$ denote its $\tau$-quantile. The calibrated level is the smallest $\tau$ such that

$$\sum_{i=1}^{n+1} \mathbf{1}\!\left[ s_i \le Q(\tau; F_i) \right] \ge (1-\alpha)(n+1), \qquad (8)$$

and the interval is $\hat y_j \pm \hat q_j(\tau)\,\sigma(d_j)$, which has marginal coverage of at least $1 - \alpha$ when the $n + 1$ pairs $(d, s)$ are exchangeable [@guan2023]. The candidate's score in Equation 8 is unknown. We placed it below every pool score in each $F_i$ and dropped the candidate's own term from the sum. Both choices can only increase $\tau$, so the resulting interval contains the exact localised conformal interval. The guarantee of @guan2023 assumes calibration scores that are exchangeable with the candidate's score, as in split conformal prediction. KinCP's cross-fitted pool departs from this assumption (see below), so for KinCP-LCP the calibrated level makes the marginal guarantee approximate rather than exact. We call this calibrated variant KinCP-LCP and report it alongside KinCP. With the default bandwidth floor the localiser of each pool member is widened as for the candidates, which makes the construction symmetric only approximately (a candidate changes a pool member's weight sum by at most 1 out of at least 50); a version with one fixed bandwidth, which is exactly symmetric, is reported in File S2.

**What the guarantees cover.** Exchangeability between pool members and candidates is exactly what fails when candidates are less related to the training set than the calibration individuals are. Our design assumption is weaker: the conditional distribution of the normalised score given $d$ is the same for pool members and candidates, and only the distribution of $d$ differs (relatedness-conditional invariance). Under this assumption, weighting pool members by the density ratio of $d$ gives finite-sample marginal coverage [@tibshirani2019], and localisation in $d$, as in Equation 7, approximates coverage conditional on $d$ [@guan2023]. KinCP departs from these conditions in three further ways: the pool residuals come from models trained on subsets of $T$ while the interval is centred on the full-training-set prediction, as in the cross-validated residual quantiles of PredInterval, which has no CV+-type guarantee; each training individual contributes two dependent residuals; and the invariance assumption holds only approximately, for example when candidates with the same $d$ differ in the linkage disequilibrium between markers and causal loci or in systematic prediction bias. KinCP therefore has no exact finite-sample guarantee under deployment shift. Its design choices are aimed at making the invariance assumption plausible: cross-fitting with genomic clusters places calibration residuals at the levels of $d$ that candidates actually reach, and normalisation by $\sigma(d)$ removes the first-order dependence of the residual scale on relatedness. We therefore evaluated calibration empirically, conditionally on $d$, on an independent relatedness measure and within held-out groups.

## Validation design and leakage control

Figure 2 summarises the validation design. In random cross-validation (R1) we used the five 5-fold EasyGeSe assignments, giving 25 outer folds per unit. In leave-one-group-out validation (R2) each dataset-specific group (see above) was held out in turn, and the analysis was repeated with five seeds for all stochastic components; the seeds share the outer folds and differ only in inner randomness. R1 and R2 are the main analyses. The supplementary analyses were: the cluster-out regime of the original pre-specified design, with *k* = 5 *k*-means clusters in every dataset, and variants with *k* = 3 and *k* = 10 (GBLUP, one seed); R1 with the training set randomly reduced to 50% (R3); near-duplicate removal; and the simulation described below. RKHS was run on R1 (first repeat) and R2 (two seeds), and LightGBM on R1 (first repeat) and R2 (one seed), but not on maize, for compute reasons (deviation D5). The LightGBM analyses under R1 and the RKHS and LightGBM analyses under the *k* = 5 cluster-out regime were carried over unchanged from the original analysis, which preceded KinCP-LCP, so KinCP-LCP is not available for them; all other analyses were re-run for this revision (deviation D8). Bayesian GBLUP was fitted in every GBLUP outer fold of R1 and R2, except that for the three largest datasets it was fitted in the first seed only (maize) or the first three seeds (barley, pig), for compute reasons (deviation D8); because every individual is tested once in each seed, its metrics for these datasets are computed from the seeds in which it was fitted.

Phenotype scaling, REML, Bayesian model fitting, hyper-parameters, cross-fitting, calibration scores and the variance components in $\sigma(d)$ used training individuals only; inner cross-fitting reused the outer-fold $\delta$ (deviation D3). Seeds {11, 22, 33, 44, 55} were fixed in advance and tied to repeats. The R1 repeats re-use the same individuals, so they are not independent replicates. Test folds with fewer than five individuals were skipped. Split conformal fits its model on 80% of the training set by construction. LightGBM hyper-parameters were not tuned, which may limit its point accuracy but affects all interval methods equally, because they share the base predictor.

## Simulation with known genetic values

Additive traits were simulated on the real genotypes of loblolly pine, pig and maize with heritability $h^2 \in \{0.2, 0.5, 0.8\}$ and 10 or 1,000 quantitative trait loci, drawn among markers with minor-allele frequency above 0.01, with standard-normal effects; there were five replicates per setting. Genetic values were scaled to variance $h^2$ and environmental noise had variance $1 - h^2$. Each replicate was analysed with GBLUP under R1 (seeded random five-fold) and R2 (dataset-specific groups). The contrast between 10 and 1,000 loci changes the genetic architecture and the linkage disequilibrium between markers and causal loci, which is one source of differences between candidates with the same $d$.

## Endpoints and statistical analysis

For each unit, regime and base predictor, test records were pooled over folds and repeats. The endpoints were marginal coverage and its absolute deviation from 0.90; the relatedness-conditional coverage error, which is the primary endpoint,

$$\mathrm{CE} = \frac{1}{5}\sum_{b=1}^{5} \left| \widehat{\mathrm{cov}}_b - (1-\alpha) \right|, \qquad (9)$$

where $\widehat{\mathrm{cov}}_b$ is the coverage within quintile $b$ of $d$; the coverage in the worst quintile; the mean width in phenotypic standard deviations; and the interval score [@gneiting2007],

$$\mathrm{IS}_\alpha(l, u; y) = (u - l) + \frac{2}{\alpha}(l - y)\,\mathbf{1}[y < l] + \frac{2}{\alpha}(y - u)\,\mathbf{1}[y > u], \qquad (10)$$

a proper scoring rule that trades width against misses. A perfectly calibrated method still shows a conditional error from binomial sampling within quintiles; as a reference we report its expected value for one pass over the data. Under R1 each individual is tested in five repeats, so pooled R1 errors can fall below this single-pass floor. Because the primary endpoint bins candidates by $d$, which is also KinCP's localisation variable, we repeated it on quintiles of the maximum standardised genomic relationship to the training set, a relatedness measure that KinCP does not use. Under R2 we also computed each method's coverage within every held-out group and the group's mean residual, a measure of systematic prediction bias for that group.

The unit of analysis was the dataset × trait combination. KinCP was compared with each alternative by two-sided Wilcoxon signed-rank tests [@wilcoxon1945] paired by unit, with *P*-values Holm-adjusted [@holm1979] within each family defined by base predictor × endpoint × comparison set (alternatives or ablations), across the two main regimes. Effect sizes were the median paired difference (alternative minus KinCP; positive values favour KinCP) with 95% percentile-bootstrap confidence intervals [10,000 resamples; @efron1979] and the matched-pairs rank-biserial correlation [@kerby2014]. Traits from the same dataset share genotypes, so units are not fully independent; we therefore also report species-level tests (traits averaged within species) and per-species results (see Results).

## Software, reproducibility and pre-specification

The analysis used Python 3 with NumPy, SciPy, scikit-learn and LightGBM, and R with BGLR, on a 4-core CPU without a GPU. A single command regenerates every result, table and figure from the public data, and every number in this article is inserted automatically from the generated result files. The study design was committed to version control before any model was fitted. File S1 lists all deviations from it. Deviations D1–D5 were made for compute reasons or found in a pipeline smoke test; D6 and D7 (exploratory variants and robustness analyses) were added after the main results had been seen; and D8 lists the analyses added in this revision at the request of the reviewers: Bayesian GBLUP, the calibrated variant KinCP-LCP, the dataset-specific deployment groups, which replace the pre-specified *k* = 5 clusters as the main cluster-out regime, and the within-group analysis.
