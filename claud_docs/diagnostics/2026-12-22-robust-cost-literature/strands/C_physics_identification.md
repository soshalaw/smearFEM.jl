# Strand C: robust identification of physics/FEM models from full-field or surface data

Access labels: **RD** means I read the text myself (location given). **AB** means abstract only. **SS** means search-engine summary only, not verified.

## 1. FEMU / full-field identification: weighting, noise, systematic error
- **Avril et al. 2008, Exp. Mech. 48:381** (HAL hal-00274639; RD): FEMU-U minimises `J_U(θ) = ½ (Û − U(θ))ᵀ W_U (Û − U(θ))`. W_U is a "(symmetric, positive definite) weighting matrix" (Eq. 15, §2.2). The concluding section says the results "exhibit a substantial scatter" and that "the inverse problem solution remains quite sensitive to error sources in the data". It also says "the effect of unavoidable noise ... should be clearly quantified". There is no robust norm or outlier treatment in the review.
- **Mathieu, Leclerc, Hild & Roux 2015, Exp. Mech. 55:105** (HAL hal-01166755; RD): weighted FEMU uses `χ²_u = (1/N_u)(u_m − u_c)ᵀ[C_u]⁻¹(u_m − u_c)` (Eq. 6), with C_u taken from the DIC noise. The parameter covariance is `[C_p] = [H]⁻¹[S_u]ᵀ[M][C_u][M][S_u][H]⁻¹ = 2γ_f²[H]⁻¹` (Eq. 10). Weights are scaled so that "the expectation value ... under the sole action of noise" is unity (§3.4). The authors use this residual level to detect model error. On real data the residuals were "at least three times that of noise. These results are clear indications that a model error occurs" (§5.1). Later the levels were ">5 times that corresponding to acquisition noise. This ... constitutes a way of assessing the model error" (§5.2). They also note: "A systematic bias may result from these anharmonic effects" (§3.3). Validation: synthetic images deformed by FE fields, with added noise at several levels (§4).
- **Robust norms inside FEMU** (SS only): Mares, Friswell & Mottershead 2002, "Model updating using robust estimation"; Becker & Marrow, an FE-based median-absolute-deviation outlier filter applied to DIC data before identification. In this search I found no DIC-FEMU paper that uses a Huber or L1 data term to reject outliers. That is a search result, not proof that none exists.

## 2. Statistical framing: noise, outliers, discrepancy
- **Kennedy & O'Hagan 2001**: I could not extract the PDF text (it came out garbled). Its model, as quoted in **Tuo & Wu 2015, arXiv 1508.07155 (RD)**, is `y_p(x) = ρ y_s(x,θ₀) + δ(x) + e` (Eq. 3.3). Tuo & Wu say "θ₀ in (3.5) is unidentifiable, because the pair (θ₀, δ(·)) cannot be uniquely determined" (§3.2). They redefine the target as `θ* = argmin‖y_p − y_s(·,θ)‖_{L2}` (Eq. 3.7) and state: "The value of θ* depends on the norm that is used". Theorem 4.2 shows that simplified KO calibration is L2-inconsistent.
- **O'Hagan, "Inverting an imperfect model", Warwick slides 2015 (RD)**, summarising Brynjarsdóttir & O'Hagan 2014 (Inverse Problems 30:114007; paper itself not opened): fitting a wrong model "gives parameter estimates that are wrong ... biased. With more data we become more sure of these wrong values" (slide 13). Adding a GP discrepancy gives a posterior that is "much broader ... But still misses the true value" (slide 16). Estimates "depend on prior information. Unless the real model discrepancy is just the kind expected a priori the physical parameter estimates will still be biased" (slide 23).
- **Fischer et al. 2024, arXiv 2411.09270 (RD)**: "Statistical uncertainties are distinguished from systematic uncertainties which ... cannot be reduced by increasing the data sample". "A systematic measurement uncertainty is typically described with a prior pdf", i.e. nuisance parameters that are marginalised out (§2.3.1–2.3.2). For outliers ("mis-specified uncertainties, measurement failure or physical contributions not included in the forward model") they recommend a Student-t likelihood `p(d|f) ∝ Π{a + χ_i²/2}^−(a+1/2)` (Eq. 3, §2.4). It is used routinely at ASDEX Upgrade.
- **Robust statistics.** Shevlyakov, Morgenthaler & Shurygin, "Redescending M-estimators" (EPFL preprint; RD, p.3): the gross-error sensitivity "gives an upper bound upon the asymptotic bias of the estimator". Redescenders "pay the price of an increased asymptotic variance". Yu, Yao & Bai 2014, arXiv 1404.6274 (RD): Huber c = 1.345 gives about 95 % efficiency under normal errors, and LAD gives 0.64 (§2.1). Mallows GM-estimators down-weight leverage: "even 'good' leverage points ... are down-weighted, resulting in a loss of efficiency" (§2.7.1). Monotone M-estimates are "sensitive to high leverage points" (§1).

## 3. Soft and deformable material identification from shape or point clouds
- **Squeeze flow.** Florides et al., arXiv 2401.00178 (RD) fit height-versus-time curves of a semisolid slurry by manual parameter sweeps, with no statistical cost. They also note: "We plan to investigate possible wall slip effects" (§5). Kalyon & Tang 2007 (JNNFM) do inverse squeeze-flow identification with wall slip and flag "uniqueness and stability" as issues (SS). I found no dough or squeeze-flow work that uses a robust image or shape cost.
- **Schulman et al., ICRA 2013, "Tracking deformable objects with point clouds"** (RD): the observation model has a uniform "noise point" component, ρ_noise = 0.05 cm⁻³ (Eq. 3). It also has explicit visibility variables v_k from ray casting and depth tests (Eq. 14), so occluded nodes cannot claim observations (Eq. 17–18). Points were downsampled on a 1 cm voxel grid, and "Although the segmentation is not perfect, the tracking algorithm is robust enough to outliers" (§VIII). This is state tracking, not parameter identification.
- **DiffCloud, Sundaresan et al., arXiv 2204.03139** (RD): uses one-directional Chamfer distance, sim→real (Eq. 2), "to avoid paying attention to the noise artifacts in the real point cloud". Occlusion is handled by sampling the simulated cloth only on visible faces, called "a heuristic for generating occlusion-sensitive point clouds" (§IV-E). Future work lists "improving point cloud rendering with realistic occlusion and camera noise models" (§V).

## 4. Identifiability
- **Raue et al. 2009, Bioinformatics 25:1923** (RD, §2.2–2.3): asymptotic covariance is `C = 2·H⁻¹`. "it is not possible to infer practical non-identifiability using asymptotic confidence intervals". Practical non-identifiability is defined as an infinitely extended likelihood-based confidence region. They propose profile likelihood instead.
- **Reasoning (mine, not from a source):** with IRLS weights w_i, the Gauss–Newton information becomes `JᵀWJ`. If the residuals with the largest ∂r/∂β (contact line, rim) are also the ones a robust loss down-weights, the information about β drops. This is the regression "good leverage point" problem in Yu et al. §2.7.1. I found no FEMU paper that quantifies it.

## 5. Observation-operator fidelity ("simulate the sensor")
- **Lava, Jones, Wittevrongel & Pierron 2020, Strain 56:e12350** (OSTI accepted manuscript; RD): with direct interpolation "significant strain errors were computed, even though there was no model form error, because the filtering effect of the DIC engine was neglected". The levelling approach gave "no strain error when no model form error was present". An introduced boundary-condition error "was completely obfuscated" by direct interpolation (Abstract; §5). A misalignment of 0.52 mm (4.2 px) "had large effects ... particularly in regions where the strain gradients were high", and neither method could separate it (§5, p.15–18).
- **Fayad, Seidl, Jones, Reu & Lambros, SEM 2022 slides SAND2022-7837C** (RD, slide 14): FEMU identification errors, unlevelled versus levelled: σ₀ 8.42 % → −0.15 %, B 9.19 % → −0.03 %, n −4.12 % → 0.26 % (noise-free). With noise: 8.92 % → 0.55 %, 8.96 % → −0.39 %, −4.43 % → −0.40 %. In their words, errors were "reduced more than 10X".

## Answers to the critical questions
1. **Noise, outlier or bias?** The rim error has the same sign every frame and comes from sharp-edge reconstruction. In the literature's terms it is a systematic (observation-operator) error, not an outlier. Fischer et al. define systematic error by the fact that more data does not reduce it. O'Hagan says more data makes you "more sure of these wrong values". Lava et al. show the same class of error, DIC filtering at sharp gradients, producing false errors where the true error is zero. Literature remedies by class:
   - Noise: covariance weighting (Mathieu Eq. 6).
   - Outliers: heavy-tailed or mixture likelihood (Fischer Eq. 3; Schulman Eq. 3).
   - Observation bias: level or simulate the sensor (Lava; Fayad), or add nuisance parameters with priors (Fischer §2.3.2).
   - Model discrepancy: δ(x) with an informative prior (KO; O'Hagan slide 23).
2. **Can a robust loss remove the bias?** Theory says it can only bound it: gross-error sensitivity is "an upper bound upon the asymptotic bias" (Shevlyakov et al.). Under discrepancy the estimand itself depends on the norm (Tuo & Wu §3.2), so changing the loss moves θ* rather than recovering the truth. Only a redescending loss gives a residual zero weight, and only when that residual is large relative to the scale. **Reasoning:** a 0.3 mm offset on 1 mm voxels is about the noise level, so Huber or t-weights will barely touch it. A bias of this size is not separable by magnitude.
3. **Risks.**
   - Robust losses lose efficiency under Gaussian noise: Huber is about 95 %, L1 is 0.64 (Yu et al.).
   - Informative residuals get down-weighted: the leverage analogy (Yu §2.7.1), and β is weakly identifiable.
   - The results depend on a scale and a tuning constant. Fischer et al. choose the t parameter a per diagnostic.
   - Robust weights do not fix a defect that is masked; Lava's direct-interpolation case shows this kind of bias can hide real model error.
4. **Validation protocols.**
   - Full-field mechanics: synthetic images or sensor simulation from a known FE solution, then identification at several noise levels, plus deliberately injected model error or misalignment (Mathieu §4; Lava §4–5; Fayad slides 12–15).
   - Robust statistics: error laws N(0,1), t₃, Cauchy, 0.95N + 0.05N(0,10²), 10 % y-outliers, 10 % leverage outliers, with 200 replicates and MSE reported (Yu §3).
   - Identifiability: profile likelihood (Raue).

## Synthesis for this application (reasoning)
- **What fits:**
  - Render the simulated surface into the same truncated SDF / voxel / visibility pipeline before comparing. This is the closest analogue to DIC levelling, the only remedy with direct evidence of removing bias (about 10× in Fayad).
  - Use covariance or σ-normalised point-to-plane residuals, and check that the normalised χ² is about 1, as Mathieu does.
  - Add an explicit outlier mixture component and visibility mask, as in Schulman, for genuine segmentation errors.
  - Profile β, because Raue shows curvature-based intervals can miss practical non-identifiability.
- **What does not fit:**
  - Expecting Huber or t losses to remove the 15 % η bias.
  - A GP discrepancy without strong priors: it widens the β interval but still leaves β biased (O'Hagan).
- **Gaps:** I did not find a squeeze-flow or dough identification study with robust or image-based costs, and no FEMU study measuring how robust weights cost information on boundary parameters.

## Search log
- **Opened (RD):**
  - Avril 2008 (HAL PDF)
  - Mathieu 2015 (HAL PDF)
  - Tuo & Wu (arXiv)
  - O'Hagan Warwick slides
  - Fischer 2411.09270
  - Shevlyakov (EPFL)
  - Yu 1404.6274
  - Raue (Augsburg PDF)
  - Florides 2401.00178
  - Schulman (rll.berkeley.edu)
  - DiffCloud 2204.03139
  - Lava 2020 (OSTI 1619229)
  - Fayad slides (OSTI 2003583)
- **Blocked or unusable:**
  - Kennedy & O'Hagan PDF (text garbled)
  - CORE (403)
  - Southampton eprints, behind an Anubis bot wall: Rossi 2015 (Strain 51:206) and the Lava Part 1 manuscript
  - tonyohagan.co.uk (bot check)
  - Brynjarsdóttir & O'Hagan full text (not found)
  - Yohai–Zamar CORE copy
- **Queries:**
  - Avril FEMU overview
  - KO calibration pdf
  - FEMU robust L1/Huber DIC
  - Brynjarsdóttir pdf
  - Student-t calibration
  - squeeze-flow slip inverse
  - Rossi/Lava DIC simulator
  - Hild/Roux weighted FEMU
  - DIC levelling
  - GES / maximum bias
  - GM leverage
  - Raue identifiability
  - Schulman tracking
  - VFM edge data
- **SS only:** Mares et al. 2002, Becker & Marrow, Kalyon & Tang 2007, Rossi et al. 2015.
