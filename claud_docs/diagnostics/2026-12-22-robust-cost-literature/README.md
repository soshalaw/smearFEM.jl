# Robust cost functions for the 3D field fit: a critical literature analysis

Date: 2026-12-22. Branch `features/integration_gripper`.

**How this was produced.**
- Three separate AI sessions (Claude subagents) each searched and read the literature on one strand. Their reports are in `strands/`.
- The drafting session (also Claude) re-opened the five sources the conclusions rest on and checked the quoted passages (see *Checked by the drafting session* below).
- This is an in-project AI reading. It is not peer review and not an outside review.

Access labels used below:
- **read**: the passage was opened and read.
- **relayed**: read by a strand session; the drafting session did not re-check it.
- **reasoning**: no source states it.

## 1. The question

`fit_model` pairs each simulated surface node with one crossing of the observed field φ_s. It uses the point-to-plane residual u = n_obs·(x_node − x_obs) and minimises Σu² by Gauss-Newton/LM.

The 3D test showed what happens when a few pairs are wrong:
- **The cause:** 56 rim nodes, with normals tilted 45°, paired with the field's rounded corner about 0.3 mm away. The offset has the same sign in every frame.
- **The effect:** it moved the minimum from (η, β) = (100, 100) to (90, 150) with the gated pairing, and to (85, 150) with normal search.

See `../2026-12-22-fit3d-cost/README.md`. The user asked for a cost robust to noise and outliers in general.

## 2. Three kinds of error, three different remedies

Each strand found, independently, the same split. These are distinct problems.

| Kind of error | In our data | What the literature does | Can a robust loss fix it? |
|---|---|---|---|
| **Noise**: random, zero mean | voxel quantization, camera noise | weight residuals by their uncertainty; check χ²/dof ≈ 1 (Mathieu et al. 2015, relayed) | not needed; L2 with 1/σ² weights is efficient |
| **Gross outliers**: random, large | wrong surface, segmentation errors, occlusion edges, pairs across thin features | M-estimator / IRLS, heavy-tailed likelihood, trimming, uniform outlier term | **yes**: this is what robust losses are for |
| **Systematic bias**: same sign, persistent, about the size of the noise | **the rim pairs**: sharp FEM edge vs voxel-rounded corner | model the observation process; nuisance parameters; boundary/feature rejection | **no, it only bounds it** (§3) |

## 3. Why a robust loss will not remove the rim bias

This is the central finding. Each item below is labelled with how it is known.

- **Huber's estimator and the median are inconsistent when contamination is one-sided.**
  - Klooster & Nielsen 2025, arXiv 2502.09145 (**read**, Theorem 3.4 and Table 1).
  - Huber's bias is 0.412 → 0.414 → 0.415 σ at n = 25, 100, 400, with outliers just past the inlier range (DGP3).
  - More data does not help.
- **Tukey's estimator is consistent only if the outliers move far from the inliers** (their Assumption 3.2(i): "the smallest 'outlier' errors diverges").
  - When outliers are just past the inlier range, convergence is slow (Table 1, known scale: 0.394 → 0.305 → 0.176).
  - With MAD scale it barely converges (§4.3: "biases of 0.458 and 0.386 for n = 1600, 6400").
- **"Valid statistical inference based on M-estimation seems to require detailed modelling of the contamination"** (Klooster & Nielsen, Introduction, **read**).
- **With a wrong model, the fitted parameter depends on the norm.**
  - "The value of θ* depends on the norm that is used to measure the discrepancy" (Tuo & Wu 2015, arXiv 1508.07155, §3, **read**).
  - Changing the loss moves the target. It does not recover the truth.
- **Systematic uncertainties "cannot be reduced by increasing the data sample"** (Fischer et al. 2024, arXiv 2411.09270, §2.3, **read**).
  - They treat such errors as nuisance parameters with priors.
  - They keep the Student-t likelihood for outliers.
- **Applied to our data** (**reasoning**):
  - The rim residuals are about 0.3 mm. Quantization alone on 1 mm voxels gives σ ≈ 0.29 mm, if uniform.
  - So the rim residuals sit at about 1σ. Every loss tuned for 95 % efficiency (Huber 1.345σ, Cauchy 2.38σ, Tukey 4.69σ; Zhang 1997, relayed) gives them weight ≈ 1. They stay in the fit at full strength.
  - Lowering the scale enough to reject them would also reject most good pairs. Klooster & Nielsen (Fig. 1, **read**) and Babin et al. (**read**) both show that underestimating the scale makes redescending losses worse than L2.

Two exceptions in the sources need to be stated:
- **Fischer et al.** call robust estimation "mandatory" when there are "contributions not described in the forward model" (§2.3.1, **read**). Their use is to down-weight sporadic failures, such as fringe jumps. They do not claim it removes a persistent bias.
- **The scope of the source evidence.** Klooster & Nielsen prove their results for a location–scale model, not for nonlinear regression. Applying them to our 2-parameter fit is an analogy (**reasoning**). The intuition carries over: a bounded influence function bounds the bias, it does not zero it. Shevlyakov et al. say the gross-error sensitivity gives "an upper bound upon the asymptotic bias" (relayed).

## 4. What the literature recommends instead, and the evidence

### 4.1 Compare like with like: pass the simulation through the sensor model

This is the remedy with the most direct evidence for a systematic observation bias.

- **Full-field mechanics (DIC).** Two sources pass the finite-element output through the same DIC engine before comparing it with the measurement.
  - **Lava et al. 2020, *Strain*** (relayed). Comparing the raw finite-element fields gave "significant strain errors ... even though there was no model form error". Passing them through the DIC engine first gave "no strain error". The direct comparison also "completely obfuscated" a deliberately introduced boundary-condition error.
  - **Fayad et al., SEM 2022 slides** (relayed). Parameter errors fell from 8.4 / 9.2 / −4.1 % to −0.15 / −0.03 / 0.26 %.
- **Our own test already supports this** (repository, `../2026-12-22-fit3d-cost/`).
  - When the observation was an implicit surface fitted to the FEM mesh itself (same geometry, no voxel rounding), the point-to-plane cost had its minimum at (100, 100), rims in or out.
  - The bias appears only against the voxelised field.
- **What it means here** (**reasoning**):
  - Build the simulated surface's field φ_sim on the same voxel grid, with the same truncation and the same NaN mask, and smooth it the same way.
  - Then compare it to φ_s. Two ways:
    1. **Field residuals.** r = φ_sim − φ_s at band voxels, as in KillingFusion, which uses the SDF-to-SDF difference (relayed, B §3).
    2. **Crossings from both fields.** Extract crossings from both fields with the same `zero_crossings` code, so the rounding is the same on both sides.
  - Sensitivities ∂φ_sim/∂θ follow from ∂x/∂θ through the rasterisation. That needs care where the voxelisation is not smooth, and is an open design point.

### 4.2 Correspondence-free residual: the observed SDF at the node

- **The residual is r_i = φ_s(x_i)**, interpolated trilinearly, divided by |∇φ_s|. Used by Fitzgibbon 2001 (with Huber/Lorentzian kernels) and by Bylow et al. 2013 (plain L2, no robust kernel). Both relayed, B §2.
- **Advantages** (**reasoning**):
  - No pairing step, so no tilted-normal matches.
  - No pairs that come and go between iterations.
  - The residual is smooth in θ inside the truncation band.
- **It does not remove the sharp-vs-rounded mismatch.** A sharp FEM rim still sits in the rounded region of φ_s. So it fixes the pairing artefact, not the observation bias (**reasoning**). It combines naturally with 4.1.
- **Pitfalls** (B §2–3, relayed):
  - The gradient is zero beyond the truncation band, so the band must exceed the misfit.
  - |∇φ| ≠ 1 after fusion.
  - The unobserved-voxel mask must not change with θ, or the cost becomes discontinuous.

### 4.3 Feature/boundary rejection

- **Rusinkiewicz & Levoy 2001** recommend rejecting pairs on mesh boundaries, because those pairings "cause a systematic bias" (§3.4, relayed, B §1).
- This is the only rejection rule any source ties to systematic bias.
- **Not adopted.** The user ruled out dropping rim nodes. In any case it is a symptom fix that 4.1 makes unnecessary.

## 5. Where a robust loss does belong, and how to do it safely

For gross outliers in real camera data (occlusion edges, segmentation errors, pairs that jump to another surface), a robust loss is still the right second layer.

| Choice | Recommendation | Evidence |
|---|---|---|
| Loss | **Cauchy**; Huber as a conservative alternative. Not Welsch, Tukey or Geman-McClure unless annealed | Babin et al.: Cauchy and Cauchy-MAD "never performed worse than L2"; "Welsch, Tukey, GM, and SC ... have the potential to produce worse estimate than L2 when mis-tuned" (**read**) |
| Scale | **Fixed, physical**: σ from voxel size and camera noise, with a floor. Not MAD alone | MAD "does not relieve from parameter tuning" (Babin, **read**). MAD is inconsistent under contamination (Klooster & Nielsen Thm 3.6, **read**). MAD collapses to 0 in sim-vs-sim tests (**reasoning**) |
| Tuning | Err on the large side | "it is preferable to overestimate the parameter ... than to underestimate it" (Babin §V-A, **read**) |
| Start | Converge with L2 or Huber first, then switch to Cauchy, or use a GNC schedule | Zhang 1997 (relayed); Yang et al. 2020 GNC (relayed). Non-convex losses need a good start |
| GN/LM integration | IRLS weights w = ψ(r)/r in JᵀWJ and JᵀWr. Keep weights, pairs and scale **fixed within one LM solve**; update them only between outer iterations | Triggs et al. 2000 §4.3 and Ceres (relayed). Freezing within a step: Chebrolu 2021 Alg. 1 and Yang 2020 (relayed). LM gain-ratio argument: **reasoning** |
| Diagnostic | Always report the L2 and robust estimates side by side. A large gap means structured error to model, not to down-weight further | **reasoning**, consistent with Klooster & Nielsen |

Two risks are specific to this project:
- **Down-weighting β's information** (**reasoning**, strand C).
  - β is weakly identifiable: it moves the nodes about 25× less than η.
  - Its signal is concentrated near contact and rims, which are exactly the residuals a robust loss trims. Weights W reduce JᵀWJ in the β direction.
  - Check with a profile of the cost in β (Raue et al. 2009, relayed), not with the curvature alone.
- **Re-pairing inside a line search** (**reasoning**). If pairs are re-searched at every trial θ, the cost is piecewise and LM acceptance tests compare different objectives. The same holds for a scale re-estimated per evaluation.

## 6. Validation protocol drawn from the sources

A robust cost should be shown to work on synthetic data with known truth, before any real data. Each test exercises one of the three error kinds:
1. **Noise.** Gaussian noise of σ = 0.1, 0.3 and 1 mm on φ_s. Expect L2 ≈ robust, and both unbiased (Yu et al. 2014 protocol, relayed).
2. **Gross outliers.** Replace 5, 10 and 20 % of pairs with displacements of 3–10 mm, symmetric and one-sided. Expect robust ≪ L2 error (Yu et al.; Babin).
3. **Systematic bias.** A one-sided offset of 1, 3 and 10σ on a small node set, such as the rims. Expect every loss to stay biased at 1σ; the sensor-model cost (4.1) should not (Klooster & Nielsen DGP design; Lava et al.).
4. **Occlusion.** Mask a 30 % patch of φ_s. Expect no bias from dropped pairs.
5. **Identifiability.** Profile the cost in β for each variant.

Each test needs a failure control. One example: the 3D test with the current L2 cost must reproduce (90, 150), or the harness is not exercising the bias.

## 7. Recommendation

This combines sources and reasoning, and has not been tested in this code yet.

1. **Fix the observation operator first** (4.1, optionally with 4.2): compare the simulated and observed surfaces through the same voxel, truncation and crossing pipeline.
   - This is the only remedy the sources show removing a systematic bias.
   - It is also what our own implicit-surface check points to.
2. **Then add an opt-in robust layer** (§5) for real-data outliers.
   - Cauchy with a fixed physical scale, entered after an L2/Huber start.
   - Weights and pairs frozen within each LM solve.
   - Robust and L2 estimates both reported.
3. **Gate both changes on the §6 synthetic tests, with failure controls**, before claiming robustness.

## 8. Limits of this analysis

- **Not re-checked by the drafting session:**
  - Lava et al. 2020 and Fayad et al. 2022 (the key sensor-model evidence);
  - Rusinkiewicz & Levoy, Triggs, Zhang, Chebrolu, Yang GNC, Raue, Mathieu, Yu et al., Fitzgibbon, Bylow, DynamicFusion, KillingFusion;
  - they are relayed from the strand sessions, which report reading them.
- **Could not be opened:**
  - Huber 1964 (projecteuclid blocked);
  - Holland & Welsch 1977 (403);
  - Kennedy & O'Hagan 2001 (PDF garbled);
  - Brynjarsdóttir & O'Hagan 2014 (not reachable; only O'Hagan's slides were read);
  - Rossi et al. 2015 (bot wall);
  - Chetverikov Trimmed ICP, KinectFusion and EM-ICP (not opened).
- **No dough, squeeze-flow or soft-material identification study with a robust or image-based cost was found** in the sources that loaded. This does not show that none exists.
- **No source studies our exact setting**: a 2-parameter physics fit to voxelised TSDF crossings. Every transfer from rigid ICP, location–scale theory or DIC is an analogy and is labelled as such.

## Checked by the drafting session

Five sources were re-opened via alphaXiv and their passages compared with the strand reports:
- Klooster & Nielsen 2025, arXiv 2502.09145 (Theorems 3.2, 3.4, 3.6; Tables 1–2; §4.3);
- Babin et al., arXiv 1810.01474 (Table III; §V-A; Conclusion);
- Tuo & Wu 2015, arXiv 1508.07155 (§3);
- Fischer et al. 2024, arXiv 2411.09270 (§2.3–2.4).

All quotations above from these sources match the text. One strand summary was tightened:
- "Huber-MAD was the worst M-estimator" holds for the overall median error (84 mm; Table III).
- Babin's own wording is "Huber MAD slightly under-performing".

## Search log (drafting session; the strand logs are in `strands/`)

```
Query: "robust loss functions ... for point-to-plane ICP and nonlinear least squares" (alphaXiv)
Date: 2026-12-22
Opened: result list only; later read 2502.09145, 1810.01474, 1508.07155, 2411.09270 in full text
Blocked: Consensus second query (rate limit); Crossref FEMU query returned only book chapters
Stopped: no
Conclusion: candidate list for the three strands; no conclusion drawn from the list itself
```
