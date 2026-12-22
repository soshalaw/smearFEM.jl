# Strand B: Robust registration and fitting against distance fields

Access labels: **RD** means I read the paper directly (section, figure or equation given). **SS** means I have only a search summary. Text marked **[Reasoning]** is my own inference and is not taken from any source.

## 1. Point-to-plane ICP and how robust it is

- **Rusinkiewicz & Levoy 2001 (RD, §3.4, Fig. 13–14).**
  - The paper lists five ways to reject pairs: a user distance threshold; dropping the worst 10% of pairs (following Pulli); dropping pairs beyond 2.5σ (following Masuda); a rigid pair-consistency test; and dropping pairs that touch a mesh boundary.
  - Boundary rejection is aimed at pairings "that cause a systematic bias in the estimated transform". The authors "always recommend" it and use it in every comparison.
  - Their finding on rejection: it "does not help with initial convergence" and "in general does not improve the speed of convergence". The most aggressive rule (worst 10%) converged more slowly.
  - Their baseline matcher accepts the closest point only if the normals are within 45°.
  - §3.3 offers a distance-weighted alternative, w = 1 − Dist/Dist_max, which "avoids the discontinuity" of a hard threshold. On convergence rate, the effect of weighting was "small and highly data-dependent".
- **Chen & Medioni 1992.** Not opened. Its point-to-plane cost is quoted in Rusinkiewicz 2019, Eq. 2 (RD).
- **Bouaziz et al. 2013, Sparse ICP (RD).**
  - Cost (Eq. 19): Σ|ñ_i·(Rx_i+t−y_i)|^p with p ≤ 1. They use p = 0.4 by default (§7) and solve with ADMM. Plain IRLS weights w^(p−2) go to infinity as the residual goes to 0 and make the system ill-conditioned (Fig. 10).
  - On heuristic rejection (§7): it can be "difficult to tune and even be harmful as they drastically increase the number of local minima".
  - Fig. 4 RMSE: p = 2 with distance thresholds of 5/10/20% gives 4.1e−1, 2.9e−2 and 7.5e−2; p = 1 gives 1.6e−2; p = 0.4 gives 4.8e−4.
  - Trade-off (Fig. 11): a smaller p needs more iterations.
- **Zhang, Yao & Deng, arXiv 2007.07627 (RD, §4.3, §5).**
  - Welsch loss: ψ_ν(x) = 1 − exp(−x²/2ν²) (Eq. 14). Point-to-plane version: Eq. 20.
  - Each MM step solves a weighted least-squares problem with γ_i = exp(−r_i²/2ν²) (Eq. 22). A line search keeps the robust energy decreasing (Alg. 2).
  - Setting ν for point-to-plane: ν_max = 3 × the median initial point-to-plane distance; ν_min = H_Q/6, where H_Q is the median distance from neighbouring points to the target's own tangent planes (a measure of target sampling and noise). ν is halved at each stage until it reaches ν_min.
  - Fig. 5: a fixed ν_min "results in a large RMSE" because inliers get excluded. A fixed ν_max fails to exclude outliers. Annealing gives the lowest RMSE.
  - They call their approach "soft thresholding" and say it is more stable than rejecting pairs.
- **Chetverikov et al., Trimmed ICP.** Not opened. Babin (RD, §III-A) describes it: keep residuals below the f-th percentile. Accuracy degrades as f departs from the true overlap.
- **Babin, Giguère & Pomerleau 2018, arXiv 1810.01474 (RD).**
  - Setup: point-to-plane libpointmatcher, 14 filters, more than 2 million registrations.
  - Table III, median translation error over all environments: L2 409 mm, L1 68 mm, Cauchy-MAD 28 mm, Welsch-MAD 36 mm, Tukey-MAD 34 mm, Max-distance 58 mm, Trimmed 63 mm, Var-Trimmed 27 mm.
  - §V-A: "it is preferable to overestimate the parameter … than to underestimate it". Huber-MAD, Cauchy and Cauchy-MAD "never performed worse than L2". Welsch, Tukey, GM and SC "have the potential to produce worse estimate than L2 when mis-tuned".
  - Their data is mobile robotics, which is not our domain.
- **Segal et al. 2009, GICP (RD, §III-B, §IV).**
  - Plane-to-plane uses covariances diag(ε, 1, 1) aligned with each point's normal.
  - Mis-paired points whose normals disagree are discounted automatically. Its limitation is stated outright: "incorrect correspondences which share a common surface orientation – a situation which is not taken into account by our algorithm."
  - It still uses a hard d_max, but performance becomes less sensitive to its value.

## 2. Residuals taken directly from a distance field (no correspondences)

- **Fitzgibbon 2001 BMVC (RD; I did not open the 2003 IVC version).**
  - Residual: the distance-transform value at T(a; d_i). LM uses the precomputed gradient ∇D (§6).
  - Kernels (§5): Lorentzian ε(r) = log(1 + r²/σ), and Huber.
  - Result: LM-Huber has "a basin of convergence twice as large as that of Winsorised ICP".
  - Unmatched points get w_i = 0.
  - §2.2: the derivatives "can be made—smooth".
- **Bylow et al. 2013 RSS (RD, §IV-A–C, Table II, Fig. 8).**
  - Cost: E = Σψ(Rx_ij + t)², i.e. **plain squared SDF value with no robust kernel**, minimised by Gauss-Newton.
  - Undefined pixels and voxels are skipped, and the cost is normalised by the number n of evaluated points.
  - Truncation: d is clamped to ±δ, so "the gradient of our SDF will be zero in regions that are far away".
  - Fig. 8a: a δ that is too small "results in poor tracking".
  - Table II: narrow fusion weights do much worse (Teddy RMSE 0.170–0.382 m against 0.083–0.093 m).
  - Defaults: δ = 0.3 m, ε = 0.025 m.
  - Their robustness comes from truncation and fusion weighting, not from an M-estimator. The workshop version (RD) is the same.
- **KinectFusion.** Not opened.

## 3. Non-rigid tracking against TSDF and depth

- **DynamicFusion, Newcombe et al. 2015 (RD, Eqs. 6–8, §4).**
  - Data term: Σ_u ψ_data(n̂_uᵀ(v̂_u − vl_ũ)), with "robust Tukey penalty" on a projective point-to-plane residual.
  - Regulariser: as-rigid-as-possible terms under a "discontinuity preserving Huber penalty" ψ_reg.
  - Solver: Gauss-Newton.
  - Stated parameters: λ = 200, ψ_data = 0.01, ψ_reg = 0.0001. Units are not stated; I assume metres.
  - Fusion skips voxels with psdf ≤ −τ (Eq. 4).
- **VolumeDeform, Innmann et al. 2016 (RD, §5.1, Eq. 2).**
  - Uses hard pruning, not a kernel. Weight w_c = 0 when any of Φ_d, Φ_n or Φ_v < 0 (distance, normal deviation, view direction). Points "close to silhouettes" are pruned.
  - Otherwise w_c = ((Φ_d + Φ_n + Φ_v)/3)², a smooth taper toward each threshold. The data term is a squared point-to-plane residual.
- **KillingFusion, Slavcheva et al. 2017 (RD, §3.1, Eqs. 2, 7).**
  - Data term: ½Σ(φ_n(x+Ψ) − φ_global)², a plain quadratic SDF-to-SDF difference.
  - Truncation clamps voxels "further than 10 voxels" to ±1, and only near-surface voxels are optimised.
  - A level-set term ½Σ(|∇φ_n| − 1)² keeps the field a true SDF. Removing it creates "small holes" (Fig. 9b).
  - Solver: gradient descent.

## 4. Soft (probabilistic) correspondences

- **CPD, Myronenko & Song (RD, arXiv 0905.2635, Eqs. 2, 6).**
  - Mixture: p(x) = w·1/N + (1−w)Σ(1/M)p(x|m).
  - Posterior denominator gains c = (2πσ²)^{D/2}·(w/(1−w))·(M/N).
  - σ² is estimated by EM rather than annealed.
  - w values used: 0.3–0.8 (Figs. 6, 7, 11).
- **Schulman et al. 2013 (RD, Eqs. 5, 14, 18).**
  - Uniform noise density ρ_noise = 0.05 cm⁻³, described as a "heuristic choice".
  - Each node has a visibility flag v_k from ray casting: a node is marked occluded if the depth at its pixel is more than 3 cm in front of it.
  - Responsibilities are N(c_n; m_k, Σ_k)v_k / (Σ…+ρ_noise).
  - Mean error on cloth: 2–3 cm.
  - Stated limitation: once the estimate is far from reality, "it usually does not recover".
- **CDCPD, Chi & Berenson 2021, arXiv 2101.00733 (RD, Eqs. 7–9, §VI).**
  - Visibility prior p_vis ∝ exp(−k_vis·D_t·max(z − I_d, 0)) with k_vis = 10.
  - Plain GMM "will overfit to visible points" under occlusion (Fig. 3).
  - Under occlusion it beats CPD and CPD+Physics (Fig. 7), but it fails on knot tying (frame 176 of 362).
- **Student-t mixtures, EM-ICP (Granger).** Not opened.

## 5. Symmetric and plane-to-plane metrics

- **Rusinkiewicz 2019 (RD, Eqs. 4, 6; §4.1, §4.3).**
  - Residual (p − q)·(n_p + n_q). It is exactly zero when p and q lie on a common quadratic (constant-curvature) patch.
  - Outlier rejection is still needed for partial overlap. They use: drop pairs whose normals have a negative dot product, and drop pairs beyond 2.5 × 1.4826 × median distance.
  - Zhang et al. (RD, §4.3) report symmetric ICP less accurate than their Welsch and Sparse ICP because it relies on rejection.

## 6. Critical synthesis for this application

**Which mechanisms target the specific rim failure.** The failing pairs have a small residual (about 0.3 mm, below the 1 mm voxel), normals that agree within 5°, and a consistent sign.

- **[Reasoning]** Every loss that works on residual magnitude will treat these pairs as inliers and leave them in: Welsch, Huber, Cauchy, Tukey, ℓp, trimming and k·σ rejection alike.
  - Voxel quantisation alone gives σ ≈ 1/√12 ≈ 0.29 mm.
  - Zhang's ν_min = H_Q/6, or a MAD scale, would therefore sit near or above 0.3 mm.
  - So a robust kernel will not fix the observed bias. It protects against gross mismatches (occlusion edges, wrong surface), which is a separate problem.
- Normal-compatibility gating and GICP fail for the same reason: the normals are consistent. GICP's own text says so (§1 above).
- Symmetric ICP gives zero residual only when the pair is consistent with one quadratic patch. **[Reasoning]** A sharp rim matched to a rounded corner is not such a patch, and with normals within 5°, n_p + n_q ≈ 2n_q, so the residual is about the same as point-to-plane. I found no evidence that it helps here.
- The mechanisms with direct support are:
  1. **Boundary/feature rejection.** Rusinkiewicz–Levoy (RD) present it explicitly as a cure for systematic bias, though their numbers are about convergence, not bias. Applied here, it would mean excluding nodes whose incident face normals differ sharply, or nodes near silhouettes, as VolumeDeform's Φ_v does.
  2. **A residual model that does not depend on pairing.** See the next point.
- **[Reasoning] SDF residual r = φ_s(x_node).**
  - It removes the pairing artifact entirely: no tilted-normal match and no pairs that switch between iterations.
  - It does not remove the real model–data mismatch. A sharp FEM rim against a field that the voxelisation rounds will still leave a nonzero residual there. Downweighting by local curvature, or masking the rim, still applies.
  - It is a smooth function of θ, provided the field is interpolated trilinearly or better.

**Hard rejection vs smooth reweighting.**
- Sources (RD): hard thresholds create discontinuities (Rusinkiewicz & Levoy §3.3), add local minima (Bouaziz §7), and are sensitive to the threshold (Segal §II; Babin Table III).
- **[Reasoning]**
  - With 2–3 parameters, LM can only make reliable step-acceptance decisions if the active set and the pairing are fixed within an LM solve. Re-pair only between outer iterations, as ICP and MM do (Zhang Alg. 2 adds a line search on the robust energy).
  - If nodes switch between paired and dropped inside the cost, the cost is piecewise and line searches stall.
  - A smooth taper is preferable to a 0/1 gate, for example VolumeDeform's ((ΣΦ)/3)² or a Welsch weight on gate distance.

**Pitfalls of SDF residuals.**
- Truncation: the gradient is zero beyond the band (Bylow §IV-C3), so the band must exceed the expected misfit plus a margin. Narrow bands hurt (Table II).
- Unobserved voxels: drop them and renormalise (Bylow). **[Reasoning]** A drop rule that changes with θ again makes the cost discontinuous.
- |∇φ| ≠ 1 after fusion: KillingFusion has to enforce it explicitly. **[Reasoning]** Use φ/|∇φ| or the local crossing's point-to-plane residual instead.
- Thin and sharp features: corners get rounded at voxel scale. **[Reasoning]** That bias stays in any SDF-based residual.
- Fitzgibbon notes LM needs derivatives that "can be made—smooth". Rusinkiewicz 2019 notes the squared distance function's Hessian "diverges at the medial surface".

**What fits the application.**
- An M-estimator that is safe when mis-tuned (Cauchy or Huber; Babin) with a MAD scale, as protection against gross outliers.
- Plus an SDF-value or frozen-pair residual with pairing held fixed per LM solve.
- Plus explicit handling of rim nodes through feature-aware weights.

**What does not fit.**
- Redescending kernels (Welsch, Tukey) without annealing. Babin shows they can be worse than L2 when mis-tuned.
- CPD/EM soft correspondence for 2–3 physical parameters: heavy machinery with heuristic w or ρ, no evidence of curing small systematic bias, and **[Reasoning]** averaging over a rounded corner still biases the result.

## Search log
- **Opened directly:**
  - arXiv via alphaXiv: 2007.07627, 1810.01474, 0905.2635, 1603.08161, 2101.00733.
  - PDFs: Rusinkiewicz–Levoy 2001 (Princeton COS526 mirror); Rusinkiewicz 2019 (gfx.cs.princeton.edu); Sparse ICP (infoscience.epfl.ch); Bylow RSS 2013 and the workshop version (TUM); DynamicFusion (CVF); KillingFusion (CVF); Fitzgibbon BMVC 2001 (bmva-archive); GICP (roboticsproceedings rss05/p21); Schulman 2013 (rll.berkeley.edu).
- **Failed:** gfx.cs.princeton.edu Rusinkiewicz_2001 PDF (fetch failed); lgg.epfl.ch sparse_icp PDF (redirected to the lab homepage); rse-lab DynamicFusion PDF (fetch failed; used the CVF copy instead).
- **Not opened:** Chen–Medioni 1992, Chetverikov Trimmed ICP, Fitzgibbon IVC 2003, KinectFusion, Student-t mixtures, EM-ICP.
- **Queries:** "Rusinkiewicz Levoy Efficient Variants pdf"; "Sparse Iterative Closest Point pdf"; "Bylow … Signed Distance Functions pdf"; "DynamicFusion CVPR 2015 pdf"; "KillingFusion CVPR 2017 pdf"; "Fitzgibbon Robust registration … pdf"; "Schulman Tracking deformable objects with point clouds pdf"; alphaXiv lookup_paper for CPD, Babin, VolumeDeform, CDCPD. Lookups for GICP and KillingFusion returned no index match.
