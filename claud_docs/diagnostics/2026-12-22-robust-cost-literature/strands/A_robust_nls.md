# Strand A: robust M-estimation inside nonlinear least squares / Gauss-Newton

Access labels: **RD** = I read the passage myself (location given). **AO** = abstract only. **SS** = search summary only. Sources were downloaded to /tmp/claude-0/s/755775517163/scratchpad/lit/dl/ (A_*.txt, triggs.pdf, ceres.html).

## 1. What the sources say

**How a robust loss enters Gauss-Newton**
- Triggs et al. 2000, *Bundle Adjustment — A Modern Synthesis*, §4.3, eq. (10)–(11), p.17 [RD]: "gi = ρ'i Jiᵀ Wi Δzi, Hi ≈ Jiᵀ(ρ'i Wi + 2ρ''i (WiΔzi)(WiΔzi)ᵀ)Ji". "robustification has two effects: (i) it down-weights the entire observation … by ρ'i; and (ii) it makes a rank-one reduction of the curvature". "There are reweighting-based optimization methods that include only the first effect. They still find the true cost minimum g = 0 as the gi are evaluated exactly, but convergence may be slowed owing to inaccuracy of H". Also, robustification "works by introducing strong nonlinearity into the cost function at the scale of typical feature reprojection errors."
- Ceres Solver, *Modeling NLS*, LossFunction section, "Theory" [RD]: the cost is ½Σρ(‖f‖²). The required properties are ρ(0)=0, ρ'(0)=1, and ρ'<1, ρ''<0 "in the outlier region". Ceres rescales the residual and Jacobian: f̃ = √ρ'/(1−α)·f and J̃ = √ρ'(I − α ffᵀ/‖f‖²)J, where α solves ½α²−α−(ρ''/ρ')‖f‖²=0. α is capped at 1−ε when 2ρ''‖f‖²+ρ' ≲ 0. Ceres also states: "using the Triggs correction when ρ'' > 0 leads to poor performance, so we upper bound it by zero." The scaled loss is ρ(s,a)=a²ρ(s/a²).
- Zhang 1997 (INRIA RR-2676 version), §9.4, eq. (24)–(27), pp.22–23 [RD]: w(x)=ψ(x)/x. "The weight … should be recomputed after each iteration".
- Chebrolu et al. 2021 (arXiv 2004.14938), §III-A, eq. (3)–(4) [RD]: w_i = ρ'(r_i)/r_i "allows standard solvers using Gauss-Newton and Levenberg-Marquardt algorithms to optimize for robust losses".

**Convergence of IRLS**
- Aftab & Hartley 2015, §2.1, Lemma 2.2 [RD]. If h(√x) is concave and the weighted cost falls, then the robust cost falls. Convergence to critical points also needs continuity, compact sublevel sets, and that the weighted LS problem "x^{t+1} = argmin" is solvable, meaning the subproblem is solved exactly. "if (2) is convex, then the IRLS algorithm will converge … to the global minimum." For Cauchy and similar losses, "the non-convexity … can lead to local minima … so it is not certain that the global minimum will be found." L1 and Lq "may get stuck at a point where fi(x)=0", which is the infinite-weight problem.

**Tuning constants, efficiency and scale**
- Zhang 1997, pp.25–26 [RD]. Each constant gives 95% asymptotic efficiency at the Gaussian: Huber k=1.345, Cauchy c=2.3849, Tukey c=4.6851, Welsch c=2.9846, Fair c=1.3998. On Huber: "very rarely it has been found to be inferior to some other ρ-function". On Cauchy: "does not guarantee a unique solution … tendency to yield erroneous solutions in a way which cannot be observed". Zhang recommends: "start the iteration process with a convex ρ-function, iterate until convergence, and then apply a few iterations with one of those non-convex functions". Scale: "σ̂ = 1.4826[1 + 5/(n−p)] median_i |r_i|", and "The results of the M-estimators will depend on the method used to compute it."
- Klooster & Nielsen 2025 (arXiv 2502.09145), §2.4 [RD] confirms Huber 1.345 and Tukey 4.685 → 95% (citing Maronna et al. 2006).

**Bias from asymmetric (systematic) contamination: the key result for this application**
- Klooster & Nielsen 2025 [RD]. Abstract: "the median and the Huber estimator are inconsistent under asymmetric contamination, while the Tukey estimator is consistent … standard robust scale estimators such as the interquartile range and the median absolute deviation are inconsistent under contamination." Theorem 3.4: any non-redescending ρ (ψ*>0) is inconsistent when outliers sit on one side.
  - The Tukey consistency result (Thm 3.2) needs Assumption 3.2(i): "requires that the smallest 'outlier' errors diverges", i.e. the outliers must lie beyond the inlier range.
  - Simulations (Tables 1–2, §4.2–4.3): 20% one-sided outliers. With ξ=1, the outliers sit just beyond the largest inlier (DGP3). Known σ: Huber bias 0.41σ at every n; Tukey 0.39 → 0.31 → 0.18σ for n=25/100/400. With MAD scale: Huber ≈0.50σ, Tukey ≈0.50σ, and "convergence is very slow for DGP3 … biases of 0.458 and 0.386 for n = 1600, 6400". LTS: ≤0.02σ.
  - §4.4: if the scale is underestimated, Tukey "hones in on the outliers so that its bias diverges".
  - Conclusion: "valid statistical inference based on M-estimation seems to require detailed modelling of the contamination."
- Huber 1964: the minimax-bias property of the median under asymmetric contamination [SS only; projecteuclid blocked].
- Triggs 2000, §3.1, pp.9–10 [RD]: "ML estimation is naturally robust … provided that the total observation distribution including both inliers and outliers is modelled". Also: "real observations can seldom be cleanly divided into inliers and outliers … a grey area".

**Comparisons of loss functions**
- Babin et al. 2019 (arXiv 1810.01474) [RD]. Setting: point-to-plane ICP, 14 filters, >2M registrations. Main finding: "most outlier filters have similar performance if they are correctly tuned". Cauchy, Cauchy MAD and Var. Trim. are the most stable across environments; Table III gives median errors of 28 and 27 mm for Cauchy MAD and Var. Trim. On L1: it "almost always outperform[s]" the M-estimators except in a narrow parameter band, but "exhibits a much greater variance". Huber MAD did worst among the M-estimators. Quotes:
  - "it is preferable to overestimate the parameter … than to underestimate it".
  - "Welsch, Tukey, GM, and SC should be employed carefully, as they have the potential to produce worse estimate than L2 when mis-tuned."
  - "using MAD as auto-scale improves accuracy, but does not relieve from parameter tuning."
  - (§V-A2) "Cauchy has an error spread noticeably smaller than its auto-scaled counterpart (Cauchy MAD)".
  - Scale estimation (§III-C): MAD "calculated it at each iteration" (Haralick). Bergström's scale starts at 1.9·median(e) and decreases toward σ*.

**Adaptive losses and GNC**
- Barron 2019 (arXiv 1701.03077) [RD]. Eq. (8) gives ρ(x,α,c), with α=2 L2, 1 Charbonnier, 0 Cauchy, −2 Geman-McClure, −∞ Welsch. Huber and Tukey are not special cases; L1 is only approximated (eq. 15). Eq. (12): ∂ρ/∂α ≥ 0, which is "convenient for graduated non-convexity". The loss is redescending iff α<1 (App. E). Eq. (26) gives the IRLS weight. Adapting α needs the NLL with partition Z(α), which is "only defined if α ≥ 0"; otherwise "optimization can trivially minimize the cost of outliers by setting α to be as small as possible" (§2). gFGR (§3.3) found that annealing α helped "for high-noise inputs, and behaves equivalently in low-noise inputs".
- Chebrolu et al. 2021 [RD]. Truncates Z̃(α) to [−τ,τ] so that α<0 is allowed, then alternates a 1-D grid search over α with IRLS for θ (Alg. 1). "The scale c of the robust loss is fixed beforehand and not adapted". On adapting α and c together (§V): "learning both these parameters jointly becomes tricky as each of them can individually find some explanation of the residual distribution."
- Yang et al. 2020 GNC (arXiv 1909.08605) [RD]. Black-Rangarajan duality (Lemma 1, eq. 3). GNC-GM and GNC-TLS weight updates in closed form (eq. 12, 14). Remark 5 schedule: μ ← μ/1.4 or μ ← 1.4μ, with c̄ = "maximum error expected for the inliers". Statements: "convex losses have a low breakdown point and are still sensitive to gross outliers"; local methods "require an initial guess"; "GNC's global optimality cannot be guaranteed". The 70–80% outlier robustness was shown with *random* outliers.
- Yang et al. TEASER (arXiv 2001.07715), §IV eq. (6), App. B [RD]. TLS assumes "unknown but bounded" inlier noise. β is "a '3-sigma' noise bound", and TLS "is NP-hard in the dimension d" (Remark 3).
- Black & Rangarajan 1996, §6.2 [RD, but the PDF's symbol glyphs are garbled; prose only]: continuation methods construct "a convex approximation … The minimum is then tracked as the control parameter is adjusted".

## 2. How each loss handles the three error types
(Source-backed unless marked **[reasoning]**.)

| Loss | (a) Gaussian noise | (b) gross random outliers | (c) a few same-sign outliers at 1–10σ |
|---|---|---|---|
| L2 | optimal | unbounded influence | full bias |
| L1 | efficiency 2/π for the median [SS] | bounded; Babin: good median, high variance | inconsistent (Thm 3.4) |
| Huber 1.345 | 95% | bounded, not redescending; convex | **inconsistent; bias does not shrink with n** (0.41σ at 20%) |
| Cauchy 2.385 | 95% | slow redescent; Babin's most stable | **[reasoning]** keeps weight 1/(1+(r/c)²): at 3σ w≈0.39, at 10σ w≈0.05, so bias is reduced but not removed |
| Welsch / GM | 95% (Welsch) | strong rejection; risky when mis-tuned (Babin) | **[reasoning]** removed only if r ≫ c |
| Tukey 4.685 | 95% | zero weight beyond c | consistent only if outliers lie outside the inlier range; slow at ξ=1 |
| TLS | LS inside c̄ | hard rejection; NP-hard globally | **[reasoning]** removed only if r > c̄ ≈ 3σ; anything inside c̄ gets full weight |

**Answer to "can any M-estimator remove systematic bias?"** The sources show that monotone M-estimators (L1, Huber) only bound the bias. Redescending estimators remove it asymptotically only when the systematic errors are clearly separated from the inlier noise and the scale is right (Klooster & Nielsen Thm 3.2, Assump. 3.2(i), Fig. 1). Triggs' point is that the cure is to model the total distribution. **[reasoning]** Errors at 1–3σ cannot be told apart from noise by any per-residual weight, so no loss can remove them. Only geometry or pairing modelling can (e.g. excluding or re-pairing rim nodes, or using a rounded-corner-aware residual).

## 3. Critical synthesis for the application

**Fits**
- IRLS weights w=ρ'(u)/u on the point-to-plane residual drop straight into the existing GN/LM. Triggs and Ceres both say reweighting reaches the same stationary point. With 2–3 parameters, the Triggs rank-one correction is cheap but buys little; IRLS plus an LM acceptance test on the *true* robust cost is enough **[reasoning]**.
- A convex-then-redescending schedule is endorsed by Zhang (Huber → Tukey/Welsch), Barron (anneal α) and Yang (GNC). It matches this problem: the initial η can be far off, and redescenders need a good start (Aftab & Hartley; Yang).
- Babin's evidence (point-to-plane ICP, the closest analogue) favours **Cauchy with a fixed or MAD scale, tuned on the large side**. Its tails discount outliers without a hard cliff.

**Does not fit, or open risks**
1. **The rim pairs are the worst case.** The sources describe this regime as the one where M-estimators fail: the rim error is about 0.3 mm, systematic, same sign, the same in every frame, and a small fraction. **[reasoning]** Voxel quantization on 1 mm voxels alone gives σ ≈ 1/√12 mm ≈ 0.29 mm if the error is uniform (my assumption). The rim error is then about 1σ: Huber/Cauchy/Tukey weights are ≈1 and **no loss will help**. It is also mean-shifting, so adding more frames will not average it away. The fix belongs in pairing/geometry (another strand). A robust loss is a second layer of defence, not the fix for this anomaly.
2. **MAD pitfalls.**
   - Under contamination MAD overestimates (Klooster & Nielsen Thm 3.6), which lets outliers back in (Tables 1→2).
   - **[reasoning]** In a sim-vs-sim test, or with quantized data where >50% of residuals are ≈0, MAD → 0. All weights then collapse, or a redescender "hones in" on a subset (K&N §4.4).
   - Recommendation: a floor σ ≥ σ_floor, set from voxel size and camera noise. Better still, a fixed physical scale (Chebrolu fixes c; TEASER sets β from noise).
3. **Re-estimating scale inside a line search or LM step (reasoning; no source addresses it directly).** A new σ changes the objective itself. Comparing cost at the trial point under σ_new with cost at the current point under σ_old breaks LM gain ratios and Armijo tests and can cycle. Freeze σ (and α or μ) for each outer iteration; update only between outer GN iterations, as in Chebrolu Alg. 1 and Yang Remark 5. Re-pairing correspondences each iteration has the same problem.
4. **Few parameters, many residuals (reasoning).** Variance is small, so bias dominates. Any systematic subset whose residuals correlate with ∂u/∂θ shifts θ̂ by roughly (JᵀWJ)⁻¹JᵀW·b, and this does not fall with N. The rim nodes are exactly the nodes most sensitive to slip β, so their leverage is high. Robustness is easier for *random* outliers (huge redundancy). It is harder for *structured* ones, because the 2–3-dimensional θ can partly "explain" them and so keep their residuals small enough to retain full weight. K&N note that their breakdown results "do not generalize to regression M-estimators".
5. **Adaptive α (Barron/Chebrolu).** It needs the NLL partition term; plain ρ minimisation drives α→−∞. It is coupled with c, and it was validated on ICP/BA with gross outliers, not on small structured bias.
6. **TLS/GNC** handle high random-outlier rates but are NP-hard globally and give full weight to anything inside c̄. They add little over Cauchy/Tukey for this problem.

**Suggested default (reasoning)**
1. Start with Huber (k≈1.345σ) to converge from a poor initial guess.
2. Switch to Cauchy (c≈2.4σ), or GNC to Geman-McClure/Tukey.
3. Use a fixed σ from a noise model with a floor, re-estimated only between outer iterations.
4. Report the robust and L2 estimates side by side. A large difference flags structured error that needs modelling, not more down-weighting.
5. Validate with synthetic tests that inject one-sided offsets at 1, 3 and 10σ (K&N-style).

## 4. Search log
- alphaXiv: read Barron 1701.03077, Chebrolu 2004.14938, Babin 1810.01474, Yang-GNC 1909.08605, TEASER 2001.07715, Klooster–Nielsen 2502.09145 (found via WebSearch "maximum asymptotic bias … asymmetric contamination").
- Ceres nnls_modeling.html: fetched with curl; read the Theory and Scaling text.
- Triggs: HAL inria-00548290 PDF opened (WebSearch).
- Zhang: members.loria.fr ZhangIVC-97-01.pdf; the text is the INRIA RR-2676 version, page numbers from that.
- Aftab & Hartley: ANU open repository PDF (link from mlanthology).
- Black & Rangarajan: cise.ufl.edu PDF, symbols garbled; tue.mpg.de and brown.edu copies failed.
- **Blocked:** Huber 1964 (projecteuclid Incapsula bot block); Holland & Welsch 1977 (tandfonline 403); Hampel 1974 not attempted. Influence and breakdown concepts are cited only via Klooster & Nielsen §2.4–2.5 and Babin §III-B.
- Not found: any source on scale re-estimation inside a line search. That point is my reasoning.
