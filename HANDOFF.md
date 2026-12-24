# HANDOFF.md

This file is for two readers:
- **The user:** progress, and what is on deck.
- **Whoever takes over the work:** what is in flight right now, and what is waiting on the user.

Everything else has its own home, so it isn't here:
- history: git
- issues: braid (skein in `.braid.toml`, gitignored)
- designs and decisions: `scratch/design.md` (the CRAN audit) and the strands

Delete a line as soon as it stops being true. This copy lives on the `cran-prep` branch while the release work is unmerged.

**Last updated:** 2026-12-23.

## Progress

`[x]` merged into its work branch; `[<-]` done and waiting to merge into its work branch; `[o]` in progress; `[ ]` not
started. Only `[x]` counts as done.

**CRAN preparation -- 4 of 6 done (67%)**  (positively 0.1.0 ready for the user to submit; ends with the branch handed back unpushed)

- [x] Code-level CRAN and statistical fixes (`br-vd1hk1kh`): every strand closed with a review that has no blocking findings
- [x] Documentation and vignette writing review (Codex gpt-6.3-astra) and its fixes
- [x] Release version 0.1.0, NEWS.md, cran-comments.md, CRAN test time (36 to 54 s CPU in R CMD check at moderate load; up to 77 s when this Mac was heavily loaded)
- [x] Full gates green on `cran-prep`
- [ ] The user reviews the branch and the decisions below, then pushes and merges
- [ ] causalgenerics 0.2.0 and propensity 0.2.0 released to CRAN, then positively submitted by the user

Then: the user's submission (win-builder, R-hub, then CRAN).

Branch `cran-prep` cut from `main` at `1720d33`; nothing pushed. The branch targets causalgenerics 0.2.0 and propensity 0.2.0, both of which must be on CRAN before submission; its gates ran against both, installed from their local `cran-prep` branches. The audit is `scratch/design.md`; its logs are in `scratch/audit/`; gate logs are in `scratch/gates/`.

## On Deck

1. Submission by the user once causalgenerics 0.2.0 and propensity 0.2.0 are on CRAN.

## Waiting on the user

1. Review the branch and the decisions below. Pushing is safe at any time, but hold the merge (and expect red CI on the branch) until causalgenerics 0.2.0 is on CRAN: without `Remotes:`, the R-CMD-check, pkgdown and test-coverage workflows install causalgenerics from CRAN, which still has 0.1.0.
2. Fill in the one TODO left in `cran-comments.md`: the win-builder and R-hub results under "Test environments".
3. Run win-builder and R-hub (not run here, by instruction) once causalgenerics 0.2.0 and propensity 0.2.0 are on CRAN, since both services install dependencies from CRAN.
4. After CRAN acceptance, add the CRAN status badge to README.Rmd (decision 20).

### Blocked

- Submitting positively to CRAN, and the win-builder and R-hub runs before it: wait on causalgenerics 0.2.0 and propensity 0.2.0 reaching CRAN. DESCRIPTION already requires `causalgenerics (>= 0.2.0)` and has no `Remotes:` field, so nothing in the package changes when they do.

## Decisions made without the user

The run was autonomous, so each question the workflow would have put to the user was settled with the most defensible default. Each is reversible.

1. **causalgenerics dependency.** positively calls `causalgenerics::detect_exposure_type()`, which causalgenerics first exports in 0.2.0. Decision: require `causalgenerics (>= 0.2.0)` rather than copying the function into positively, so the r-causal packages keep one exposure-type detector; the `Remotes:` field is deleted. Consequence: the package cannot be submitted until causalgenerics 0.2.0 is on CRAN.
2. **propensity dependency.** Relaxed to `propensity (>= 0.1.0)` (CRAN) and removed from `Remotes:`; the one test that needs propensity 0.2.0 (a comparison of stabilized continuous weights; CRAN's 0.1.0 scales them differently) skips on older versions.
3. **Title.** The old title was 68 characters, over the 65 that Writing R Extensions recommends. New title: "Diagnostics for Positivity and Extrapolation in Causal Inference" (64), which keeps both halves of the package's scope.
4. **Copyright holder.** LICENSE keeps "positively authors" (as propensity and halfmoon do); `cph` added to the maintainer's roles.
5. **Lifecycle badge.** Stays "experimental" for 0.1.0.
6. **PoRT thresholds at exactly `beta`.** Switched from strict to non-strict inequalities (`<= beta`, `>= 1 - beta`) to agree with the authors' reference implementation.
7. **EDP kernel for two-valued numeric covariates.** Treated as categorical (match kernel), as Ring and Schomaker do for binary variables, so a 0/1 numeric, logical, or factor coding gives the same EDP.
8. **`psw` weights in `check_density_ratios()`.** Documented that they need not have mean one; not rescaled.
9. **ETA bias reporting.** Added the bootstrap standard deviation and the bias-to-SD ratio beside the Monte Carlo standard error, since this API change is cheapest before the first release.
10. **Exposure-type heuristic.** Left to causalgenerics; positively's announcement message now names the `exposure_type` override.
11. **roxygen version.** Documentation regenerated with roxygen2 8.1.2.
12. **README.md.** Rebuilt from README.Rmd only at the end of the release work, after the writing review.
13. **check_edp() exposure values.** A factor exposure accepts any declared level; a binary exposure its two observed values; a character exposure its observed values; a numeric or logical categorical exposure any number.
14. **nnls and SuperLearner.** Not added to Suggests: lmtp Imports both and SuperLearner Depends on nnls, so they are present whenever lmtp is. The real lmtp test skips when nnls is absent; the vignette chunk is gated on lmtp.
15. **Cuadras and Arenas (1990).** Restored as the source of the geometric variability used in check_extrapolation(), alongside King and Zeng (2006).
16. **sPoRT censoring tails.** The documentation follows Chatton et al. (2025): their censoring check looks for subgroups that can never be censored; for a no-censoring intervention the upper tail limits support, and a lower-tail finding means censoring is rare. The earlier wording that tied the lower tail to the never-censored was removed.
17. **Unverified accuracy claims removed.** "Within a few ten-thousandths of mass" (numeric HDR cutoff) and "roughly to the share of rows still uncensored" (lmtp ratios) were removed; the HDR text now states the refinement rule (1e-5 per interval, warning above 0.001) instead.
18. **Terminology.** "Reading rule" became "low-support rule"; the PoRT print line reads "Parameters: alpha = ..., gamma = ..."; "planted" became "known"; "followers", "wave" and "child" were replaced in user-facing text.
19. **ETA formulas are checked against the data's rows.** check_eta_bias() rejects a formula whose values do not follow the rows (outside vectors, row-order terms such as cumsum(), random terms), with a classed error. Two ETA edge cases were closed without change: a NaN single-row headline cannot occur (the bootstrap aborts first), and msm `poly(., 2)` is not expanded, as in base R.
20. **CRAN badge.** Left out of the README until acceptance, because the package's own CRAN page returns 404 before release and CRAN's incoming URL check would flag it.
21. **ETA formula checks.** check_eta_bias() rejects, with classed errors, working-model and outcome formulas whose values do not follow the rows or that compute a summary of the exposure (or, on the continuous path, of a covariate) inside the formula: means, medians, quantile cuts, ranks and counts. These gave silently wrong truths before. Exposure-free outcome models give exact zeros when the projection is identified. Far-from-zero exposures fit through a QR fallback.
22. **CRAN test time.** Expensive tests (large n, sweeps, seed loops, numeric HDR grids, print and plot snapshots, input variants) skip on CRAN; every exported diagnostic keeps its recovery tests there, and the snapshot helpers return rather than skip so later assertions still run. testthat (>= 3.3.0) is required in Suggests for that behavior.
23. **HDR performance.** The numeric grid reuses its first-grid densities for 512 < n <= 8192 (about 1.5x fewer density calls, bit-identical results, up to 81 MB more peak memory). The solver rewrite was not applied: about 1.08x end to end did not justify the complexity in exactness-critical code.
24. **Test dependencies.** The real lmtp test relies on lmtp's own Imports for SuperLearner and nnls instead of declaring them; the vdiffr file-name test skips on CRAN because it reads a vdiffr internal.
25. **LICENSE holder.** Kept as "positively authors" (decision 4), although the extrachecks audit suggested naming the person.
