# Release audit — MOBS Core 1.7.8

**Release date:** 2026-12-21  
**Name:** Certified Empirical Decision Engine

## Executive summary

The four planned empirical tracks are delivered in a single Core release. The original 1.7.7 jobs and reports (1,794) remain byte-canonically identical. The inherited mathematical and CAD implementations have not been rewritten. The extended reference incorporates six new control jobs and 309 archived-count jobs.

| Evidence | Result |
|---|---:|
| Inherited unittest cases | 2,847 passed |
| New empirical unittest cases | 24 passed |
| Combined test count across two executed runs | 2,871 passed |
| Consolidated jobs | 2,109 |
| Consolidated certificates | 11,550 |
| Exactly closed certificates | 11,156 |
| Inherited reference jobs unchanged | 1,794 |
| New empirical control certificates | 187/187 exact |
| Archived count-kernel certificates | 309/309 exact |

The full reference is verified in source and the built wheel. The new empirical and historical-count bundles additionally support replay without scientific libraries (python -S). See the logs, original fit/test controls, summaries and SHA-256 manifest. The inherited suite was run before the final additions to the new empirical-only encoder/model catalog; the final expanded empirical suite was rerun separately.

## Archived evidence integration

Historical count certificates are an independent exact arithmetic reconstruction from **309** records (308 multi-dataset entries across 62 result files, and one Bike Sharing entry). Some are repeated datasets or different protocols and are not independent datasets.

| Item | Value |
|---|---:|
| Original columns across records | 671,961 |
| Compressed columns across records | 12,733 |
| Original kernels over the inherited 2,000-symbol cap | 47 |
| Largest original alphabet | 112,093 |
| Largest compressed alphabet | 899 |
| Archived LP risk in or within 1e-7 of exact interval | 309/309 |

Collinear count columns preserve the complete finite minimax profile under the supplied scalar loss. The verifier reconstructs the groups, checks the Core certificate and independently lifts the decoder back to the original columns. The original result-file digest and reported training LP risk are preserved. This is **not** a reexecution of raw UCI data, reconciliation of every historical preprocessing choice, or a confidence statement about the original kernel. The historical ZIP contains result records, but no complete raw datasets. There is no third-party review.

## New controls

The synthetic three-scenario star gives exact pair risk 1/3, global risk 1/2, collective excess 1/6 and critical order 3. Small-sample population intervals are inconclusive. A deterministic large-star count control (2,400 rows per scenario for kernel and test) exercises the conditional IID confidence formula: interval for population collective excess approximately [0.070924, 0.262409], with threshold discordance certified by the bound. This is a constructed arithmetic/statistical-bound control, **not a sampled real population study**, so it does not establish actual empirical population coverage.

The contextual regret control selects the frozen mapping a → mobs/a, b → mobs/b. Its realized test mean and worst-scenario losses are both 0; neither single representation achieves that in the retrospective empirical risk (each has 1/4). The conditional test risk upper bound is about 0.090139. This demonstrates context switching in a deliberately favorable synthetic construction, not general benefit in arbitrary data.

The following exploratory public-record exercises use sklearn's bundled Iris and Wine datasets, four stratified partitions, and an explicitly chosen ordinal numeric coding of three class labels (0, 1/2, 1). These are not conventional classification accuracy or calibrated probability experiments.

| Dataset | Frozen selected predictor | Test mean scaled absolute loss | Worst scenario loss |
|---|---|---:|---:|
| Iris | shallow tree | 0 | 0 |
| Wine | ridge | 0.109042 | 0.130742 |

Wine contains exact retrospective finite empirical collective excess for KMeans (83/3718 ≈ 0.022324) and supervised codebook (73/1976 ≈ 0.036943). **Neither survives the conservative population-confidence bounds.** The IID assumptions for natural records are not independently established. The fit-only MLP on Iris reached its LBFGS iteration cap (see empirical_build.log); its frozen rational proposal is evaluated as exported, without a convergence or optimality claim.

## Scope and verification

- New mathematical arithmetic, counts, representations as deployed, selection and reported metrics are replayed without the ML fitters or LP solver.
- PCA, autoencoder, codebook and predictor training outputs are proposals, not certified training optima. Raw-data origin, temporal preregistration, feature leakage and IID assumptions are external responsibilities.
- The predictor decision is finite, deterministic context-to-model selection. It does not claim superiority over the full universe of algorithms or causal/industrial outcomes.
- Costs are declared, not measured. Confidence intervals are simultaneous under fixed-target, fixed-sample IID assumptions and honest pre-test freeze; no dependence-aware or prospective validation is provided.
- The release preserves PolyForm Noncommercial 1.0.0. No changes are pushed to GitHub; the archive is a new checkout ready for review and commit. The CI workflow is provided but was not run on GitHub in this session.
- GitHub distribution includes source, updated wheel, documentation, examples, tests, archived evidence, new reference and verification manifests.

## Reproduce

See [mathematical contract](../../../docs/EMPIRICAL_DECISION_1_7_8.md) for the complete contract and commands. Environment JSON records the exact local runtime and dependencies; sklearn is optional for the mathematical Core. To reproduce the historical count jobs from source, supply the original Archive ZIP to release/reaudit_empirical_archive.py. The release/merge_empirical_reference.py script appends the verified new jobs to an unmodified 1.7.7 reference. All outputs require fresh paths.
