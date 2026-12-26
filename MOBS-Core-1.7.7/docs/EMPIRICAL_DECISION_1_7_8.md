# MOBS 1.7.8 — Certified Empirical Decision Engine

This release integrates the four proposed research tracks (formerly called 1.8.0, 1.8.2, 1.8.3 and 1.8.4) without replacing the 1.7.7 mathematical/CAD core. All claims below are scoped to a finite, declared model and the documented sampling assumptions.

## 1. Pipeline and contracts

```mermaid
flowchart TD
    A[Predeclare scenarios, losses, costs and catalog] --> B[Train: fit frozen encoders and baseline predictors]
    B --> C[Kernel split: count symbols and certify POM]
    C --> D[Validation: compare all fixed contextual policies]
    D --> E[Commit fit artifact and selected policy]
    E --> F[Test: evaluate frozen policy and retrospective profiles]
    F --> G[Independent rational replay]
```

The four partitions must be disjoint by row ID **and group ID** (if omitted, group ID defaults to row ID). Every partition must contain every declared scenario. The protocol is user-supplied; no data-dependent splitting occurs during fit. A feature, context or target is permitted only if its meaning and availability match the deployment decision. Context is observable at inference; scenario is not passed to the predictor. The verifier checks the supplied partitions and content commitments, but cannot infer whether a feature leaks future information, a target was defined after looking at the test, groups are biologically independent, or someone previously saw the test set.

The exact input is a JSON object containing:

- `spec.features`: ordered numeric feature names (1–256). Finite rational strings, integers or finite decimal floats are normalized to bounded exact rationals. Missing values fail closed. For embeddings, use their dimensions as features; supply an externally frozen train-only embedding pipeline.
- `spec.scenarios`: an ordered list of 2–50 objects `{"id":"state","target":"1/2","scale":"1"}`; scale defaults to one. The fixed scalar target and loss scale must be justified **before** using the outcomes. The scalar target must be constant within a scenario, so ordinary unconstrained continuous targets require a prespecified scenario/target transformation. A multiclass numeric coding implies the declared ordinal loss; it is not categorical zero-one loss or a probability.
- `spec.representations`: 1–16 candidates. Each has `name`, `kind`, optional ordered `features`, `max_states`, `bins` (2–16), `components`, `cost` (nonnegative rational). Global `state_budget` (1–200; default 32) bounds every candidate.
- `spec.baselines`: optional list of `{"name":"...", "kind":"constant|ridge|tree|boost|mlp", "cost":"0"}`. Default: midpoint constant. Together at most 24 models. Costs are *declared*, not automatically measured money/time; use a common unit. `lambda` maps cost to risk units. `alpha` default 1/20; threshold default 0; tol default 1/100; `mode` is global, pairs or full (full at most 10 scenarios, pairs at most 50); default full.
- `spec.contexts`: fixed observable context alphabet (default `["all"]`); max 8. `context_switch` default false, `objective` risk or regret; seed defaults to 178. Context switches enumerate **all deterministic** mappings from contexts to candidates with a hard cap of 256 policies, rejecting oversized catalogs rather than silently truncating.
- `splits.train`, `splits.kernel`, `splits.validation`: arrays of `{"id":"unique","scenario":"state","x":["0","3/4"],"context":"all","group":"subject"}` (context and group optional). At most 30,000 rows per split. `test` is supplied **separately** to the evaluate API. The CLI accepts standalone JSON files; general JSON size limit from the inherited protocol is 64 MiB.
- For production-like validation, enforce chronological or subject/site-level splitting externally, preregister the entire protocol, and independently archive the fit commitment before releasing the test labels. Optimizing among declared policies is allowed only on validation data.

### Quickstart

From the Core directory:

```bash
python -m pip install '.[empirical,test]'
E=release/evidence/empirical_1.7.8
python -m mobs empirical-fit "$E/example_fit_input.json" --out /tmp/frozen-fit.json
python -S -m mobs empirical-verify-fit /tmp/frozen-fit.json
python -m mobs empirical-evaluate /tmp/frozen-fit.json "$E/example_test_input.json" --out /tmp/empirical-test.json
python -S -m mobs.verify /tmp/empirical-test.json
```

Use fresh output paths. To predict without labels, supply a JSON array such as `[{"id":"new-1","x":[0,9],"context":"all"}]`:

```bash
python -m mobs empirical-predict /tmp/frozen-fit.json /tmp/new-rows.json --out /tmp/predictions.json
```

CSV preparation:

```bash
python tools/prepare_empirical_csv.py spec.json explicitly_partitioned.csv --out /tmp/empirical-data
```

Required CSV columns are id, scenario, split and the features in spec; context/group optional. The stage values are train, kernel, validation, test. Use a spec file containing only the spec object. Output artifacts include the numeric records for independent replay: **do not publish real private or sensitive input data**. Use local access controls and explicit consent; hashing a fit artifact does not anonymize it.

Python API:

```python
from mobs.empirical import fit_empirical, evaluate_empirical, predict
from mobs.empirical_verify import verify_fit, verify_empirical
fit = fit_empirical(spec, {"train": train, "kernel": kernel, "validation": val})
fit_receipt = verify_fit(fit)
# Obtain independent test rows only after the commitment is frozen.
job = evaluate_empirical(fit, test)
report = verify_empirical(job)
result = predict(fit, [{"id": "unknown", "x": [0, 1]}])
```

## 2. Empirical kernels and certificate semantics (formerly 1.8.0)

With encoder `E` frozen from train, ordered scenario i and fixed alphabet v, the independent kernel split gives integer counts C(i,v). Rows with no observations are rejected. The empirical stochastic matrix is C(i,v)/N(i). For fixed g and positive s, the original Core solves and **independently verifies** the exact rational primal/dual interval for each requested subfamily J:

```
D_J(p) <= S_J(K_hat) <= U_J(a).
```

The finite-fit decoder is the global certificate's a; columns absent in the kernel estimation split get the target midpoint. A is clipped to the target range, so the absolute loss on row i has range [0, B_i], B_i=(max g-min g)/s_i. A missing/unseen combination under a categorical or discretized encoder goes to the explicit OOV symbol, learned on the training vocabulary only.

The Core TV radius used is outward-rounded to 1e-9:
```
b = min{j >= 0: 2^j >= n / alpha_r}
r_i = min(1, sqrt((m+b)/(2 N_i)))
eta = max_i B_i * r_i
```
The concentration statement is conditional on IID categorical sampling within each scenario, a fixed alphabet conditional on training, fixed sample size, and predeclared g and s. The transfer bound follows from the range of L and TV. This is a conservative uniform perturbation interval, not a claim to solve the exact robust optimization over every possible population kernel.

For R representations allocate alpha/(4R) to every kernel-stage audit and to every test-stage audit. Allocate alpha/4 to validation policy statistics and alpha/4 to test policy statistics. Within each policy-statistics stage, for P fixed policies and n scenarios, use a union bound over 2nP raw and cost-regularized means. All bounds are simultaneously valid with probability at least 1-alpha **under the joint stated assumptions**, without an independence requirement between candidate statistics. Train/kernel/validation/test separation is necessary to condition on a fixed catalog. For time-series, duplicated, clustered or adaptive samples these IID radii are not justified just by splitting; replace them with justified dependence-aware inference in future work.

## 3. Empirical collective obstruction (formerly 1.8.2)

In full mode, the existing Core verifies all nonempty subsets and the profile O_k. In pairs mode only pair/global risks and collective excess are available, and global mode reports only global risk. For simultaneous population intervals, expand each empirical bound by eta, clip to [0,max B_i], use O_1=0, and tighten lower/upper boundaries by profile monotonicity. The reported interval for collective excess is
```
[max(0, L_n-U_2), max(0, U_n-L_2)].
```
n=2 implies exactly zero excess, regardless of statistical uncertainty. Discordance is certified only when upper pair bound <= threshold < lower global bound. It is excluded when lower pair > threshold or upper global <= threshold; otherwise inconclusive. Approximate critical-order bounds are conservative from the population profile; an empirical exact critical order requires a closed profile. Lower witnesses are named subsets maximizing certified empirical lower bounds, not necessarily unique or population-minimal witnesses.

The untouched test split is audited retrospectively for descriptive comparison; it **never** changes the selected policy or representation. The frozen decoder is evaluated on those same test rows, separately from the retrospective optimum. If its population loss interval is [A_L,A_U] and the test-representation minimax interval [S_L,S_U], the reported algorithmic gap is [max(0,A_L-S_U),max(0,A_U-S_L)], under the same representation/scenario/scale and population assumptions. This compares a frozen admissible decoder, not an arbitrary algorithm with more information.

## 4. Representations, embeddings and capacity (formerly 1.8.3)

Encoders:

| Type | Training-only fit | Fixed map |
|---|---|---|
| quantile | Order-statistic boundaries and top-frequency joint bins | Exact comparisons; OOV state |
| categorical | Vocabulary of rational-coded joint values | Exact lookup; OOV state |
| pca | Standardized PCA proposal using SVD, rationalized coefficients; quantile boundaries and vocabulary then fit in rational arithmetic | Exact affine projection and bins; OOV state |
| autoencoder | Standardized one-hidden-layer ReLU reconstruction proposal; rationalized bottleneck; train quantile boundaries and vocabulary | Exact rational affine/ReLU and bins; OOV state |
| supervised_kmeans | Training-scenario-specific KMeans codebooks; deterministic allocation, at least one center per declared scenario | Exact global nearest-center map (scenario label not needed at inference) |
| kmeans | Training-only sklearn KMeans; rationalized centers | Exact squared-distance nearest-center map with deterministic tie-break |

The rationalized coefficients/thresholds/centroids define the deployed encoder, not the floating-point source model. PCA, autoencoder and clustering training are **proposals**, not certified global optima. The verifier recomputes training quantile boundaries/vocabularies and applies the supplied frozen rational projections/centers to every kernel/validation/test record. It validates shapes and coverage but does not prove sklearn trained the proposed centers or tree coefficients optimally, or that every external embedding was trained without contamination.

Ridge regression, shallow tree regression, gradient boosting regression and a finite ReLU MLP regressor are trained only on the train partition. Models export finite rational coefficients/trees/ReLU layers; the exact deployed predictor clips the output to [min g,max g]. Tree thresholds compare rationals, not sklearn float32 inputs: tiny boundary differences may occur, so evaluation always uses the deployed export. Constant midpoint is available without sklearn. The optional empirical dependency enables PCA/autoencoder/KMeans and conventional model fitting.

The representation is selected by minimum population risk upper bound + lambda * declared cost (tie: fewer states, then name). The catalog optimum interval is the minimum lower bound and selected upper bound. Certified domination uses simultaneously valid risk intervals, states and declared cost; other candidates remain possibly nondominated. This is not proof of a global optimum over arbitrary encoders, learned embeddings, costs or state allocations. Feature selection is the finite catalog of explicitly declared feature subsets; minimax learning here selects among fitted maps, not end-to-end differentiable minimax training. Additional frozen specialized embeddings can be supplied as numeric features.

### Lossless count compression (new archive integration)

For a nonzero column C(:,v), divide its integer vector by its gcd to get a primitive signature. Group columns with identical signatures, summing counts. Row normalization is the same before and after grouping, so grouped columns are positive multiples. For any subset J and prior p the weighted Bayes column loss is positively homogeneous, hence merging proportional columns preserves **every** Bayes risk and minimax profile. A decoder lifts by repetition; all-zero columns can be assigned any in-range action. The verifier independently reconstructs the grouping and verifies the lifted global upper bound on the original count matrix. Compression is limited to 2,000 merged symbols / 100,000 merged cells, at most 2 million original cells.

This data-adaptive grouping is used for **descriptive exact arithmetic on supplied counts**, not to reduce a statistical alphabet's dimension after seeing its sample. No confidence claim is attached to compressed historical data. `python -m mobs empirical-counts counts.json --out /tmp/cert.json` takes counts, g, optional s, mode and source. Historical sources preserve given source file SHA-256 and reported float LP risk; the independent verification checks the count kernel and agreement, not the underlying raw dataset.

## 5. Adaptive minimax selection (formerly 1.8.4)

For frozen predictors m and observable context c, enumerate constant policies, or all deterministic policies pi(c) in the fixed bounded catalog. Define empirical scenario costs z_i(pi)=mean[(|a_pi(c)(x)-g_i|/s_i)+lambda * c_pi(c)]. If cost depends on context then it is included per observation. Uniform outward Hoeffding intervals [l_i,u_i] use the known range B_i+lambda max cost, and the separate raw loss interval uses B_i. Per-policy minimax risk is max_i z_i(pi).
For minimax **regret**, the comparator in each scenario is the best catalog policy allowed to know that scenario (oracle benchmark); interval:
```
[max(0, max_i(l_i(pi)-min_p u_i(p))),
 max(0, max_i(u_i(pi)-min_p l_i(p)))]
```
The chosen policy minimizes the upper endpoint of the declared objective, deterministic lexicographic ties. The catalog optimum lies between the minimum lower endpoint and the chosen upper endpoint, yielding a conservative optimality-gap upper bound. Certified optimality requires the chosen upper endpoint no greater than remaining lower endpoints. Statistical uncertainty is not conflated with the Core solver gap. The fit is committed via SHA-256 of canonical JSON; the test evaluator never refits or reselects. Reported retrospective catalog benchmarks are clearly labeled, are not prospective deployable performance, and do not affect selection.

The policy is adaptive to a **declared, observed context**, not online reinforcement learning, arbitrary causal intervention, an unrestricted randomized policy synthesis, or a guarantee of improvement across new datasets. The conditional selection bound assumes fixed finite catalog, honest independent splits and IID sampling per scenario; it does not guarantee inference under distribution shift.

## 6. Replay and reproducibility

```bash
python -m unittest discover -s tests -p test_empirical.py -v
python -S -m mobs.verify release/evidence/empirical_1.7.8/empirical_reference.json
python -S -m mobs.verify release/evidence/empirical_1.7.8/historical_count_certificates.json
python -m mobs.verify reference.json
python -m mobs.release_audit .
```

Rebuild experiments without overwriting evidence:
```bash
python release/build_empirical_controls.py --out /tmp/new-controls
python release/reaudit_empirical_archive.py /path/to/Archive.zip --out /tmp/new-archive-audit
python release/merge_empirical_reference.py /path/to/1.7.7/reference.json /tmp/new-controls/empirical_reference.json /tmp/new-archive-audit/historical_count_certificates.json --out /tmp/new-reference
```

The solver-free paths above use exact rational arithmetic without NumPy/SciPy/sklearn for **new empirical** bundles. The inherited general verifier may use optional libraries for its broader algebraic routes. Hashes establish content integrity, not external authorship or proof of ordering. For the archive, original raw datasets are absent; only the historical class-conditional counts and LP risk values are replayed. The Iris/Wine experiments are compact exploratory offline ordinal loss studies, not held-out evidence of universal generalization. Exact certificates, synthetic-control coverage and statistical intervals are separate layers of evidence.
