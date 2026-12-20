# MOBS Core — Minimax Obstruction Benchmark Suite

**A mathematical research and computational certification toolkit for studying the limits of recoverable information, representation, learning, and decision-making under uncertainty.**

MOBS implements and extends the **Mathematical Theory of Minimax Obstruction Profiles (POM, from the original Portuguese name)**. Rather than evaluating only whether a particular algorithm works, it investigates the performance guarantees achievable by *any* admissible strategy given the available information and resources. Its core is domain-independent; its published controls are mathematical and synthetic, not empirical validations of real-world applications.

**Version 1.7.7 — Resource-Aware Hierarchical CAD** integrates four cylindrical algebraic decomposition (CAD) routes, verifiable certificates, checkpoints, primitive reuse, persistent budgets, Linux supervision, recovery of interrupted attempts, and hierarchical scheduling.

[POM specification](#1-implementable-pom-specification) · [Features](#2-features) · [Installation](#3-installation) · [Usage](#4-usage) · [CAD and resources](#5-cad-persistence-and-scheduling) · [Validation](#6-certification-and-reproducibility) · [Structure](#7-repository-structure-and-documentation) · [Limitations](#8-scope-and-limitations) · [Contributing and citation](#9-contributing-publication-and-citation)

## 1. Implementable POM specification

This section provides a self-contained mathematical and algorithmic contract for reimplementing the finite scalar core of POM, including its verifier, without relying on the MOBS source code. Its generalizations are outlined below and developed in the linked technical documents. The specification describes mathematical behavior rather than requiring a byte-for-byte copy of the implementation.

### 1.1 Model and mathematical objects

Let $I=\{0,\ldots,n-1\}$ be the set of unobservable scenarios and $X=\{0,\ldots,m-1\}$ the set of observable symbols. The inputs are:

- $K\in\mathbb Q_{\ge0}^{n\times m}$, a stochastic kernel satisfying $\sum_v K_{iv}=1$ for every row. $K_{iv}=\Pr(X=v\mid i)$.
- $g\in\mathbb Q^n$, the target to recover in each scenario.
- $s\in\mathbb Q_{>0}^n$, the error scales; default $s_i=1$.
- $a\in\mathbb R^m$, a single shared decoder: observing $v$ yields $a_v$. The decoder cannot depend directly on the hidden scenario.

The normalized absolute loss and minimax risk of a nonempty subfamily $J\subseteq I$ are

$$
L_i(a)=\sum_{v=0}^{m-1}\frac{K_{iv}}{s_i}|a_v-g_i|,
\qquad
S_J=\min_{a\in\mathbb R^m}\max_{i\in J}L_i(a).
$$

It suffices to constrain $a_v\in[\min_{i\in J}g_i,\max_{i\in J}g_i]$: clipping outside this interval cannot increase any loss. Continuity and compactness guarantee attainment of the minimum. Randomization of the terminal action cannot reduce the optimal risk under convex loss, by Jensen's inequality.

The **Minimax Obstruction Profile** is

$$
O_k=\max_{\varnothing\ne J\subseteq I,\ |J|\le k}S_J,
\qquad 1\le k\le n.
$$

| Object | Definition and interpretation |
| --- | --- |
| Global risk | $S_I=O_n$: smallest loss that can be guaranteed simultaneously across all scenarios. |
| Pairwise risk | $O_2$ ($n\ge2$): greatest recovery difficulty among pairs. |
| Collective excess | $\Delta_{\rm col}=O_n-O_2$: difficulty undetected by pairwise comparisons. |
| Critical order | $\kappa=\min\{k:O_k=O_n\}$: smallest cardinality witnessing the full risk. |
| Approximate critical order | $\kappa_\delta=\min\{k:O_k\ge O_n-\delta\}$, with $\delta\ge0$. |
| Discordance | $O_2\le\tau<O_n$, for threshold $\tau\ge0$: pairs pass, but the full family fails. |

**Invariants:** $S_{\{i\}}=0$, $J\subseteq H\Rightarrow S_J\le S_H$, $0=O_1\le\cdots\le O_n$, and $\Delta_{\rm col}\ge0$. By monotonicity, the maximum defining $O_k$ can be restricted to subsets of exactly size $k$. Under scalar absolute loss, the cardinal law holds:

$$
O_k\ge\frac{k-1}{\ell-1}O_\ell,\qquad 2\le k\le\ell\le n.
$$

This law does not automatically extend to nonseparable vector losses, costs, or dynamic policies. The support of an optimal prior may witness $S_I$, but need not have minimum cardinality.

### 1.2 Primal solver and dual certificate

To compute $S_J$, introduce $z_{iv}\ge0$ for every $i\in J$ and $v$ with $K_{iv}>0$, together with an epigraph variable $t\ge0$. Solve the linear program:

$$
\begin{aligned}
\min_{a,z,t}\quad &t\\
\text{s.t.}\quad &z_{iv}\ge a_v-g_i,\quad z_{iv}\ge g_i-a_v,\\
&\sum_v K_{iv}z_{iv}/s_i\le t\quad (i\in J),\\
&\min_{i\in J}g_i\le a_v\le\max_{i\in J}g_i.
\end{aligned}
$$

For any prior $p$ on the simplex of $J$ ($p_i\ge0$, $\sum_i p_i=1$), define

$$
D_J(p)=\sum_v\min_{x\in\{g_i:i\in J\}}
             \sum_{i\in J}\frac{p_iK_{iv}}{s_i}|x-g_i|,
\qquad U_J(a)=\max_{i\in J}L_i(a).
$$

$D$ is the optimal Bayes loss: for each column, obtain the weighted median of the targets with weights $w_i=p_iK_{iv}/s_i$ (zero contribution if all weights vanish). The average loss under $p$ never exceeds the maximum loss. Therefore,

$$
0\le D_J(p)\le S_J\le U_J(a),\qquad
S_J=\max_{p\in\Delta(J)}D_J(p).
$$

**Algorithm:** solve the LP using a rational solver, or use HiGHS as a numerical proposer; recover $p$ from the dual multipliers of the risk constraints (in SciPy, negate the marginals for constraints of the form $Ax\le b$); reconstruct rational $a$ and $p$, normalize $p$, and recompute $D,U$ with exact arithmetic. The Core tries denominator limits $10^4,10^6,10^8,10^{10}$, retains the smallest gap, and stops when $D=U$. For a column with no probability mass, use the midpoint of the targets as a deterministic convention; a prior with zero mass after rounding is replaced by the uniform prior. If all targets coincide, use their common value and return $D=U=0$. Do not fabricate a solution when the solver fails.

**Exact two-scenario optimization:** order the targets $g_0\le g_1$, and let $A_v=K_{0v}/s_0$, $B_v=K_{1v}/s_1$. Maximize the concave function $(g_1-g_0)\sum_v\min(qA_v,(1-q)B_v)$ over $q\in[0,1]$. Its breakpoints are $B_v/(A_v+B_v)$ on shared columns; select an optimal breakpoint (if there is no overlap, use $q=1/2$). In each column, choose $g_0$ if $qA_v>(1-q)B_v$ and $g_1$ if it is smaller; ties with positive mass allow any action between the targets. Initialize tied columns at $g_0$, then apply a common displacement $(L_1-L_0)/\sum_{v\text{ tied}}(A_v+B_v)$, balancing the risks. Empty columns receive the midpoint. Verify $D=U$.

### 1.3 Complete profile algorithm and verification

**Data contract:** use zero-based scenario indices, a rectangular row-stochastic kernel, rational numbers represented by integers or strings (e.g. `"2/5"`), and strictly positive scales. Reject nonfinite values and invalid dimensions. Use `fractions.Fraction` throughout certification; never rely on approximate floating-point equality.

```text
solve(J):
    validate K[J], g[J], s[J]
    a, p = propose_primal_solution_and_dual_prior(J)
    D = sum of minimum column losses under p
    U = max(loss(J, a))
    verify p >= 0, sum(p) = 1, dimensions, and 0 <= D <= U
    return {a, p, D, U}

audit(K, g, s=1, mode=global, threshold=0, epsilon=0, tol=1/100):
    validate input, threshold >= 0, epsilon >= 0, tol >= 0
    Jset = {I}
    if mode == pairs: add every pair
    if mode == full: add every nonempty subset
    C = {J: solve(J) for J in Jset}, without duplicates
    compute all statistics from the intervals in C
    return input, parameters, certificates C, and summary

verify(audit):
    reconstruct Jset from the input; require exact coverage
    for each J:
        verify certificate dimensions and prior
        recompute D by exact minimization over targets and U from losses
        require D and U to equal the stored values, with D <= U
    recompute statistics; reject any mismatch with the summary
    return the certificate count and the number satisfying D == U
```

The verifier does not trust the aggregate output and does not need to run the primal solver. Validity follows from weak duality, $D\le S\le U$. If $D<U$, retain the interval without claiming optimality or infeasibility.

Given valid intervals $[D_J,U_J]$, compute the following exactly:

- **Profile:** $[l_k,u_k]=[\max_{|J|\le k}D_J,\max_{|J|\le k}U_J]$; global risk $[D_I,U_I]$. In `pairs` mode, obtain only $[l_2,u_2]$ by maximizing over pairs.
- **Collective excess:** $[\max(0,D_I-u_2),U_I-l_2]$.
- **Discordance:** certified if $u_2\le\tau<D_I$; excluded if $l_2>\tau$ or $U_I\le\tau$; otherwise inconclusive. The risk is above the threshold if $D_I>\tau$, and at or below it if $U_I\le\tau$.
- **Approximate saturation:** the lower critical-order bound is the first $k$ satisfying $u_k\ge D_I-\delta$; the upper bound is the first $k$ satisfying $l_k\ge U_I-\delta$, or $n$ if no such $k$ exists. Publish exact $\kappa$ only when every profile interval closes.
- **Cardinal law:** reject if $(\ell-1)u_k<(k-1)l_\ell$; certify the inequality if $(\ell-1)l_k\ge(k-1)u_\ell$; otherwise mark that instance inconclusive.

The Core encodes subset keys as sorted comma-separated indices (e.g. `"0,2"`). `global` solves only the full family; `pairs` solves every pair and the full family; `full` solves all $2^n-1$ nonempty families. The current scalar implementation limits inputs to 500 scenarios, 2,000 symbols, 100,000 cells, 50 scenarios in `pairs` mode, and 10 in `full` mode. For $n=1$, omit pairwise and collective-excess metrics.

### 1.4 Robustness, representation, phases, and selection

**Perturbation:** if an externally justified bound $\varepsilon\ge0$ satisfies $|S_J(K)-S_J(H)|\le\varepsilon$ simultaneously, return robust risk $[\max(0,D_I-\varepsilon),U_I+\varepsilon]$ and robust excess $[\max(0,D_I-u_2-2\varepsilon),U_I-l_2+2\varepsilon]$. Robust discordance requires $u_2+\varepsilon\le\tau<D_I-\varepsilon$; exclude it if $l_2-\varepsilon>\tau$ or $U_I+\varepsilon\le\tau$.

**Sampling:** for integer counts $c_{iv}\ge0$, $N_i=\sum_v c_{iv}>0$, set $\widehat K_{iv}=c_{iv}/N_i$. For simultaneous confidence $1-\alpha$, take $b=\min\{j\ge0:2^j\ge n/\alpha\}$ and $r_i=\min(1,\sqrt{(m+b)/(2N_i)})$, rounding the square root **upward** to a multiple of $10^{-9}$. The row-wise total variation bound yields $\varepsilon=\max_i r_i(\max g-\min g)/s_i$. Assumptions: a fixed known alphabet, fixed targets and scales, fixed sample sizes, and i.i.d. categorical observations within each row. A statistical interval and an optimization gap are distinct quantities.

**Representation:** a stochastic encoder $E\in\mathbb Q^{m\times r}$ induces $K'=KE$. By convexity and conditional averaging, $S_J(K)\le S_J(KE)$ and $O_k(K)\le O_k(KE)$: post-processing cannot create information. Discrete capacity allows up to $2^b$ states for $b$ bits.

**Phases:** given aligned kernels $K^{(t)}$ with common targets and scales, define $R_t(a)=\max_i L_{ti}(a)$, $S_t=\min_a R_t(a)$, and $B(H)=\min_a\max_{t\in H}(R_t(a)-S_t)$. Solve the same LP by stacking the rows and subtracting offsets $S_t$; for interval-valued offsets, use $U_t$ for a lower bound and $D_t$ for an upper bound. $B$ measures incompatibility of a shared action, not causal dynamics. The family of faces $\{H:B(H)\le\tau\}$ is a simplicial complex; compute persistence over $\mathbb F_2$ from face births and publish an exact diagram only if all births are exact.

**Multifunctional capacity:** for each function $f$ and phase $t$, evaluate local risks before and after $E$, maximum degradation $d(E)=\max_{f,t}(S_{ft}(KE)-S_{ft}(K))$, and obstruction $B_E=\max_f B_f(KE)$. Admissibility requires $d(E)\le\alpha$ and $\max_{f,t}S_{ft}(KE)\le\beta$. Certify using upper bounds, exclude using lower bounds, and otherwise mark inconclusive. Conservation: $B_f(KE)+d(E)\ge B_f(K)$. Minimize $B_E$ over admissible candidates satisfying the state budget; a catalog optimum is not an optimum over all encoders. For optimization outside catalogs, use branching, McCormick relaxations, and coverage certificates as described in [Iteration 4](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_4.md).

**Selection:** compare candidates using risk bounds. Priors from models with aligned scenarios, targets, and scales can be reused across kernels. Discard a candidate once its certified lower bound is at least the best available upper bound. In development/test evaluation, select by the smallest development upper bound and evaluate the frozen decoder on aligned test data; do not replace the frozen result with the retrospective optimum.

### 1.5 Generalizations of POM (extending the core)

The same profile and witness logic extends to a decision class defined by a common contract: $V(J)=\inf_{\pi\in\Pi}\sup_{i\in J,\theta\in\Theta}R_i(\pi,\theta)$ and $O_k=\max_{|J|\le k}V(J)$ over nonempty subsets. Assumptions, information, resources, and quantifier order must be explicit; specific laws do not carry over automatically.

- **Polyhedral vector loss:** $g_i,a_v\in\mathbb Q^r$ in the certificate, with real actions in the optimization problem. Let $f_i(x)=\max_h[u_{ih}\cdot(x-g_i)+b_{ih}]$, where $b_{ih}\le0$ and an identically zero facet is included. Replace $|a_v-g_i|$ with $f_i(a_v)$ in the risk; impose $z_{iv}\ge u_{ih}\cdot(a_v-g_i)+b_{ih}$ for every facet. Rational dual: $p$ on the simplex, $q_{ivh}\ge0$, $\sum_h q_{ivh}=p_iK_{iv}/s_i$, and $\sum_{i,h}q_{ivh}u_{ih}=0$ for each $v$; lower bound $\sum_{ivh}q_{ivh}(b_{ih}-u_{ih}\cdot g_i)$. Do not impose an arbitrary coordinate-wise box. Includes L1, L∞, and polyhedral norms. Balanced decompositions with support at most $r+1$ produce hypergraph envelopes. For this class, $O_k\ge\binom{k-1}{r}/\binom{\ell-1}{r}\,O_\ell$ when $r+1\le k\le\ell$, with the stronger scalar law for separable L1. [Vector contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_2.md).
- **Adaptive acquisition:** in a tree of histories $h$, with actions $a$, conditional probabilities, costs $c(h,a)$, and hard budget $B$, prune every structurally infeasible action, including zero-probability branches. Use nonnegative realization weights $y_{ha}$ (acquire) and $z_{hx}$ (stop with estimate $x$); their sum is 1 at the root and $y_{ha}$ at each child of $(h,a)$. If $\ell_i(h)$ is the likelihood of the history excluding decision probabilities, the loss is $\sum_h\ell_i(h)[\sum_x z_{hx}|x-g_i|/s_i+\gamma\sum_a y_{ha}c(h,a)]$. Minimize the maximum over scenarios by LP. Certify $U$ by propagating probability mass and $D$ through Bellman recursion under a prior: stopping gives the minimum weighted loss over $x$; acquisition gives weighted cost plus the sum of child values; take the minimum over legal alternatives. [Adaptive contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_6.md).
- **Dynamics and robustness:** replace likelihood products with propagation through joint transition/observation matrices (unnormalized beliefs). Specify whether uncertainty is persistent, rectangular, nonrectangular, or causal. For unbounded horizons, distinguish normalized discounting, average cost, and trajectory guarantees. [Dynamic state](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ESTADO_DINAMICO.md) · [Uncertain kernels](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/KERNELS_CONDICIONAIS_INCERTOS.md) · [Robust horizon](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/HORIZONTE_INFINITO_ROBUSTO.md).
- **Regret and tail risk:** for random loss $Z_i^H(\pi)$ and admissible comparator $C_i^H$, expected regret is $\mathbb E Z_i^H(\pi)-C_i^H$. For an expected comparator, tail risk is $\Pr(Z_i^H-C_i^H>u)$; the optimized quantile is the smallest $u$ for which the worst-case minimax tail risk is at most $\alpha$. Upper-tail CVaR with tail mass $\alpha\in(0,1]$ is $\inf_\eta[\eta+\alpha^{-1}\mathbb E(Z-\eta)_+]$. Distinguish mixtures of laws, worst-case risk by scenario, nested risk, and counterfactual coupling; each requires its own contract. [Regret](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/MINIMIZACAO_OTIMA_REGRET.md) · [CVaR](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/OTIMIZACAO_GERAL_CVAR.md) · [Counterfactuals](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ACOPLAMENTOS_CONTRAFACTUAIS.md).
- **Semialgebraic optimization:** express a robust guarantee as $\exists w\in\mathcal P\;\forall\theta\in\Theta: J(w,\theta)\le z$ and eliminate quantifiers where the contract supports it. Distinguish attained optima, infima/suprema, and inconclusive results. [Exact decision](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/DECISAO_ALGEBRICA_EXATA_MULTIDIMENSIONAL.md) · [Native CAD](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md).

### 1.6 Acceptance tests for a reimplementation

All cases use unit scales. Results are exact rationals; profiles include the first order.

| Case | $K$ and $g$ | Expected result |
| --- | --- | --- |
| Perfect information | $K=I_n$; arbitrary $g$ | Every $O_k=0$, $\kappa=1$. |
| Constant target | Any $K$; $g_i=c$ | Zero risk. |
| Indistinguishability | `[[1],[1]]`, `[0,1]` | $O=(0,1/2)$, $\kappa=2$. |
| Binary symmetric channel | `[[3/4,1/4],[1/4,3/4]]`, `[0,1]` | $O_2=1/4$. |
| Pairwise control | `[[1],[1],[1]]`, `[0,1/3,2/3]` | $O=(0,1/3,1/3)$, $\Delta_{\rm col}=0$, $\kappa=2$. |
| Collective obstruction | `[[1/2,1/2],[1,0],[0,1]]`, `[0,1,1]` | $O=(0,1/3,1/2)$, $\Delta_{\rm col}=1/6$, $\kappa=3$; discordance at $\tau=2/5$. |

For the last control, decoder $(1/2,1/2)$ gives $U=1/2$, and prior $(1/2,1/4,1/4)$ yields $D=1/2$. Each central–peripheral pair has risk $1/3$ (action $2/3$ on the shared column and 0 on the column exclusive to target zero); the peripheral pair has zero risk.

Also test invariance under permutations of scenarios/symbols, stochastic post-processing, subset monotonicity, invalid inputs, tampering with priors/actions/bounds, missing subset certificates, and a deliberately suboptimal prior (a valid interval does not imply exactness). References: [core contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/NUCLEO.md), [primal implementation](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/mobs/core.py), [aggregation](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/mobs/common.py), [verifier](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/mobs/verify.py), [tests](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/tests/test_mobs.py).

## 2. Features

| Area | Capabilities and technical contracts |
| --- | --- |
| Profiles and geometry | Scalar and vector profiles, hypergraphs, smooth losses, L2, sparsity, and treewidth. [Vectors](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_2.md) · [L2](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/NORMA_L2_EXATA.md) · [Sparse profiles](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/PERFIS_LARGURA_ARVORE.md) |
| Representation | Combinatorial selection, global capacity, compatibility nerves, and persistent topology. [Combinatorics](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_3.md) · [Capacity](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_4.md) · [Topology](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_5.md) |
| Acquisition and robustness | Adaptive acquisition, hidden states, expected cost, TV, Wasserstein, KL, and nonrectangular ambiguity. [Acquisition](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ITERACAO_6.md) · [Cost](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/CUSTO_ESPERADO.md) · [Divergences](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/WASSERSTEIN_KL.md) |
| Learning | Unknown kernels, optimal exploration, POMDPs, drift, change detection, and anytime inference. [Kernels](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/APRENDIZAGEM_KERNELS.md) · [POMDPs](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ESTIMACAO_POMDP_IRRESTRITA.md) · [Anytime](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/INFERENCIA_SEQUENCIAL_ANYTIME.md) |
| Decision, risk, and causality | Regret, quantiles, CVaR, comparators, controllers, infinite horizons, structural models, and reactive adversaries. [Regret](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/REGRET_ALTA_PROBABILIDADE.md) · [Controllers](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/SINTESE_CONTROLADORES_HORIZONTE_ILIMITADO.md) · [CVaR](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/CVAR_DINAMICO_ANINHADO.md) · [Multi-world](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ACOPLAMENTOS_ESTRUTURAIS_MULTI_MUNDO.md) |
| Algebra and CAD | Quantifier elimination, algebraic optima, polynomial/rational kernels, infeasibility certificates, four CAD engines, learning, and budgets. [CAD](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md) · [Infeasibility](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/CERTIFICADOS_INVIABILIDADE_INDEPENDENTES_Z3.md) · [Scheduling](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ESCALONAMENTO_HIERARQUICO_CAD.md) |

Potential research applications include auditing AI representations, task-oriented compression, sensor selection, and experimental design. These are research directions rather than empirically validated results.

## 3. Installation

The source code and technical documentation are located in [MOBS-Core-1.7.7/](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7). From the root of a local clone of the repository:

```bash
cd MOBS-Core-1.7.7
python3 -m venv .venv
source .venv/bin/activate     # Linux/macOS
# Windows PowerShell: .venv\Scripts\Activate.ps1
python3 -m pip install -e '.[test]'
python3 -c "import mobs; print(mobs.__version__)"
python3 -m mobs --help
```

`pyproject.toml`: local distribution `mobs-minimax`, importable package `mobs`, Python >=3.11, NumPy 2.3.5, SciPy 1.17.0. Extras: `cad` (SymPy 1.14.0 and z3-solver 4.13.3.0), `test` (the complete regression dependencies), `projection` (SymPy >=1.13,<2), and `algebraic` (z3-solver 4.13.3.0). Python 3.13 is recommended, as it is used by the configured CI and the original validation environment (Linux/Python 3.13.5). Physical supervision is Linux-specific. PyPI publication is not established by the provided materials.

## 4. Usage

Run the following commands from the `MOBS-Core-1.7.7/` directory after activating the environment.

```python
from mobs.engine import audit
from mobs.verify import verify_job

job = audit([["1/2", "1/2"], [1, 0], [0, 1]], [0, 1, 1],
            mode="full", threshold="2/5")
r = verify_job(job)["summary"]
print(r["risk"])          # [Fraction(1, 2), Fraction(1, 2)]
print(r["pair"])          # [Fraction(1, 3), Fraction(1, 3)]
print(r["excess"])        # [Fraction(1, 6), Fraction(1, 6)]
print(r["kappa"])         # 3
print(r["discordance"])   # certified
```

Minimal JSON input, saved as `input.json`:

```json
{"jobs":{"pom":{"kind":"audit","K":[["1/2","1/2"],[1,0],[0,1]],"g":[0,1,1],"mode":"full","threshold":"2/5"}}}
```

```bash
mkdir -p results
python -m mobs run input.json --out results/pom.json
python -m mobs verify results/pom.json
python -m mobs run examples/jobs.json --out results/jobs.json
python -m mobs audit examples/observations.csv --mode full --threshold 2/5 --out results/csv.json
```

| Command (`python -m mobs` or `mobs`) | Purpose |
| --- | --- |
| `run SOURCE --out OUT` | JSON jobs containing a `kind` field ([examples](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/examples)). |
| `audit SOURCE --out OUT` | CSV: `scenario_id,observation,target[,scale,weight]`. |
| `counts SOURCE --out OUT` | CSV: `scenario_id,cell,count`; target = largest relative frequency, distinct from `sampling`. |
| `selection SOURCE --out OUT` | [Contextual selection](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/examples/selection_obstruction.json). |
| `internal-cad`, `learned-internal-cad`, `minimax-internal-cad`, `internal-cad-routes` | Same `SOURCE --out OUT` format; internal acquisition, learning, synthesis, and instrumentation. |
| `verify SOURCE [--sha256 DIGEST]` | Recompute certificates and reports; optionally verify the hash. |
| `benchmark --out OUT` | Generate a new benchmark; do not overwrite the historical reference. |

The output contains `schema: "mobs-1.0"`, `metadata`, `jobs`, and `report`. Publishing commands require an output path that does not already exist; use new paths for each experiment. `python -m mobs.verify OUT` also verifies the bundle. Consult `--help` and the inputs in [examples/](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/examples).

## 5. CAD, persistence, and scheduling

CAD (*Cylindrical Algebraic Decomposition*) partitions real space into cells with sign information. The integral, partial, equational, and local routes have their own contracts and fallback strategies. The current infrastructure is cumulative:

| Version | Interface and behavior |
| --- | --- |
| 1.7 | `cad_checkpoint`: journal of completed operations across four routes. [Contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/CHECKPOINTS_CAD.md) |
| 1.7.1 | `cad_state`: explicit state (projection, lifting, roots, cells) for conventional integral/partial/equational CAD. [Contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ESTADO_ALGEBRICO_PERSISTENTE.md) |
| 1.7.2 | `cad_transfer`: sharing of roots, factors, and signs; migration of compatible prefixes. [Contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/REAPROVEITAMENTO_ESTADOS_CAD.md) |
| 1.7.3 | `cad_global_budget`: persistent serial logical-work budget. [Contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ORCAMENTO_GLOBAL_CAD.md) |
| 1.7.4 | `cad_atomic_budget`, `cad_supervisor`, `cad_adaptive_migration`: SQLite, Linux resource management, concurrency, and migration. [Contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/SUPERVISAO_MIGRACAO_CAD.md) |
| 1.7.7 | `cad_managed_workers`, `cad_hierarchical`: orphan and interrupted-slice recovery, opt-in cgroups v2, hierarchical tabular learning, and minimax synthesis. [Contract](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ESCALONAMENTO_HIERARQUICO_CAD.md) |

```bash
# Explicit checkpoint; repeat resume until phase=finished
python -m mobs.cad_state start examples/cad_state.json results/state.json --steps 3
python -m mobs.cad_state resume results/state.json --steps 100
python -m mobs.cad_state verify results/state.json
python -m mobs.cad_state certify results/state.json results/state-proof.json
python -m mobs.verify results/state-proof.json

# Logical budget of 40 units (control: 39 consumed, exhausted)
python -m mobs.cad_global_budget run examples/global_budget.json results/budget.json
python -m mobs.cad_global_budget verify results/budget.json
python -m mobs.cad_global_budget certify results/budget.json results/budget-proof.json

# Linux supervision
python -m mobs.cad_supervisor init results/cad-budget.db --work 1000 --memory 536870912 --workers 2 --cpu-total 120 --wall-total-ms 120000
```

For journal-based checkpoints, use `cad_checkpoint`, [cad_checkpoint.json](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/examples/cad_checkpoint.json), `--ops`, and `status=finished`. For transfers, consult `python -m mobs.cad_transfer --help`. Fast resume is provisional: use `--verify-prefix` and cold certification to establish reproducibility; `finished` may still mean inconclusive.

The transactional ledger distinguishes logical work, worker slots, reserved virtual memory, and CPU/time limits. `recover_orphans` uses inherited locks, releasing worker slots and memory after the lock holder exits, without refunding CPU or work. `recover_boundary` requires valid boundary and failure receipts and allows resume or migration of a compatible integral-to-partial prefix; it cannot recover an algebraic call in flight. Cgroups require a previously delegated Linux subtree, never the root group; `memory.max` limits accounted memory rather than pure RSS. Actual enforcement was blocked by a read-only mount (EROFS) during original validation.

**Hierarchical synthesis:** for instance $i$ and policy $j$ (macro-option and work slice), define the cost matrix

$$
M_{ij}=W_{ij}+\alpha A_{ij}+\beta C_{ij}+P(1-S_{ij}),
$$

where $W$ is logical work, $A$ counts actions, $C$ is the serialized byte count of paused checkpoints, and $S\in\{0,1\}$ indicates a conclusive result. For regret, subtract $\min_j M_{ij}$ from each row. For rational priors $p$ over instances and $q$ over policies, $\min_j\sum_i p_iM_{ij}$ and $\max_i\sum_jq_jM_{ij}$ are lower and upper bounds on $\min_q\max_i\sum_jq_jM_{ij}$. Equality certifies the catalog optimum. APIs: `costs`, `option`, `schedule_minimax`, `verify_schedule`, `learning`, and `execute_frozen`. Epsilon-greedy tabular Monte Carlo learning selects macro-strategies and slices from observable context; it does not establish convergence or physical runtime reduction. [API and examples](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ESCALONAMENTO_HIERARQUICO_CAD.md).

## 6. Certification and reproducibility

The architecture separates contracts, proposers, witnesses, and verifiers. The scalar checker uses only the standard library; algebraic extensions may require SymPy or other backends.

**Original validation of 1.7.7** ([report](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/release/artifacts/reports/release_validation_1.7.7.json), [evidence](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/release/evidence/hierarchical_1.7.7)):

| Metric | Count |
| --- | ---: |
| Reference jobs (inherited + new) | 1,794 (1,788 + 6) |
| Recorded certificates / exact certificates | 11,054 / 10,660 |
| Recorded kinds | 294 |
| Regression tests passed / new tests | 2,847 / 25 |

The source and wheel verification reports were recorded as byte-identical. The regret game over 6 instances and 16 policies closes at $12/7$, compared with $3$ for the best deterministic policy. The 6 frozen test episodes following 9 training episodes matched the partial/16 baseline (modeled cost 98), without demonstrating universal superiority. [Comparisons](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/release/evidence/hierarchical_1.7.7/comparison.json).

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=0
python3 -m mobs.release_audit .
python3 -m unittest discover -s tests -p test_cad_hierarchical.py -v
python3 -m unittest discover -s tests -v
python3 -m mobs.verify reference.json > results/reference-verification.json
python3 -m mobs.verify release/evidence/hierarchical_1.7.7/controls.json
python3 -S -m mobs.verify release/artifacts/reports/infeasibility_portable.json
python3 release/evidence/hierarchical_1.7.7/verify_physical.py release/evidence/hierarchical_1.7.7/physical_controls.json
```

Receipt replay verifies ledger consistency rather than authenticating physical events. The supplied CI workflow definition, when present in a checkout, is configured for Ubuntu/Python 3.13, tests, and controls, with full-reference replay via `workflow_dispatch`. Build a wheel with `python3 -m pip install build && python3 -m build --wheel`.

Historical release outputs are kept separately from the source tree: [reports and text outputs](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/release/artifacts/reports), [logs, stderr, and exit codes](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/release/artifacts/logs), and the [artifact index](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/release/artifacts/README.md). The project root retains only the four files required by the release audit contract: `reference.json`, `verification.json`, `wheel_verification.json`, and `SHA256SUMS`.

## 7. Repository structure and documentation

The following paths are relative to the repository's [MOBS-Core-1.7.7/](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7) subdirectory.

```text
mobs/           # 270 Python modules: contracts, solvers, verifiers
tests/          # 83 unittest modules
examples/       # 82 JSON examples, plus CSV and script
docs/           # 84 technical documents; historical READMEs at the project root
tools/          # validation/control scripts; root names are compatibility shims
release/        # release automation and frozen evidence
release/artifacts/
  reports/      # historical JSON and text reports
  logs/         # historical logs, stderr, and exit-code files
mobs/*_controls.py # reusable synthetic controls used by tests and examples
reference.json  # consolidated reference corpus
verification.json, wheel_verification.json, SHA256SUMS
release/artifacts/reports/infeasibility_portable.json
release/artifacts/reports/release_validation_1.7.7.json
pyproject.toml, .github/workflows/ci.yml
```

The current audit files remain at the project root because
`mobs.release_audit` uses those fixed paths. Historical JSON reports, text
outputs, logs, stderr, and exit codes are organized under `release/artifacts/`;
they are not production modules. New experiments should write to a fresh
directory under `release/evidence/`, `release/artifacts/`, or outside the
checkout rather than overwriting a historical artifact.

[Architecture](https://github.com/goldenluke/MOBS/blob/main/MOBS-Core-1.7.7/docs/ARQUITETURA.md) · [Complete documentation](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/docs) · [Examples](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/examples) · [Tests](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/tests) · [Evidence](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7/release/evidence) · [Version history](https://github.com/goldenluke/MOBS/tree/main/MOBS-Core-1.7.7).

### Foundational POM article

MOBS is grounded in the **Mathematical Theory of Minimax Obstruction Profiles
(POM)**, which formalizes how limited information and shared representations
bound the guarantees achievable by any admissible strategy. The project
repository is available at [goldenluke/POM](https://github.com/goldenluke/POM),
and the complete article can be read in the [PDF: *Teoria Matemática dos
Perfis de Obstrução Minimax*](https://github.com/goldenluke/POM/blob/main/Teoria%20Matem%C3%A1tica%20dos%20Perfis%20de%20Obstru%C3%A7%C3%A3o%20Minimax.pdf).

## 8. Scope and limitations

- Guarantees are conditional on the model, loss, policy class, uncertainty, and sampling assumptions. Benchmarks are synthetic; there is no external empirical validation or independent scientific review.
- Subset enumeration, policy trees, and CAD can grow exponentially or doubly exponentially. Resource limits may produce intervals or unknown results; failure to find a solution is not proof of infeasibility.
- The toolkit does not solve unrestricted general POMDPs or infinite games, nor establish automatic equivalence between risk, regret, average cost, or discounting.
- Learning and synthesis do not guarantee globally optimal policies or physical performance gains; logical work and modeled bytes are not CPU, RSS, I/O, or real time.
- Managed recovery assumes a trusted single Linux host, preserved locks, and absence of rollback. There is no live migration of atomic operations, validated real cgroup enforcement, or sandbox for hostile code.
- Algebraic replay is not equivalent to an external formal proof. No priority claim is made regarding the classical methods incorporated into the toolkit.

## 9. Contributing, publication, and citation

Contributions should specify contracts and assumptions, add positive, negative, and interval-valued controls, preserve the verification layer, and include tampering and regression tests. For issues, provide the version, environment, minimal input, command, and reproducible error.

**Author:** Lucas Amaral Dourado (POM and MOBS, as credited in the historical READMEs). Suggested citation, with no declared DOI:

```text
DOURADO, Lucas Amaral. MOBS — Minimax Obstruction Benchmark Suite.
Core 1.7.7. Mathematical research software, 2026.
https://github.com/goldenluke/MOBS
```

Report the version/commit, input, contract, and reproduced certificate when citing results.

## License

MOBS is distributed under the **PolyForm Noncommercial License 1.0.0**.
Personal, academic, public-research, educational, governmental, and other
noncommercial use is permitted under the license. Commercial use is not
granted by this repository and requires a separate paid license from the
copyright holder.

Copyright © 2026 Lucas Amaral Dourado.

See the [LICENSE](https://github.com/goldenluke/MOBS/blob/main/LICENSE) file at
the repository root and the [official PolyForm Noncommercial License
1.0.0](https://polyformproject.org/licenses/noncommercial/1.0.0) for the full
terms. Third-party dependencies and components remain subject to their
respective licenses.

---

**MOBS — the limits of information, demonstrated through models and certificates.**
