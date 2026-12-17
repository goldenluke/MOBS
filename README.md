# Minimax Obstruction Benchmark Suite

A research infrastructure for minimax obstructions, the limits of information representation, and certified computational optimization.

MOBS Core investigates a fundamental question: **what limitations arise when different problems must be solved using a shared representation, set of resources, or strategy?**

The project combines game theory, robust optimization, mathematical programming, statistical inference, and computational algebraic geometry. Its infrastructure supports the quantification of incompatibilities, the identification of obstruction witnesses, the synthesis of minimax strategies, and the verification of bounds through reproducible mathematical certificates.

The 1.7 series extends this investigation to the solving process itself: solvers can persist states, share algebraic knowledge, compete for resources within a global budget, and learn scheduling policies.

> **Scientific status:** experimental research software. Certification of an instance under stated assumptions does not imply population-level validation, general performance superiority, or suitability for safety-critical applications.

## Table of contents

- [Mathematical foundations](#mathematical-foundations)
- [MOBS Core capabilities](#mobs-core-capabilities)
- [Architecture](#architecture)
- [What's new in version 1.7.7](#whats-new-in-version-177)
- [Installation](#installation)
- [Getting started](#getting-started)
- [Policy synthesis and checkpoints](#policy-synthesis-and-checkpoints)
- [Validation and reproducibility](#validation-and-reproducibility)
- [Applications and research directions](#applications-and-research-directions)
- [Repository structure](#repository-structure)
- [Limitations and roadmap](#limitations-and-roadmap)
- [Citation and contributions](#citation-and-contributions)
- [License](#license)

## Mathematical foundations

Consider a finite set of contexts $I$, a stochastic representation $K$ over an alphabet $X$, scalar targets $g_i$, and positive scales $s_i$. For a shared decoder $a$, the loss in context $i$ is

$$
L_i(a)=\sum_{x\in X} K_{ix}\frac{|a_x-g_i|}{s_i}.
$$

The minimax risk of a nonempty subfamily $J\subseteq I$ is

$$
S_J=\min_a\max_{i\in J} L_i(a).
$$

The **minimax obstruction profile** describes how this risk evolves with subfamily cardinality:

$$
\mathfrak O_k=\max_{1\leq |J|\leq k}S_J.
$$

Two central quantities are the collective excess and the critical order:

$$
\Delta_{\mathrm{col}}=S_I-\mathfrak O_2,
\qquad
\kappa_{\mathrm{obs}}=\min\{k:\mathfrak O_k=S_I\}.
$$

The collective excess measures the portion of global incompatibility that an exclusively pairwise analysis cannot capture. The critical order identifies the smallest subfamily size required to attain the global risk. When the bounds do not coincide, MOBS retains intervals rather than incorrectly reporting exact values.

### Primal–dual certification

A numerical solver may propose a decoder or a strategy, but its validity is assessed separately. For the scalar core, an adversarial prior provides a lower bound $D(\lambda)$, and a decoder provides an upper bound $U(a)$:

$$
D(\lambda)\leq S_J\leq U(a).
$$

When both bounds coincide in rational arithmetic, an exact certificate is obtained. Additional algebraic and statistical contracts have their own assumptions and verifiers. A certified equality for a finite game does not establish optimality outside that game.

See the [mathematical contract of the core](docs/NUCLEO.md) and the [architecture](docs/ARQUITETURA.md).

## MOBS Core capabilities

| Domain | Research capabilities |
|---|---|
| Minimax profiles | Global risk, cardinality profiles, witnesses, collective excess, and critical order |
| Representations and capacity | Stochastic encoders, vector-valued losses, shared capacity, multifunctional representations, and budget-constrained optimization |
| Combinatorial structures | Representation selection, decompositions, treewidth, bounds, and certified search |
| Uncertainty | Conditional kernels, robustness, divergences, couplings, and ambiguity sets |
| Dynamics and decision-making | Adaptive policies, finite and infinite horizons under specific contracts, regret, CVaR, and controllers |
| Inference | Confidence bounds, unknown kernels, adaptive acquisition, and confidence sequences valid under adaptive stopping |
| Algebraic geometry | Quantifier elimination, semialgebraic decision problems, and full, partial, equational, and local CAD engines |
| Solver selection | Contexts, information acquisition, internal policy learning, and minimax synthesis |
| Resumable execution | Persistent states, checkpoints, algebraic primitive banks, and compatible prefix transfer |
| Supervision and scheduling | Concurrent atomic budgets, Linux process supervision, reservation recovery, and hierarchical learning |

Each extension has its own scope. The existence of a module does not imply that it solves the unrestricted version of the corresponding problem. The documents in [`docs/`](docs/) specify these contracts.

## Architecture

```mermaid
flowchart TD
    A[Problem and representation] --> B[Minimax profiles and optimization]
    B --> C[Numerical or algebraic proposal]
    C --> D[Certificate verification]
    A --> E[CAD scheduler]
    E --> F[Global budget and supervisor]
    F --> G[Full CAD]
    F --> H[Partial CAD]
    F --> I[Equational CAD]
    F --> J[Local CAD]
    G --> K[Persistent states and primitive bank]
    H --> K
    I --> K
    J --> K
    K --> E
    K --> D
    D --> L[Report: exact, bounded, or inconclusive]
```

The learning layer guides admissible choices; it does not replace the algebraic obligations of projection and lifting. The supervisor controls resources, while mathematical verification reproduces results under the relevant job contract.

## What's new in version 1.7.7

This release consolidates the resource supervision, hierarchical scheduling, and checkpoint optimization developments initiated in the 1.7 series.

| Feature | Status in 1.7.7 |
|---|---|
| Checkpoints and inter-engine transfer | Available, subject to structural compatibility |
| Shared atomic logical budget | Implemented and tested |
| CPU, virtual address space, and deadline limits | Linux supervision implemented |
| Orphaned reservation recovery | Tested with supervisor failure and a surviving child process |
| Cgroups v2 | Experimental; actual enforcement not tested |
| Interrupted execution-slice recovery | From the last persisted boundary |
| Hierarchical learning | Two-level, tabular, updated between episodes |
| Minimax scheduling synthesis | Certified over a finite catalog |
| Checkpoint cost optimization | Certified for the declared cost function |

The loss function of a scheduling policy may combine logical work $W$, scheduling actions $A$, serialized bytes $D$, and a completion indicator $S$:

$$
L_i(\pi)=W_i(\pi)+\alpha A_i(\pi)+\beta D_i(\pi)+P(1-S_i(\pi)).
$$

The synthesis computes the best mixture of policies in the catalog against the worst declared instance. The modeled cost is not equivalent to physical runtime, energy consumption, or measured I/O.

**Results from the release controls:**

- Game with six problems and 16 policies: optimal worst-case expected regret of $12/7$, versus $3$ for the best deterministic policy in the catalog (a 42.86% reduction).
- Checkpoint cost control: rational optimum of $921/50$ (18.42 units) among four candidate policies.
- Hierarchical learning: nine training problems, six held-out test problems, and 38 lower-level decisions across episodes; all 15 episodes were conclusive.
- Held-out test: modeled cost of 98 for the learned policy, 98 for fixed-slice partial CAD, and approximately 135.19 for the adaptive reference heuristic. **No superiority over the best fixed baseline was demonstrated.**

Details: [hierarchical scheduling](docs/ESCALONAMENTO_HIERARQUICO_CAD.md), [controls and evidence](release/evidence/hierarchical_1.7.7/), and the [release report](release_validation_1.7.7.json).

## Installation

Requirements: Python 3.11 or later (according to project metadata), with compatible dependency versions. The 1.7.7 audit used Python 3.13.5 on Linux, NumPy 2.3.5, SciPy 1.17.0, and SymPy 1.14.0. For reproducibility, prefer this environment.

```bash
git clone https://github.com/goldenluke/MOBS.git
cd MOBS
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install '.[cad]'
```

To install only the core, use `python -m pip install .`. The optional `algebraic` extra installs Z3; `cad` installs SymPy. Physical process supervision requires Linux and `prlimit`; cgroups v2 requires a previously delegated subtree with the memory controller enabled. Administrative privileges are not required for the mathematical core.

```bash
mobs --help
```

## Getting started

Run the examples from the repository root. Output files must be new: the certificate publisher does not overwrite existing files.

### 1. Compute and verify profiles

```bash
python -m mobs.cli run examples/jobs.json --out /tmp/mobs-profiles.json
python -m mobs.verify /tmp/mobs-profiles.json
```

The example includes a profile audit, temporal compatibility, and inference from counts.

### 2. Audit obstructions in strategy selection

```bash
python -m mobs.cli selection examples/selection_obstruction.json --out /tmp/mobs-selection.json
python -m mobs.verify /tmp/mobs-selection.json
```

The JSON input describes contexts, losses, and kernels. For example, the following job represents two problems that are indistinguishable to the selector but have different optimal actions:

```json
{
  "jobs": {
    "pair": {
      "kind": "selection_obstruction_partition",
      "contexts": ["same", "same"],
      "losses": [[0, 1], [1, 0]]
    }
  }
}
```

Each problem can be solved individually with zero loss. A selector that receives only the shared context faces a minimax regret of 1/2 when randomizing equally between the two actions.

### 3. Sequential inference and robust acquisition

```bash
python -m mobs.cli selection examples/selection_anytime.json --out /tmp/mobs-anytime.json
python -m mobs.verify /tmp/mobs-anytime.json
```

Other examples: [`robust_sequential.json`](examples/robust_sequential.json) and [`controlled_acquisition.json`](examples/controlled_acquisition.json). See [anytime-valid inference](docs/INFERENCIA_SEQUENCIAL_ANYTIME.md) for the assumptions underlying statistical validity.

## Policy synthesis and checkpoints

### Explicit CAD state resumption

```bash
python -m mobs.cad_state start examples/cad_state.json /tmp/mobs-state.json --steps 3
python -m mobs.cad_state resume /tmp/mobs-state.json --steps 5
# Repeat resume until state.phase = finished.
python -m mobs.cad_state verify /tmp/mobs-state.json
python -m mobs.cad_state certify /tmp/mobs-state.json /tmp/mobs-state-proof.json
python -m mobs.verify /tmp/mobs-state-proof.json
```

Explicit state persistence covers conventional full, partial, and equational routes. Local CAD and instrumented routes use journal-based checkpoints. See [explicit state persistence](docs/ESTADO_ALGEBRICO_PERSISTENTE.md) and [checkpoints](docs/CHECKPOINTS_CAD.md).

### Minimax synthesis accounting for persistence costs

```python
from mobs.cad_checkpoint import checkpoint_model
from mobs.cad_hierarchical import costs, option, schedule_minimax, verify_schedule

# Each instance contains the route models for the same formula.
# Minimal API demonstration, not a performance benchmark.
formula = {"op": "true"}
instances = [[
    checkpoint_model(dimension=1, formula=formula, route="integral"),
    checkpoint_model(dimension=1, formula=formula, route="partial"),
]]
options = [option(["integral", "partial"]), option(["partial", "integral"])]

job = schedule_minimax(
    instances, options, [1, 4, 16],
    max_work=150,
    cost=costs(action=1, byte="1/1000", failure=1000),
    regret=True,
)
print(verify_schedule(job))
```

For nontrivial controls, use the [1.7.7 evidence](release/evidence/hierarchical_1.7.7/). The learned policy can be frozen and applied to new instances with `execute_frozen`.

### Supervision and shared budgets

```bash
python -m mobs.cad_supervisor init /tmp/mobs-budget.db \
    --work 1000 --memory 536870912 --workers 2 \
    --cpu-total 120 --wall-total-ms 120000
```

The memory specified in this command is a virtual address space reservation, not an aggregate RSS limit. Managed worker admission and reservation recovery follow the [supervision](docs/SUPERVISAO_MIGRACAO_CAD.md) and [hierarchical scheduling](docs/ESCALONAMENTO_HIERARQUICO_CAD.md) contracts.

## Validation and reproducibility

### Recorded audit of the 1.7.7 scientific distribution

| Metric | Result |
|---|---:|
| Python modules | 268 |
| Tests passed | 2,847 |
| Reference jobs | 1,794 |
| Problem categories | 294 |
| Certification records | 11,054 |
| Records classified as exact | 10,660 |
| Non-exact records | 394 |
| Preserved inherited jobs | 1,788 |
| Audited files in the full distribution | 1,725 |

The consolidated reference was reproduced from both source code and the wheel, with byte-for-byte identical reports. These figures refer to the original distribution audit, not a remote CI result. After reorganizing the repository for GitHub, the 25 release-specific tests and six new jobs were rerun, but not the full regression suite.

### Local reproduction

```bash
python release/check_repository.py
python -m unittest discover -s tests -v
python -m mobs.verify reference.json
```

To verify only the new controls:

```bash
python -m unittest discover -s tests -p test_cad_hierarchical.py -v
python -m mobs.verify release/evidence/hierarchical_1.7.7/controls.json
```

The CI configuration is available in [`.github/workflows/ci.yml`](.github/workflows/ci.yml). Full reference reproduction can also be triggered manually through the workflow. The existence of a workflow does not establish that it has already run on GitHub.

Reference files:

| File | Purpose |
|---|---|
| [`reference.json`](reference.json) | Consolidated jobs and certificates |
| [`verification.json`](verification.json) | Source-code reproduction report |
| [`wheel_verification.json`](wheel_verification.json) | Wheel reproduction report |
| [`release_validation_1.7.7.json`](release_validation_1.7.7.json) | Environment, regression, controls, and limitations |
| [`release/preserved_files.json`](release/preserved_files.json) | Manifest of preserved original files |
| [`release/original_release.json`](release/original_release.json) | Identification of the full scientific distribution |

The integrity manifest verifies byte identity. Mathematical verifiers examine certificates; the two mechanisms serve different purposes. Synthetic results are not a substitute for external replication.

## Applications and research directions

MOBS Core is a general-purpose research infrastructure with potential applications across multiple fields:

| Field | Research question |
|---|---|
| Medicine and computational health | How much informational risk is introduced by compact clinical representations or sensor selection? |
| Epidemiology | Is an aggregate representation sufficient to distinguish relevant epidemiological scenarios? |
| Computational neuroscience | Does functional information remain recoverable under a shared interpretation across phases and contexts? |
| Artificial intelligence | What incompatibilities arise from latent representations, quantization, or shared capacity? |
| Robotics and control | Which observation and action strategies reduce worst-case risk under resource constraints? |
| Scientific computing | How can solvers be selected, persisted, migrated, and scheduled with verifiable guarantees? |

These are research directions, not validated clinical products or guarantees of operational utility. Each application requires its own assumptions, data, comparators, and evaluation.

## Repository structure

```text
MOBS/
├── mobs/                         # Core, engines, and verifiers
├── tests/                        # Unit tests and regression tests
├── examples/                     # Sample inputs and demonstrations
├── docs/                         # Mathematical contracts and guides
│   └── history/                  # Historical READMEs
├── research/
│   └── legacy/                   # Earlier experiments
├── release/
│   ├── evidence/                 # Controls, certificates, and logs
│   ├── history/                  # Previous release validations
│   ├── check_repository.py       # Preserved-file verification
│   ├── preserved_files.json
│   └── original_release.json
├── .github/workflows/ci.yml
├── .gitignore
├── .gitattributes
├── pyproject.toml
├── requirements.txt
├── reference.json
├── verification.json
├── wheel_verification.json
├── release_validation_1.7.7.json
├── LICENSE
└── README.md
```

The GitHub-ready tree avoids large historical duplicates and build artifacts. The full scientific distribution remains separate. See [GitHub publication](docs/PUBLICACAO_GITHUB.md) for reproducing historical experiments that still depend on the original layout.

### Selected technical documentation

| Topic | Document |
|---|---|
| Minimax core | [NUCLEO.md](docs/NUCLEO.md) |
| Architecture | [ARQUITETURA.md](docs/ARQUITETURA.md) |
| Capacity and adaptive profiles | [PERFIS_ADAPTATIVOS.md](docs/PERFIS_ADAPTATIVOS.md) |
| Robust acquisition | [SINTESE_ROBUSTA_SEQUENCIAL.md](docs/SINTESE_ROBUSTA_SEQUENCIAL.md) |
| Controlled acquisition | [AQUISICAO_CONTROLADA_SEQUENCIAL.md](docs/AQUISICAO_CONTROLADA_SEQUENCIAL.md) |
| Inference under adaptive stopping | [INFERENCIA_SEQUENCIAL_ANYTIME.md](docs/INFERENCIA_SEQUENCIAL_ANYTIME.md) |
| Quantifier elimination | [ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md](docs/ELIMINACAO_QUANTIFICADORES_CAD_PROPRIA.md) |
| Internal policy synthesis | [SINTESE_MINIMAX_POLITICA_INTERNA_CAD.md](docs/SINTESE_MINIMAX_POLITICA_INTERNA_CAD.md) |
| Equational and local CAD | [INSTRUMENTACAO_CAD_EQUACIONAL_LOCAL.md](docs/INSTRUMENTACAO_CAD_EQUACIONAL_LOCAL.md) |
| Algebraic state sharing | [REAPROVEITAMENTO_ESTADOS_CAD.md](docs/REAPROVEITAMENTO_ESTADOS_CAD.md) |
| Global budget | [ORCAMENTO_GLOBAL_CAD.md](docs/ORCAMENTO_GLOBAL_CAD.md) |
| Supervision and migration | [SUPERVISAO_MIGRACAO_CAD.md](docs/SUPERVISAO_MIGRACAO_CAD.md) |
| Hierarchical scheduling | [ESCALONAMENTO_HIERARQUICO_CAD.md](docs/ESCALONAMENTO_HIERARQUICO_CAD.md) |

## Limitations and roadmap

- **Scalability:** enumeration of subsets, policies, or decompositions may grow exponentially; not all problems admit exact certificates within the available budget.
- **Cgroups:** actual group creation was blocked by a read-only mount in the audited environment. `memory.max` does not measure RSS alone; supervision does not provide hard real-time guarantees.
- **Persistence and migration:** live transfer of atomic algebraic calls is not supported; unpersisted work may need to be recomputed.
- **Concurrency:** the ledger assumes trusted workers on a single Linux host; it does not protect against deliberate storage rollback.
- **Learning:** no general guarantee of convergence, sublinear regret, or performance superiority; hierarchical training still uses logical costs rather than physical telemetry.
- **Certification:** scheduling synthesis is optimal only within the declared catalog when the bounds coincide. A certificate of penalized loss does not establish algebraic completion for every instance.
- **Validation:** no independent external replication has been conducted; Z3 was not installed in the 1.7.7 audit environment.

Future directions include actual cgroups validation in a delegated environment, resumable decomposition of algebraic operations, within-episode learning, synthesis of sequential policies with memory, column generation, and evaluation on external benchmarks with physical costs.

## License

MOBS Core is released under the [MIT License](LICENSE). Use, copying, modification, and redistribution of the software, including for commercial purposes, are permitted provided that the copyright notice and license text are preserved in copies or substantial portions of the software. The software is provided without warranty. Third-party dependencies and materials remain subject to their respective licenses.

Copyright © 2026 Lucas Amaral Dourado.

