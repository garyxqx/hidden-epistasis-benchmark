# Hidden Epistasis Benchmark

**How does measurement choice affect free-energy inference?**

Hidden Epistasis Benchmark uses a two-state simulator based on adenylate kinase to study how scientific agents choose experiments and infer mutation interactions. A run produces two scores: accuracy on withheld structural measurements and accuracy on a measurable double-mutant free-energy cycle. These targets are scored separately against simulator truth.

[Start with the reproduction guide](REPRODUCIBILITY.md) · [Read the research overview](RESEARCH_OVERVIEW.md)

```mermaid
flowchart LR
    W["Two-state simulator"] --> A["Fixed or agent-selected assays"]
    A --> P["Frozen observation packet"]
    P --> N["Numerical inference"]
    P --> L["Fresh agent inference"]
    N --> E["Evaluator"]
    L --> E
    W -. "Simulator truth" .-> E
    E --> S["Structure prediction · Cycle error · Interval quality"]
```

## What the benchmark measures

| Task | Input | Evaluation |
| --- | --- | --- |
| **Experiment selection** | Public reference structures and a measurement budget | Assays purchased and observations collected |
| **Structural prediction** | A frozen record of structure, flexibility, and distribution assays | MAE on withheld probe changes |
| **Energy inference** | The same record and a specified double-mutant cycle | Cycle error, finite interval yield, coverage, and interval score |

Fixed and agent-selected acquisition each produce one observation record per world. The numerical estimator and a fresh agent session receive the same record for that acquisition condition. This crossed design tests how the usefulness of a measurement record depends on the inference method.

## Reproduce an analysis

With a companion review supplement ZIP available locally, generate the four acquisition-by-inference rows for the sizeable-cycle cohort:

```bash
python -m pip install 'numpy==2.3.3' 'scipy==1.16.2'
python analysis/reproduce_factorial_table.py /path/to/review_supplement.zip
```

| Entry point | What it does |
| --- | --- |
| [Crossed comparison](analysis/reproduce_factorial_table.py) | Recomputes the four cells from the supplement |
| [Observation-based refit](analysis/refit_sweep.py) | Fits pooled, offset, and filtered models to frozen sweep packets |
| [Primary contrast](analysis/compare_primary.py) | Compares archived and refitted error changes across paired worlds |
| [MD replication analysis](analysis/md_replication_analysis.py) | Summarizes finite-window distance contrasts and trajectory sensitivity |

The [reproduction guide](REPRODUCIBILITY.md) lists expected inputs, outputs, and commands. Observation archives and trajectories are separate inputs. The energetic targets are synthetic. The atomistic follow-up measures finite-window structural contrasts in a separate protocol.

## Related benchmarks

[DiscoveryWorld](https://github.com/allenai/discoveryworld) provides interactive scientific discovery tasks. [CLRS](https://github.com/google-deepmind/clrs) benchmarks algorithmic reasoning with generated tasks.
