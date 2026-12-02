# From Readout Prediction to Mechanism Recovery in Scientific Agents

## Research question

Can a scientific agent recover the energetic mechanism that generates its observations while also predicting observations it has not yet seen? The two objectives can diverge. In a two-state ensemble, independent shifts in free energy can produce nonadditive changes in a distance probe because the relationship between free energy and state occupancy is nonlinear.

## Evaluation design

The benchmark uses the open and closed structures of *E. coli* adenylate kinase to define a simulated ensemble. Mutation effects, pair couplings, and observations are synthetic. The assays expose noisy probe readings, regional displacements, and fluctuations. An optional distribution assay returns a binned sample from a probe's two-state mixture. Agents select experiments under a common credit limit and predict probe changes for withheld mutation combinations.

For continuous mechanism recovery, the target is the double-mutant cycle \(g_{AB}-g_A-g_B+g_{WT}\), where \(g\) is the closed-minus-open free energy in units of \(k_BT\). The evaluation reports absolute cycle error, interval coverage, and interval width alongside held-out probe error. A separate historical agent experiment asked for binary coupling probabilities.

## Main results

| Experiment | Result |
|---|---|
| Independent observation ablation, 40 worlds | Adding downweighted structural and flexibility measurements reduced absolute cycle error by a median within-world difference of 0.036 \(k_BT\) relative to probes alone. Multistart interval coverage was 34/40 with downweighting, 36/40 with probes alone, and 20/40 at unit auxiliary weight. |
| Balanced mechanism stress test, 10 mutation pairs | On the ten sizeable cycles, median absolute errors were 0.453, 0.053, and 2.680 \(k_BT\) for probe-only, downweighted, and unit-weight numerical fits. The corresponding intervals covered 9/10, 9/10, and 1/10 cases. The unstratified validation batch had five sizeable cycles and favored the probe-only fit on that subset. |
| Independent assay-policy comparison, 40 worlds | At a 35-credit limit and a 4-credit distribution assay price, adaptive acquisition had 0.057 \(k_BT\) higher mean error than adaptive cheap-only measurement and 0.008 \(k_BT\) higher mean error than schedule replay. Both 95% block-bootstrap intervals included zero. |
| Fixed numerical baseline for the joint task, 20 worlds | On the ten sizeable cycles, the baseline's median held-out probe error was 1.195 Å and its median cycle error was 0.104 \(k_BT\). Its 90% working intervals covered 8/10 of those cycles. |

## Supporting analyses and scope

Two open-start explicit-solvent molecular dynamics trajectories inform the scale of open-side probe fluctuations. The closed-side emission widths in the simulator remain scenario parameters. A masked ESM-2 analysis compares a sequence prior with known reference geometry. On the development worlds, the tested sequence ranking and equal-rank combination showed no consistent improvement over distance alone.

The current results characterize inference in a controlled simulation for one protein. The continuous mechanism results above are from numerical estimators. Two manually relayed Codex runs tested the joint interface on a development world with a nearly zero cycle. A controlled model-agent comparison on the balanced cohort is a separate outstanding experiment.
