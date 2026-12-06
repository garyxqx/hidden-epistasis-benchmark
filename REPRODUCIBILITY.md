# Reproduction guide

Use Python with NumPy 2.3.3 and SciPy 1.16.2 for numerical work. Figure scripts also require Matplotlib. MD trajectory analysis uses AmberTools `cpptraj` and the inputs documented by the relevant script.

## Crossed acquisition and inference

Run this from the repository root with the companion supplement ZIP.

```bash
python analysis/reproduce_factorial_table.py /path/to/review_supplement.zip
```

The script reads the supplement's `factorial/` records and prints Markdown rows for fixed and agent-selected acquisition crossed with numerical and agent inference. The columns are probe MAE, cycle MAE, coverage, interval width, and interval score.

## Refit the controlled sweep

Extract the supplement into a directory. Run the following commands from that directory so the evaluator paths stored in the receipts resolve correctly. Set `REPO` to the absolute path of your local clone.

```bash
REPO=/path/to/hidden-epistasis-benchmark
python -m pip install -r cpu_refit/requirements.txt
OPENBLAS_NUM_THREADS=1 python "$REPO/analysis/refit_sweep.py" . sweep_refit.jsonl
python "$REPO/analysis/compare_primary.py" sweep_refit.jsonl
```

The refit runs 208 world-condition tasks. Use `--world C01-1` to run one world's tasks and write to a separate JSONL file. The refit writes one receipt per task and exits with status 1 if any receipt differs from its original within the comparison tolerance used by the script. Inspect the output JSONL and run the comparison command separately.

To recompute the primary summary from the packaged refit receipts, use:

```bash
python "$REPO/analysis/compare_primary.py" numerical_review/archived_refit.jsonl
```

The output reports archived and refitted mean and median changes, the number of positive world-level changes, and leave-one-pair-out medians.

## Atomistic follow-up

```bash
python analysis/md_replication_analysis.py --help
```

The MD analysis takes prepared systems and trajectories and writes per-frame and per-trajectory tables, four-genotype contrasts, and leave-one-trajectory-out diagnostics. See the [script](analysis/md_replication_analysis.py) for its input layout.

## GPT replay under the controlled coupling intervention

With Python 3.11+, set `SUPP` to the extracted supplement root and run the commands below from this repository. The offline commands verify packet hashes, recompute world-level contrasts in `paired.csv` in the records directory, check them independently, and report the paired summaries.

```bash
SWEEP="$SUPP/research_workflow/factorial/coupling_sweep"
RECORDS="$SUPP/icml2027/sweep_gpt"
python analysis/sweep_replay/run.py "$SUPP" new_runs --check-only
python analysis/sweep_replay/score.py "$RECORDS" "$SWEEP"
python analysis/sweep_replay/verify.py "$RECORDS" "$SWEEP" --results
python analysis/sweep_replay/report.py "$RECORDS"
```

For a new 32-session experiment, run `python analysis/sweep_replay/run.py "$SUPP" new_runs` with an authenticated local Codex CLI supporting the registered model and runner flags. Supply a new directory for the outputs. The runner shuffles session launch order with seed 1205 and preserves the recorded measurement order inside each packet. Use the new directory in place of `$RECORDS` for scoring.

Two additional offline analyses use the same extracted supplement. Run `python analysis/score_packet_ablation.py "$SUPP"` for the ten-world full-versus-filtered replay and `python analysis/paired_uncertainty.py "$SUPP"` for the mutation-pair resampling and leave-one-pair-out summaries.
