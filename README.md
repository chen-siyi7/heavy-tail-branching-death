# Cell death in a heavy-tailed branching process

This repository reproduces the numerical experiments in the second revision of *Fixed Cell Death and Annealed Moment Explosion in a Heavy-Tailed Branching Model of Secondary Tumors*. The experiments simulate the ancestral type-1 lineage and generate five figures, the data for three manuscript tables and the supplementary cutoff table, LaTeX table fragments, and numerical diagnostics.

## Reproduce the results

```sh
Rscript --vanilla run.R
```

The runner uses base R and the master seed `20260902`. Its default output directory is `results/reference/simulation_audit_output`. To choose a fresh output location, run `Rscript --vanilla run.R --output-dir NEW_DIRECTORY`. The reference run used R 4.4.1 on macOS. Figure generation requires Quartz on macOS or a working Cairo device on other systems.

- `simulation_audit.R` runs the numerical experiments and generates the manuscript outputs.
- `validate_finite_time.R` checks the finite-time count sampler and its precision limits.
- `validate_survival.R` checks the finite-interval exit calculation against a linear system and an individual-event simulation.

See the validation record for the reference checks. [Validation record](VALIDATION.md)
