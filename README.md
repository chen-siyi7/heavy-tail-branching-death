# Cell death in a heavy-tailed branching process

This repository reproduces the numerical experiments in the second revision of *Fixed Cell Death and Annealed Moment Explosion in a Heavy-Tailed Branching Model of Secondary Tumors*. 
## Reproduce the results

```sh
Rscript --vanilla run.R
```

The runner uses base R and the master seed `20260902`. Its default output directory is `results/reference/simulation_audit_output`. To choose a fresh output location, run `Rscript --vanilla run.R --output-dir NEW_DIRECTORY`. 
- `simulation_audit.R` runs the numerical experiments and generates the manuscript outputs.
- `validate_finite_time.R` checks the finite-time count sampler and its precision limits.
- `validate_survival.R` checks the finite-interval exit calculation against a linear system and an individual-event simulation.
