# Validation for the second revision

The reference run used R 4.4.1 on macOS with master seed `20260902` and the Mersenne-Twister, Inversion, and Rejection generators. A fresh run reproduced 22 CSV and LaTeX outputs byte for byte. The drawing streams of all five plots matched. All 44 manuscript table rows and eight supplementary cutoff rows agreed with the reproduced outputs.

## Survival trajectories

The simulation follows the embedded birth-death chain. Critical and subcritical paths run to extinction. For positive-death supercritical draws, it stops at zero or an individual cutoff whose residual extinction probability is at most `5e-6` with 20,000 replicates. Exact finite-interval exits accelerate large excursions. The validation script checks the exit kernel against an independent linear system and compares individual-event and accelerated simulations.

For the eight positive-death settings, the paper bounds the chance of at least one false survival label in a batch by 4.22%. The largest sampled cutoff was 3,946,762 and the largest absolute standardized survival discrepancy rounded to 2.42.

## Finite-time counts

The finite-time validation checks the zero-inflated geometric sampler against analytic probabilities, including pure-birth, pure-death, static, zero-time, and near-critical cases. It also checks the precision and range limits documented in the supplement.
