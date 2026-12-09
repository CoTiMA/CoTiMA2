# Binary latent-process identification pilot — 27 October 2026

## Design

Ryzen, four Julia threads; CoTiMA2 0.14.33 native ctsem adapter, ctsem 57a9758d. Forty-eight ML fits used 100 or 400 people, eight irregular waves, balanced or rare binary outcomes, three simulated datasets per condition, free or fixed binary-process diffusion, and CINT or MANIFESTMEANS. There were no person/study random effects or cross-lag effects. The independent continuous process was included to reproduce a mixed binary/continuous model, not to anchor the binary latent scale.

The generating binary-process drift was -0.6, diffusion variance Q was 1, and latent mean was zero. The observation was Bernoulli(logistic(z + mu)), with mu=0 or -2.5. Rare-outcome datasets had observed prevalence 7.5–10.5%. Initial states were drawn from the generating stationary distribution, but fitted initial variances and the binary initial mean were free: stationarity was not imposed on the fitted models. ML used no priors.

CINT and MANIFESTMEANS models were paired by shifting the latent process. For scalar drift a and measurement intercept mu, CINT=-a*mu, while the initial latent mean is shifted by mu. Starting likelihoods were checked before every paired fit. The fixed-Q condition fixes the diffusion to its known generating value; it is an oracle diagnostic, not a recommendation to fix an arbitrary diffusion or stationary variance to 1 in real data.

## Findings

- All 48 runs completed and reported optimizer convergence. Ten runs nevertheless emitted identification and/or transform-saturation warnings.
- Free diffusion frequently produced estimates close to zero or extremely large, with unstable or unavailable uncertainty. With 100 people, individual diffusion-variance estimates exceeded three million. This is a flag for model/likelihood-geometry investigation, not a credible substantive estimate.
- Larger samples and fixing Q at the truth helped in some conditions, without guaranteeing recovery. For the three balanced datasets with 400 people, median drift estimates were about -0.343 with free Q and -0.613 with fixed Q (truth -0.6). With rare outcomes the corresponding CINT medians were about -0.778 and -0.825. Only three replicates per condition were used: these medians do not estimate general bias or establish a universal ranking.
- Twenty-two of the 24 paired final likelihoods agreed within 0.001. Two free-Q pairs with 100 people reached distinct local solutions, with likelihood gaps about 15.1 and 53.9, despite convergence flags.
- Four targeted cross-parameterization checks mapped both discrepant pairs in both directions. Likelihoods at transferred parameters agreed within 8e-11. Subsequent optimizations with carefulfit enabled stayed near their transferred solutions. Both solution families therefore exist in both parameterizations; switching the intercept alone does not remove the problem.

## Interpretation and limits

The tests demonstrate practical estimation problems in these small binary panels. They do not prove that latent diffusion is structurally unidentified for all binary continuous-time models, and they do not isolate statistical weak identification from numerical likelihood approximation in extreme-variance regions. Inspect profiles, boundary behavior and independent likelihood accuracy before interpreting such solutions. Larger latent variance can also create difficult likelihood geometry despite small gradients.

The native helper used was .ctmaInitCtsemJuliaStudyFit(), which isolates model estimation through the CoTiMA2 adapter. The prior public ctmaPrep -> ctmaInit -> ctmaFit test separately covers public model construction. This pilot is not an end-to-end validation of every public intercept argument.

Standard errors in comparison.csv are delta-method calculations from the raw Hessian covariance. They must not override native identification warnings; a fixed Q has conditional zero uncertainty because it was supplied, not because it was estimated precisely. Three replications do not support CI coverage claims.

## Practical recommendations

1. Keep a free binary intercept (CINT or MANIFESTMEANS) appropriate to the model and avoid estimating redundant location parameters without constraints.
2. Check identification, transform saturation, parameter magnitude and substantively distinct starting solutions alongside optimizer convergence.
3. Treat fixed diffusion as an explicit modelling/scale assumption and conduct sensitivity analyses over defensible values. Fixing the true Q in this simulation does not supply that value for an application.
4. Do not silently fix diffusion or automatically switch CINT to MANIFESTMEANS based on this pilot.
5. A useful next diagnostic is likelihood profiling and independent numerical verification of the extreme-Q solutions before adding an automated fitting remedy.

No package implementation or default was changed. Data, 48 fit objects, comparison.csv, paired-comparison.csv, crosschecks.rds and logs are retained on Ryzen at /home/cdormann/SynologyDrive/R/CoTiMA2-Benchmark/binary-identification-20261027.
