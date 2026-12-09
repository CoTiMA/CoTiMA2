# Distributed ML in CoTiMA2: API alignment note for ctsem 4.0.0

**For Charlie — CoTiMA2 0.14.60, 13 November 2026**

Hi Charlie,

We have added experimental multi-computer maximum-likelihood estimation to CoTiMA2. If you add similar support to ctsem, could we align the argument names and semantics below? The aim is to let CoTiMA forward one execution plan to ctsem without another user-facing API migration. This note describes our implementation; the proposed ctsem compatibility contract is a suggestion, not an existing ctsem feature.

## 1. One fitting argument: `compute = NULL`

`ctmaFit()`, `ctmaInit()` and `ctmaJuliaFit()` accept `compute`. `NULL` preserves the existing execution path. The plan separates execution resources from statistical model arguments and optimizer settings.

These are the actual constructor signatures in 0.14.60:

```r
ctmaCompute(
  workers = c(local = 1L), threads = 1L,
  local = NULL, remote = NULL,
  tasks = c("auto", "likelihood", "starts"),
  tunnel = "ssh", reconnect = TRUE, checkpoint = TRUE,
  execution = c("foreground", "background"),
  coordinator = NULL, retries = 1L, directory = NULL
)

ctmaHost(
  host, user = NULL, workers = 1L, port = 22L,
  authentication = c("auto", "ask"), julia = "julia",
  project = NULL, directory = "~/CoTiMA2-Benchmark",
  rscript = "Rscript", depot = NULL, threads = NULL
)
```

Vector defaults denote choices; the first is the default.

| Argument | Meaning to preserve |
|---|---|
| `workers` | Named worker counts in a plan, or one process count in a host profile. Workers are Julia processes. |
| `threads` | Threads per worker. A host value overrides the plan default; `NULL` on a host inherits it. BLAS is limited to one thread. |
| `local` | Optional override of the submitting host's worker count; zero allows remote-only computation. |
| `remote` | One host profile or a list of profiles. Multiple external hosts are supported. |
| `tasks` | `"likelihood"`: one shared optimization; `"starts"`: independent starts. `"auto"` currently means `"starts"`, not adaptive scheduling. |
| `coordinator` | Host profile owning a remote background fitting process. With `NULL`, coordination stays local. It is not an additional worker allocation. |
| `execution` | `"foreground"` returns the ordinary fit; `"background"` returns a persistent job handle through `ctmaFit()`/`ctmaInit()`. |
| `tunnel` | Currently only `"ssh"`; this describes transport, not job persistence. |
| `reconnect`, `retries` | Retry detected worker/connection failures, with `retries` counting additional attempts. Do not silently retry statistical/model errors. |
| `checkpoint` | Save recoverable optimization state; not a promise of exact continuation. |
| `directory` | Plan: local cache/job root. Host: remote working root. |
| `host`, `user`, `port` | SSH alias/hostname/IP, optional username, SSH port. |
| `authentication` | `"auto"` uses existing SSH configuration/keys; `"ask"` requests interactive authentication. No password argument. |
| `julia`, `project`, `depot`, `rscript` | Remote executable, Julia dependency project, optional Julia depot path, and Rscript executable. |

The count vector is normalized into `local` and `remote`; it is not stored as a separate `workers` field in the resulting plan. Plans and host profiles are ordinary lists with S3 classes `ctmaCompute` and `ctmaHost`. Named profiles can be resolved through `options(cotima.hosts = ...)`.

## 2. Example: two compute hosts, laptop only submits

```r
h1 <- ctmaHost("studio1", user = "myuser", workers = 8, threads = 1)
h2 <- ctmaHost("studio2", user = "myuser", workers = 8, threads = 1)

plan <- ctmaCompute(
  local = 0, remote = list(h1, h2), coordinator = h1,
  tasks = "likelihood", execution = "background"
)

options(cotima.source = "/path/to/CoTiMA2-source")
job <- ctmaFit(ctmaInitFit = init, allInvModel = TRUE,
               backend = "ctsemjulia", coresToUse = 2, compute = plan)
saveRDS(job, "job.rds")

# Later, possibly in a new R session:
job <- readRDS("job.rds")
ctmaJobStatus(job)
fit <- ctmaCollect(job)  # requires completed status
# ctmaResume(job)       # after a confirmed interruption/failure
```

Remote background submission requires `local = 0`. On h1, its own entry becomes local workers; h2 stays remote. Each host's thread budget must survive this relocation unchanged. h1 must independently authenticate to h2. After successful submission, the laptop can disconnect; the compute hosts must remain active.

## 3. Implementation behind the API

- **Julia workers:** `Distributed.addprocs()`, SSH tunnels and `topology = :master_worker`. Startup verifies matching Julia versions and backend source hashes. Only workers and SSH masters owned by this invocation are cleaned up.
- **Shared optimization:** partition independent subjects across workers. Each worker caches prepared data and returns its negative log-likelihood contribution and ForwardDiff gradient at the same parameter vector. Submit calls concurrently, collect and sum on the coordinator, then update one central L-BFGS optimization. Currently each worker receives the full data object but evaluates its assigned subjects; this is not memory sharding.
- **Independent starts:** a worker-pool scheduler runs separate starts with reproducible seeds and per-start checkpoints. This is conceptually a parallel map; the current implementation uses asynchronous remote calls and a channel, rather than `pmap()` directly. Select a converged solution; fail if none converges.
- **Resource ownership:** `compute` owns worker/thread settings. Conflicting explicit backend parallel controls are rejected in the public wrapper. `coresToUse = 1` in the example controls the surrounding R workflow, not the remote worker total. Worker counts are resource budgets, not CPU affinity.
- **Background jobs:** remote R runs under tmux, local background R uses callr. A Git source snapshot is installed into a job-specific library. Serialized inputs, atomic status/results and a saved job handle permit later collection without the submitting session. This is orchestration outside the optimizer; `ctmaJuliaFit()` itself is not the background submission entry point.
- **Recovery:** checkpoints validate code/data/settings. A partial joint fit restarts from the saved best parameters with fresh L-BFGS history. Finished starts can be reused. An SSH/VPN disconnect is distinct from a dead worker; tmux does not survive a host reboot.

## 4. Suggested compatibility contract for ctsem

Please preserve **`compute` and the field names/meanings above**, even if ctsem uses different constructor names or internal machinery. In particular:

1. Accept a documented normalized plan schema (or provide a small conversion function). Do not require CoTiMA to rename resources to another set of fitting arguments. Current CoTiMA checks its own S3 classes; cross-package plan acceptance would need an explicit adapter or shared contract.
2. Keep `"likelihood"` distinct from `"starts"`, and preserve `compute = NULL` behavior. Do not reinterpret a worker count as a chain count.
3. Preserve per-host budgets and `local = 0`; separate coordinator location from worker allocation. Define conflict handling against existing resource arguments explicitly.
4. Preserve ordinary fit results for foreground/collected jobs. Job status should distinguish `starting`, `running`, `completed`, `failed` and `interrupted`, with an error message on failure. Resume must not duplicate a potentially running job.
5. Agree capability reporting and unsupported-model errors before adding more execution modes. A future versioned shared schema would help; the current CoTiMA plan has no schema-version field.

The package-specific cache path, S3 class names, `cotima.source` option, Git packaging and tmux implementation need not become ctsem requirements. Transport credentials and optimizer internals should remain outside the portable plan contract.

## 5. Scope and evidence

Current support is the bundled Julia ML path without priors or integrated subject/study random effects. `ctmaInit()` still processes studies sequentially. Distributed NUTS chains are deliberately outside scope; existing single-machine sampling is unchanged.

Eight local/remote configurations converged on a 571-subject, 10-parameter example, with parameter differences below 8e-7. Four local Mac workers took about 1.45 seconds versus 4.45 seconds for one; adding the Ryzen slowed this small model over the tested connection. These were warm optimization timings, not setup times or a general hardware comparison. A full Ryzen-coordinated background fit and later collection also succeeded. Tests cover budget relocation, checkpoint matching, owned-worker failure/retry and independent starts. Two physical Mac Studios and interactive password authentication have not yet been integration-tested.

Source pointers in CoTiMA2 0.14.60: `R/ctmaCompute.R` (plan/SSH/bridge), `R/ctmaComputeJobs.R` (jobs), `inst/julia/CtsemCompute.jl` (workers/optimization), `tests/testthat/test-ctma-compute.R` (API tests), and User Guide chapter 22. These files are included in the 0.14.60 source archive; do not assume the public GitHub checkout already contains them.
