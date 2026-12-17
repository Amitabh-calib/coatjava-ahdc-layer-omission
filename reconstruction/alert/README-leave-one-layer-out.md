# AHDC leave-one-layer-out diagnostics

This optional mode keeps the normal track fit and fits the track eight more times, omitting one AHDC layer group at a time. It saves both the normal and excluded-layer residuals for each hit on the original track.

## Source and scope

The implementation starts from COATJAVA commit
`1027ee97f871b23333755b64c015816cd2c1b258`, source version **14.2.4-SNAPSHOT**.
This supersedes the earlier 14.2.0 draft. It adds diagnostic fits and does
not apply another T2D update. The existing 200K recooks used a different
source version and remain separate results.

The normal reconstruction runs first. Each diagnostic starts from the same
normal track's final retained-hit membership and the same external beam/ATOF
associations. It removes **all** hits in one SL/L group, rebuilds the seed
using only the remaining hits, starts with a fresh covariance, and fits those
remaining measurements with the existing native Kalman primitives.
The diagnostic seed opts into consistent degree units on the existing
weighted-fit fallback paths, as required by the momentum getters. The
original two-argument seed entry point retains its existing behavior for
normal reconstruction. A regression test checks both fallback paths and
the legacy output.
The diagnostic uses 40 forward/backward iterations. Its propagation raises
an explicit failure if the native 10,000-step limit is exhausted without
reaching the existing closest-approach stopping condition; the normal
propagator keeps its original behavior.
The retained-only helix seed requires a finite, nonzero solenoidal field;
zero-field inputs are marked as seed failures in this version.

The eight groups are SL1/L1, SL2/L1, SL2/L2, SL3/L1, SL3/L2, SL4/L1, SL4/L2,
and SL5/L1. Extra hits in other layers remain in the fit. There is no new
exactly-eight-hit requirement and no new ADC, timing, or chi-square cut.

This is a measurement-exclusion diagnostic **conditional on the normal
track selection**. It does not rerun pattern recognition, the normal hit
rejection, or ATOF association independently for every omitted layer. Their
selection effects are therefore not removed. A successful status means a
finite diagnostic result was obtained; it does not establish that the track
is physically correct or that the fit reached a unique optimum.

## Enable it

In the existing reconstruction configuration, add this setting to the
existing ALERT service. Keep that job's other service settings and inputs.

```yaml
configuration:
  services:
    ALERT:
      AHDCLeaveOneLayerOut: "true"
```

The default is `false`. Invalid boolean values cause an error. Both the
runtime and the output dictionary must use this branch's
`etc/bankdefs/hipo4/alert.json`; the engine raises an explicit error for
missing or incorrectly typed diagnostic fields. The standard `EngineProcessor` updates input schemas from
the runtime dictionary; custom runners must make the same update and retain
the diagnostic bank in their output-bank filter. Some stock runners catch
engine exceptions and continue writing events. The validation runner must
treat such errors as failures and check the reopened file for the required
records; process exit alone is not sufficient evidence of success.

## Saved output

`AHDC::kftrack` remains the ordinary physical-track bank. The eight extra
fit records go to `AHDC::kftrack_loo`, with an event-local `fitid`,
`parenttrackid`, omitted `superlayer` and `layer`, status, retained/omitted hit
counts, seed-cluster count, and fitted state. Never count these diagnostic
rows as additional physical tracks. An unavailable variant still has an
identified record and an explicit failure status.

The diagnostic `chi2` is dimensionless: the sum of squared retained-hit
residuals divided by their variances, then divided by `n_hits - 3`, following
the existing AHDC fitter's normalization.

The existing `AHDC::hits.residual` is preserved. Four fields are appended:

| Field | Meaning |
|---|---|
| `residual_loo` | Measured DOCA minus predicted wire distance from the fit excluding this hit's layer, in mm |
| `doca_loo` | Predicted wire distance from that excluded-layer fit, in mm |
| `loo_fitid` | Link to `AHDC::kftrack_loo.fitid` within the event |
| `loo_status` | Validity/status code for that linked diagnostic |

The excluded hit remains available for prediction and residual evaluation;
it is never used as a Kalman correction in its excluded-layer fit. Normal
hit membership and physical track counts are not enlarged to hold variants.
Hits already rejected by the normal reconstruction are outside this first
diagnostic's output sample.

| Status | Meaning |
|---:|---|
| `0` | Diagnostic not run |
| `1` | Finite fitted state and excluded-hit predictions obtained |
| `-1` | No hit in the requested omitted layer |
| `-2` | Too few remaining measurements |
| `-3` | A valid retained-only seed could not be built |
| `-4` | Kalman fit failed or produced invalid quantities |
| `-5` | Excluded-hit prediction failed or produced invalid quantities |

Unavailable residuals and fitted values are `NaN`, not zero. A real zero
residual is valid. Analysis must require `loo_status == 1` and finite values.
`atof_match` in the diagnostic fit bank is 0/1 on success and -1 if unavailable.

## Required validation

The useful independence check changes an omitted hit's measured DOCA while
holding the candidate, other hits, and external constraints fixed. The
predicted track/distance must stay unchanged; the omitted residual must
change by exactly the DOCA change under the native `DOCA - distance` sign.
The residual itself is not supposed to remain invariant.

Focused tests cover this exclusion behavior, multiple hits in a layer,
input-state isolation, explicit failures, and an actual HIPO file
write/reopen/readback of the new output. These tests are separate from
detector-data validation.

Before using this for calibration, run a small real skim with the matching
runtime and frozen calibration context. Compare diagnostic mode off/on:
normal track identities, normal-hit membership, normal fitted parameters,
and normal residuals must agree. Inspect the eight variant identities,
failure rates by layer, changed fitted parameters, and both residuals. Check
the **reopened output HIPO**, not only in-memory objects. A new full200K
recook or a new T2D update should wait for this real-data check.
