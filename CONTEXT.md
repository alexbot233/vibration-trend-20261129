# Vibration Trend Classification and Onset Estimation — build brief

Goal: write `main.py` (Python 3.13, stdlib only, plain source) that reads a UTF-8 JSON line
from `${MAKEFUN_INPUT_DIR:-/input}/<id>.in` and writes one JSON line `{"label": ..., "onset_time": ...}`
to `${MAKEFUN_OUTPUT_DIR:-/output}/<id>.out` (same stem). Hidden tests: 10 cases, 1.2 s cap each, 2 points each.
Tie-break is compressed size — keep the code compact and correct, prefer clarity.

## Input
keys `timestamps` and `values`, equal-length arrays of 4..30000 elements.
Times: finite, strictly increasing elapsed days in [0, 3650]. Values: finite positive amplitudes <= 1000000.
If label is a change, `onset_time` = finite number within inclusive input time range; else null.

## Labels (from the official brief, verbatim semantics)
- sustained_rise: baseline keeps rising through the end (linear, accelerating, two-stage, or slowing).
- step_stable: baseline moves to a persistent higher plateau, abruptly, across an inactive period, or along a finite ramp; brief overshoot possible; onset = when the transition begins.
- spike_recovery: genuine multi-reading, multi-day elevation peaks then recovers fully/mostly toward earlier baseline.
- no_change: baseline essentially unchanged incl. negligible drift; temporary effects alone don't count.
- insufficient_data: rules A/B/C below.

Rules A/B/C (verbatim):
A. Fewer than 15 active readings. Exclude low inactive readings. Count glitches during active periods.
B. The last active time minus the first active time is less than 14 days. Keep active glitches as timestamps. Either A or B takes precedence regardless of shape.
C. A and B do not apply, and a clear upward departure only at the very end has 2 to 5 elevated active readings after excluding glitches. The last active timestamp minus the midpoint between the last pre-departure active timestamp and the first elevated tail timestamp is less than 7 days. Use the full active timestamps before removing glitches for both time calculations. A restart transient, a return to an earlier high regime, or a lone glitch does not trigger C. Classify any earlier confirmed change as such. Sparse or noisy but judgeable series do not qualify by default.

Confirmed changes require at least 15 active readings spanning at least 14 days overall, at least 6 strictly before true onset spanning at least 10 days, and at least 7 at or after onset spanning at least 14 days. A spike must show elevation and recovery in the post-onset group. Exclude ambiguous cases between C and confirmation, with 6 post-onset readings or spans from 7 to under 14 days.

## Temporary effects
Sampling uneven, varying density, gaps of days to weeks. Inactive periods may log low floor readings or none.
Restart transients raise values briefly before decaying. Persistently higher baseline after restart can be a
step after allowing regime changes. Recurring operating levels can mask/mimic changes. Ignore isolated
sensor glitches. Expect daily/weekly cycles and random noise incl. heavy tails and correlated noise.

## Scoring detail
For a change, onset_time must be within 4 days of the closed interval between the adjacent active readings
bracketing true onset. Each example has one accepted answer (see examples/reference/*.out).
Dev examples: kit dir `examples/input/dev-*.in`, answers in `examples/reference/dev-*.out`.

## Known answers of the 8 dev examples
dev-1 sustained_rise 42.0869 | dev-2 no_change | dev-3 insufficient_data | dev-4 step_stable 74.088
dev-5 no_change | dev-6 step_stable 50.9925 | dev-7 spike_recovery 38.9931 | dev-8 no_change

## Engineering checklist (fix one per line)
- output EXACTLY one JSON line per case to the right .out path
- onset for step/srise should be near the bracketing pre/post onset readings (grader allows ±4 days of bracketing interval)
- classify inactive floor readings (min~0.03 vs active~1.4) as excluded, not as spikes
- ignore single-reading glitches
- no_change covers tiny drift around a constant baseline
