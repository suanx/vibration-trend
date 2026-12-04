# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/suanx/vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/suanx/vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [Vibration Trend Classification and Onset Estimation](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty ($20) on make.fun.

<sub>Entered on [make.fun](https://make.fun/?ref=0g1hb653&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>

## What it does

`main.py` (Python 3.13 standard library only) reads one UTF-8 JSON line per
`.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes one UTF-8 JSON
line per matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).
Each input holds `timestamps` (elapsed days, strictly increasing) and
`values` (positive vibration amplitudes); each output holds `label` and
`onset_time`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data` (rules A/B/C from the competition rules).

## Method

All analysis is in log space, where level changes are multiplicative:

1. Drop low "floor" readings logged during inactive periods: a tight low
   cluster separated from the rest by a large log gap, at an absolute level
   far below any genuine baseline.
2. Drop isolated single-reading glitches from the fitting set (they still
   count as active readings for the insufficient-data rules).
3. Rules A/B: fewer than 15 active readings, or an active span under 14
   days, means `insufficient_data` regardless of shape.
4. Look for a spike (a multi-reading, multi-day elevation that recovers
   most of the way toward the earlier baseline), then for a step or a
   sustained rise via a changepoint search: two-constant (step) vs.
   continuous hinge (rise) models fitted with prefix sums. A change needs
   a real magnitude (log ratio ≥ ~0.18); smaller drift is `no_change`.
   Onsets come from sustained rolling-median crossings of the departure
   level, so they land inside the readings bracketing the true onset.
5. Rule C: a clear upward departure only at the very end, with 2–5
   elevated readings and under 7 days from the departure midpoint to the
   last active reading, is `insufficient_data`.
6. Otherwise `no_change`.

## Local verification

- Kit dev examples: **8/8 pass** (checked with the kit's own checker).
- 15 synthetic edge cases (rules A/B/C, step across a gap, step with
  overshoot, spike full/mostly recovered, linear / two-stage / slowing
  rise, drift, restart transient, end glitch, onset inside a gap):
  **15/15 pass**.
- A 30,000-reading series classifies in ~0.4 s locally, inside the
  1.2 s per-case cap.

## License

MIT — see [LICENSE](LICENSE).
