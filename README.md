# Vibration Trend Classification and Onset Estimation

[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Jeytm/vibration-trend-classification-20261129/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Jeytm/vibration-trend-classification-20261129/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): read an irregularly sampled vibration series, identify its underlying trend, and estimate the start of any lasting or temporary change.

## What it does

`main.py` (Python 3.13 standard library only, deterministic, no network) reads one JSON line `{"timestamps": [...], "values": [...]}` per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line with exactly the keys `label` and `onset_time` to the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data` (rules A/B/C of the brief).

Method, in brief:

1. Work in log10 amplitude so multiplicative levels become additive.
2. Drop inactive (floor) readings — 7-day bins whose 90th percentile sits a factor 10 below the series' high level, plus short runs of consecutive very low readings. Floor readings leave the active count/span; isolated glitches and brief restart transients (only those starting near the series start or after a gap in the readings) still count as active timestamps but leave level fitting.
3. Two trailing 75th-percentile smoothers track the high operating level: a long one for the start level and a short one for peaks and onset. Their windows shrink for short series so they cannot look past a change.
4. Compare start level, end level and mid peak: a lasting end elevation is a step (one sharp, persistent jump and a flat level after it) or a sustained rise (the level keeps climbing, judged by comparing the level just after the jump with the level at the end); an elevation that returns to baseline is a spike; neither is no change. A clear elevation confined to the last few readings is checked directly (rule C).
5. A change is confirmed only with enough post-onset active readings spanning enough days, else `insufficient_data`.
6. Onset: for a step, the midpoint around the best jump. For a gradual change, the breakpoint of a flat-then-rising fit (flat at baseline before the breakpoint, scored in relative value terms above a small hinge; linear after it, up to just past the half-elevation crossing), and the onset is the midpoint between the readings either side of the breakpoint.

## Verification

- All 8 development examples in the kit pass the kit's reference checker.
- 18/24 synthetic cases pass (generated with rises, steps, spikes, floor blocks, glitches, transients, operating levels and cycles, plus the insufficient-data rules). The remaining 6 are onset estimates on slow-starting rises/spikes that land 5–12 days late — the level stays within noise of baseline for days after the onset, so the breakpoint is intrinsically late there.

## Running it

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```
