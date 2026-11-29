[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/oy-builds/vibration-trend-classifier-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/oy-builds/vibration-trend-classifier-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classifier

Classifies an irregularly sampled vibration series and estimates the onset of any baseline change. Pure Python 3.13 standard library; `main.py` reads one JSON line from `MAKEFUN_INPUT_DIR/<id>.in` and writes `{label, onset_time}` to `MAKEFUN_OUTPUT_DIR/<id>.out`.

## Approach

All analysis runs in log10(amplitude): baselines are multiplicative, so steps and rises become additive and comparable across scales.

1. **Inactive floor removal.** Log-values are split into clusters at large gaps. A low cluster far below the dominant level is an inactive floor when it is interleaved with active readings, a suffix, or a lead-in whose active readings span under 15 days (dev-3). Floor readings never count toward the baseline, but they still count as active timestamps where the rules say so (glitches during active periods).
2. **Rules A/B first.** Fewer than 15 active readings, or an active span under 14 days, is `insufficient_data` regardless of shape.
3. **Operating level.** Active log-values are split into two levels at their largest gap, accepted only when both sides hold ≥15% of readings, medians differ by ≥0.4 dex, and the gap is ≥3× either side's IQR — this separates genuine recurring operating levels (dev-7) from a continuous rise (dev-1). Each time window's level is the median of its top-level readings (≥3), else the window median. Three widths: very wide for the baseline, mid for shape, narrow (11 readings) for onset timing.
4. **Change detection.** A change needs the narrow peak to exceed the baseline by ≥0.06 dex. Onset is the first persistent crossing of baseline + max(0.07, 12% of total rise), with persistence over the next 3 narrow values to reject restart transients (dev-4's three 0.17 readings at t=4).
5. **Label.** Spike if the level recovers ≥50% of the peak elevation and the peak is not at the end; step if the level settles near the end level (measured from the settle point, so sampling gaps after onset do not break it) and the rise is concentrated in one jump or the plateau is reached early; otherwise a sustained rise. A detected change is only confirmed with ≥6 pre-onset readings spanning ≥10 days and ≥7 post-onset readings spanning ≥14 days.
6. **Rule C.** With no confirmed change, a clear upward departure only at the very end with 2–5 elevated active readings (glitches excluded) and last-active minus the midpoint between the last pre-departure reading and the first elevated tail reading under 7 days is `insufficient_data`. Restart transients and returns to an earlier high regime do not trigger it.

## Local results

8/8 public examples pass (label and onset within tolerance), ~40 ms per case, well under the 1.2 s cap; a 30,000-reading series runs in ~200 ms (series thinned to ~3,000 points for level estimation only).
