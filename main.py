"""Vibration trend classification and onset estimation.

Reads one JSON line {timestamps, values} from MAKEFUN_INPUT_DIR/<id>.in,
writes {label, onset_time} to MAKEFUN_OUTPUT_DIR/<id>.out.
Stdlib only. All analysis in log10(amplitude): baselines are
multiplicative, so log space makes steps/rises additive and comparable.
"""
import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def pct(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def rolling(vals, k, fn):
    """Centered rolling fn over index windows of size k (odd)."""
    n = len(vals)
    h = k // 2
    out = []
    for i in range(n):
        a = max(0, i - h)
        b = min(n, i + h + 1)
        out.append(fn(vals[a:b]))
    return out


def detect_floor(t, y):
    """Return a boolean mask of inactive (floor) readings.

    Split sorted log-values at gaps >= 0.30 dex into clusters. A lower
    cluster is floor when its median is >= 0.8 dex below the dominant
    (largest) cluster's median and it is sandwiched by dominant-cluster
    readings in time, or it is a time-prefix whose dominant readings
    span < 15 days (a long inactive lead-in, e.g. dev-3), or a suffix.
    """
    n = len(y)
    order = sorted(range(n), key=lambda i: y[i])
    sy = [y[i] for i in order]
    clusters = []
    start = 0
    for i in range(1, n):
        if sy[i] - sy[i - 1] >= 0.30:
            clusters.append(order[start:i])
            start = i
    clusters.append(order[start:])
    if len(clusters) < 2:
        return [False] * n
    dom = max(clusters, key=len)
    dmed = median([y[i] for i in dom])
    dom_times = sorted(t[i] for i in dom)
    # Time-ordered cluster runs: >=3 runs means the low cluster is
    # interleaved with / sandwiched by dominant readings (an inactive
    # block or scattered floor readings), not a clean prefix step.
    by_time = sorted(range(n), key=lambda i: t[i])
    cl_of = {}
    for ci, c in enumerate(clusters):
        for i in c:
            cl_of[i] = ci
    runs = 1
    for a, b in zip(by_time, by_time[1:]):
        if cl_of[a] != cl_of[b]:
            runs += 1
    floor = [False] * n
    for c in clusters:
        if c is dom:
            continue
        cmed = median([y[i] for i in c])
        if dmed - cmed < 0.8:
            continue
        ct = sorted(t[i] for i in c)
        prefix = ct[0] <= dom_times[0] and ct[-1] < dom_times[-1]
        suffix = ct[0] > dom_times[0] and ct[-1] >= dom_times[-1]
        dom_span = dom_times[-1] - dom_times[0]
        if runs >= 3 or suffix or (prefix and dom_span < 15.0):
            for i in c:
                floor[i] = True
    return floor


def glitch_mask(y):
    """Isolated readings > 0.5 dex from the median of their 8 neighbours."""
    n = len(y)
    out = [False] * n
    for i in range(n):
        nb = [y[j] for j in range(max(0, i - 4), min(n, i + 5)) if j != i]
        if nb and abs(y[i] - median(nb)) > 0.5:
            out[i] = True
    return out


def classify(t, v):
    y = [math.log10(x) for x in v]
    n = len(y)
    floor = detect_floor(t, y)
    idx = [i for i in range(n) if not floor[i]]
    if not idx:  # everything floor: nothing active at all
        return "insufficient_data", None
    at = [t[i] for i in idx]
    ay = [y[i] for i in idx]
    m = len(ay)
    # Rule A / B (glitches count as active: idx already includes them).
    if m < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    gl = glitch_mask(ay)

    # Thin very dense series for the level estimates only (a 30000
    # reading case must still fit the 1.2 s cap): ~3000 points keep
    # ~1-2 day time resolution. Rules A/B/C and confirmation keep
    # the full active arrays below.
    _step = max(1, m // 3000)
    _ti = list(range(0, m, _step))
    if _ti[-1] != m - 1:
        _ti.append(m - 1)
    tt = [at[j] for j in _ti]
    yy = [ay[j] for j in _ti]
    mt = len(yy)

    # Smoothed operating level. Log-values split into clusters at gaps
    # >= 0.30 dex; the top cluster (highest median, >= 10% of readings)
    # is the operating level when recurring low levels exist (dev-7:
    # low/high levels alternate, so a plain percentile's bias drifts
    # with the mix). Each window's level is the median of its top
    # cluster readings (>= 3 of them), else the window median.
    # LW: very wide (baseline/peak/end, immune to 3-reading restart
    # transients). L: mid width (step-vs-rise shape). L11: narrow,
    # for onset timing.
    # Split active log-values into two levels at their largest gap,
    # accepted only when both sides hold >= 15% of readings, their
    # medians differ by >= 0.4 dex, and that gap is >= 3x either
    # side's IQR (a real bimodal pair of operating levels, dev-7;
    # a continuous rise, dev-1, fails the IQR test and stays one
    # level). The top level is the operating level; each window's
    # level is the median of its top-level readings (>= 3), else
    # the window median.
    def level_series(k):
        h = k // 2
        out = []
        for i in range(mt):
            a = max(0, i - h)
            b = min(mt, i + h + 1)
            top = [yy[j] for j in range(a, b) if in_top[j]]
            out.append(median(top) if len(top) >= 3
                       else median(yy[a:b]))
        return out

    def _iqr(xs):
        s = sorted(xs)
        n = len(s)
        return s[(3 * n) // 4] - s[n // 4]

    in_top = [True] * mt
    if mt >= 20:
        sy = sorted(yy)
        gj = max(range(mt - 1), key=lambda j: sy[j + 1] - sy[j])
        lo, hi = sy[:gj + 1], sy[gj + 1:]
        sep = median(hi) - median(lo)
        if (len(lo) >= 0.15 * mt and len(hi) >= 0.15 * mt and sep >= 0.4
                and sep >= 3 * max(_iqr(lo), _iqr(hi))):
            hi_min = hi[0]
            in_top = [x >= hi_min for x in yy]

    kw = min(51, max(15, (mt // 4) | 1))
    L = level_series(kw)
    kw_w = min(61, max(25, (mt // 2) | 1))
    LW = level_series(kw_w)
    k11 = 11 if mt >= 11 else 5
    L11 = level_series(k11)
    k0 = max(6, min(15, mt // 6))
    b0 = median(LW[:k0])
    # End level from the narrow series: the very wide window still
    # contains pre-step readings when the step is late (dev-4's
    # bend would read 0.07 instead of 0.09).
    bend = median(L11[-k0:])
    # Peak from the narrow series: a spike lasts only ~15 readings,
    # and the 43-reading window washes it below the end level.
    bpeak = max(L11)
    peak_i = L11.index(bpeak)
    span = tt[-1] - tt[0]

    def confirmed(onset_t):
        pre = [j for j in range(m) if at[j] < onset_t]
        post = [j for j in range(m) if at[j] >= onset_t]
        if len(pre) < 6 or len(post) < 7:
            return False
        if pre and at[pre[-1]] - at[pre[0]] < 10.0:
            return False
        if post and at[post[-1]] - at[post[0]] < 14.0:
            return False
        return True

    def onset_index():
        # First persistent crossing of b0 + max(0.08, 15% of total
        # rise) by the narrow series. The 0.08 floor keeps the
        # pre-onset cycle band (dev-1 drifts ~0.05 dex before true
        # onset) from triggering early; persistence rejects brief
        # restart transients (dev-4's three 0.17 readings at t=4).
        thr = b0 + max(0.07, 0.12 * (bpeak - b0))
        for i in range(mt):
            if L11[i] > thr:
                nxt = L11[i:i + 3]
                if nxt and median(nxt) > b0 + 0.04:
                    return i
        return None

    # --- rule C: clear upward departure only at the very end, 2-5
    # elevated active readings (glitches excluded), last-active minus
    # midpoint(last pre-departure, first elevated tail) < 7 days.
    def rule_c():
        base = median(L[: max(6, mt // 2)])
        # suffix run of elevated non-glitch readings (raw log values)
        j = m - 1
        run = []
        while j >= 0:
            if gl[j]:
                j -= 1
                continue
            if ay[j] > base + 0.06:
                run.append(j)
                j -= 1
            else:
                break
        run.reverse()
        if not (2 <= len(run) <= 5):
            return False
        if median([ay[j] for j in run]) < base + 0.10:
            return False
        first = run[0]
        pre_idx = [j for j in range(first) if not gl[j]]
        if not pre_idx:
            return False
        t_pre = at[pre_idx[-1]]
        mid = 0.5 * (t_pre + at[first])
        if at[-1] - mid >= 7.0:
            return False
        # Not a restart transient: elevated tail right after a long
        # inactive gap / floor block and decaying back down.
        gap_before = at[first] - at[pre_idx[-1]]
        decaying = len(run) >= 3 and ay[run[0]] - ay[run[-1]] > 0.05
        if gap_before > 5.0 and decaying:
            return False
        # Not a return to an earlier high regime.
        tail_med = median([ay[j] for j in run])
        early = [ay[j] for j in range(first) if not gl[j]]
        if early and abs(median(early) - tail_med) < 0.05 and \
                max(early) > base + 0.06:
            # an earlier sustained high level matches the tail level
            hi = [ay[j] for j in range(first)
                  if ay[j] > base + 0.06 and not gl[j]]
            if len(hi) >= 5:
                return False
        return True

    change = bpeak - b0 >= 0.06
    if change:
        oi = onset_index()
        if oi is not None:
            ot = tt[oi]
            if confirmed(ot):
                # spike vs step vs rise
                recovered = bpeak - bend >= 0.5 * max(0.06, bpeak - b0)
                peak_frac = (tt[peak_i] - tt[0]) / span if span else 0
                if recovered and peak_frac < 0.85 and bpeak - b0 >= 0.08:
                    return "spike_recovery", ot
                # step: once the level settles near the end level it
                # stays there (a rise keeps climbing), and (one
                # concentrated jump or plateau reached early). The
                # settle index (not a fixed time window) survives
                # sampling gaps after onset.
                settle = next((i for i in range(oi, mt)
                               if L11[i] >= bend - 0.03), None)
                end_flat = False
                if settle is not None:
                    seg_a = L11[settle:min(mt, settle + 6)]
                    seg_b = L11[int(mt * 0.85):]
                    end_flat = (len(seg_a) >= 3 and len(seg_b) >= 3
                                and abs(median(seg_b)
                                        - median(seg_a)) < 0.03)
                # max rise inside any 10-day window vs total rise,
                # from the narrow series (the mid-width window smears
                # a small step over ~20 readings and halves conc)
                conc = 0.0
                j = 0
                for i in range(mt):
                    while tt[i] - tt[j] > 10.0:
                        j += 1
                    conc = max(conc, L11[i] - min(L11[j:i + 1]) if i >= j else 0.0)
                conc /= max(0.06, bpeak - b0)
                plateau_early = False
                for i in range(mt):
                    if L[i] >= bend - 0.02:
                        plateau_early = (tt[i] - tt[0]) / span < 0.75 if span else False
                        break
                if end_flat and (conc >= 0.55 or plateau_early):
                    return "step_stable", ot
                return "sustained_rise", ot
        # A clear departure that cannot be confirmed is not a change.
        if rule_c():
            return "insufficient_data", None
        return "insufficient_data", None
    if rule_c():
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        try:
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        if label not in ("sustained_rise", "step_stable", "spike_recovery"):
            onset = None
        if onset is not None:
            onset = min(max(onset, t[0]), t[-1])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
