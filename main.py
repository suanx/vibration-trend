"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per .in file in MAKEFUN_INPUT_DIR (default /input)
and writes one UTF-8 JSON line per matching .out file in MAKEFUN_OUTPUT_DIR
(default /output), same stem.  Pure Python 3.13 standard library.

Method (all work in log space, where level changes are multiplicative):
  1. Drop low "floor" readings logged during inactive periods: a tight low
     cluster separated from the rest by a large log gap, at an absolute
     level far below any genuine baseline.
  2. Drop isolated single-reading glitches from the fitting set (they still
     count as active readings for the insufficient-data rules).
  3. Rules A/B: fewer than 15 active readings, or active span under 14
     days, means insufficient_data regardless of shape.
  4. Look for a spike (elevation then recovery toward the earlier level),
     then for a step / sustained rise via a changepoint search over
     constant-vs-constant and constant-vs-linear models fitted with prefix
     sums.  A change needs a real magnitude (log ratio >= ~0.18); smaller
     drift is no_change.
  5. Rule C: a clear upward departure only at the very end, with 2-5
     elevated readings and under 7 days from the departure midpoint to the
     last active reading, is insufficient_data.
  6. Otherwise no_change.
"""

import bisect
import json
import math
import os

# --- tunables (log-space thresholds) -------------------------------------
GAP_FLOOR = 0.9        # log gap separating floor readings from active ones
FLOOR_MAX_MEDIAN = 0.25  # floor cluster median must be below this (absolute)
GLITCH_DEV = 0.9       # log deviation from neighbours marking a glitch
MIN_CHANGE = 0.18      # log magnitude a change must reach to count
RISE_END_DIFF = 0.12   # post-segment last-half minus first-half log median
SPIKE_PEAK = 0.25      # peak must exceed pre/post levels by this (log)
SPIKE_RECOVER = 0.30   # post level must be within this of pre level (log)
SPIKE_RECOVERY_FRAC = 0.45  # (peak-post)/(peak-pre): how far back it came
RISE_CROSS = 0.20      # log above the pre-rise baseline marking a rise onset
TAIL_MIN = 0.15        # log elevation a tail reading must show (rule C)
WIN = 5                # rolling-median window (readings)


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def rolling_median(vals, win=WIN):
    """Centered rolling median; edges use the available window.  A sliding
    sorted window keeps this O(n log win) instead of sorting each window."""
    n = len(vals)
    half = win // 2
    out = []
    window = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        if i == 0:
            window = sorted(vals[lo:hi])
        else:
            prev_lo = max(0, i - 1 - half)
            prev_hi = min(n, i - 1 + half + 1)
            if lo > prev_lo:
                j = bisect.bisect_left(window, vals[prev_lo])
                window.pop(j)
            if hi > prev_hi:
                bisect.insort(window, vals[prev_hi])
        m = len(window)
        if m % 2:
            out.append(window[m // 2])
        else:
            out.append(0.5 * (window[m // 2 - 1] + window[m // 2]))
    return out


def detect_floor(values):
    """Return a boolean list: True where the reading is an inactive floor
    reading.  A floor cluster is a low group separated from the next group
    by a large log gap, with a low absolute median."""
    n = len(values)
    logs = [math.log(v) for v in values]
    order = sorted(range(n), key=lambda i: logs[i])
    sl = [logs[i] for i in order]
    # The largest log gap anywhere in the sorted values.  A genuine large
    # step can also make a big gap, so the low group is only a floor when
    # its median is far below any genuine baseline (FLOOR_MAX_MEDIAN).
    best_gap = 0.0
    best_j = -1
    for j in range(n - 1):
        gap = sl[j + 1] - sl[j]
        if gap > best_gap:
            best_gap = gap
            best_j = j
    if best_j < 1 or best_gap < GAP_FLOOR:
        return [False] * n
    low_idx = order[:best_j + 1]
    low_med = median([values[i] for i in low_idx])
    if low_med > FLOOR_MAX_MEDIAN:
        return [False] * n
    is_floor = [False] * n
    for i in low_idx:
        is_floor[i] = True
    return is_floor


def detect_glitches(times, logs):
    """Mark single-reading outliers (high or low) for exclusion from the
    fitting set.  A glitch deviates far from both neighbours while the
    neighbours agree with each other."""
    n = len(logs)
    bad = [False] * n
    for i in range(1, n - 1):
        neigh = 0.5 * (logs[i - 1] + logs[i + 1])
        if abs(logs[i - 1] - logs[i + 1]) < 0.4 and abs(logs[i] - neigh) > GLITCH_DEV:
            bad[i] = True
    return bad


def drop_recurring_low_level(ft, fy):
    """If the fit values form two groups separated by a log gap over 0.5
    and the low group recurs interleaved with the high group in at least
    three of six equal time bins, the low group is a recurring operating
    level: drop it from the fitting set (it stays an active reading)."""
    nf = len(ft)
    if nf < 20:
        return ft, fy
    order = sorted(range(nf), key=lambda i: fy[i])
    sl = [fy[i] for i in order]
    best_gap = 0.0
    best_j = -1
    for j in range(nf - 1):
        # keep both groups substantial: low group 10-70% of readings
        frac = (j + 1) / nf
        if frac < 0.10 or frac > 0.70:
            continue
        gap = sl[j + 1] - sl[j]
        if gap > best_gap:
            best_gap = gap
            best_j = j
    if best_j < 0 or best_gap < 0.5:
        return ft, fy
    cut = 0.5 * (sl[best_j] + sl[best_j + 1])
    low = [y <= cut for y in fy]
    if sum(low) < 5 or nf - sum(low) < 15:
        return ft, fy
    # interleaving test: bins holding both low and high readings
    t0, t1 = ft[0], ft[-1]
    span = t1 - t0
    if span <= 0:
        return ft, fy
    both_bins = 0
    for b in range(6):
        a = t0 + span * b / 6.0
        c = t0 + span * (b + 1) / 6.0
        has_low = has_high = False
        for i in range(nf):
            if a <= ft[i] < c or (b == 5 and ft[i] == t1):
                if low[i]:
                    has_low = True
                else:
                    has_high = True
        if has_low and has_high:
            both_bins += 1
    if both_bins < 3:
        return ft, fy
    n_ft = [t for t, l in zip(ft, low) if not l]
    n_fy = [y for y, l in zip(fy, low) if not l]
    return n_ft, n_fy


def fit_hinge(st, st2, sy, sty, sy2, n, k, tk):
    """Least-squares fit of y = c0 + b * max(0, t - tk) over all n points,
    split at index k (pre = [0, k), post = [k, n)).  Returns (sse, c0, b)."""
    sy_all = sy[n] - sy[0]
    syy_all = sy2[n] - sy2[0]
    # post-segment sums, u = t - tk
    n_post = n - k
    s1p = st[n] - st[k]
    s2p = st2[n] - st2[k]
    syp = sy[n] - sy[k]
    styp = sty[n] - sty[k]
    su = s1p - n_post * tk
    su2 = s2p - 2.0 * tk * s1p + n_post * tk * tk
    suy = styp - tk * syp
    det = n * su2 - su * su
    if det <= 1e-12 or n_post < 2:
        return None
    c0 = (sy_all * su2 - su * suy) / det
    b = (n * suy - su * sy_all) / det
    sse = syy_all - c0 * sy_all - b * suy
    return (max(0.0, sse), c0, b)


def prefix_sums(times, logs):
    n = len(times)
    st = [0.0] * (n + 1)
    st2 = [0.0] * (n + 1)
    sy = [0.0] * (n + 1)
    sty = [0.0] * (n + 1)
    sy2 = [0.0] * (n + 1)
    for i in range(n):
        t = times[i]
        y = logs[i]
        st[i + 1] = st[i] + t
        st2[i + 1] = st2[i] + t * t
        sy[i + 1] = sy[i] + y
        sty[i + 1] = sty[i] + t * y
        sy2[i + 1] = sy2[i] + y * y
    return st, st2, sy, sty, sy2


def seg_sse(st, st2, sy, sty, sy2, a, b, linear):
    """SSE of segment [a, b): constant model, or linear-in-t model."""
    n = b - a
    if n <= 0:
        return 0.0
    s_y = sy[b] - sy[a]
    s_y2 = sy2[b] - sy2[a]
    if not linear or n < 2:
        return max(0.0, s_y2 - s_y * s_y / n)
    s_t = st[b] - st[a]
    s_t2 = st2[b] - st2[a]
    s_ty = sty[b] - sty[a]
    den = n * s_t2 - s_t * s_t
    if den <= 1e-12:
        return max(0.0, s_y2 - s_y * s_y / n)
    # SSE of linear fit = Syy - (n*Sty - St*Sy)^2 / (n * den)... use the
    # standard reduction: Syy - beta * (Sty - St*Sy/n) - alpha part via
    # total SS minus regression SS.
    ss_tot = s_y2 - s_y * s_y / n
    sxy = s_ty - s_t * s_y / n
    sxx = s_t2 - s_t * s_t / n
    if sxx <= 1e-12:
        return max(0.0, ss_tot)
    ss_reg = sxy * sxy / sxx
    return max(0.0, ss_tot - ss_reg)


def classify(timestamps, values):
    n = len(timestamps)
    if n < 4:
        return ("insufficient_data", None)
    logs_all = [math.log(v) for v in values]

    # --- active readings: drop floor readings ---------------------------
    is_floor = detect_floor(values)
    act_t = []
    act_y = []
    act_idx = []
    for i in range(n):
        if not is_floor[i]:
            act_t.append(timestamps[i])
            act_y.append(logs_all[i])
            act_idx.append(i)
    na = len(act_t)

    # --- rules A / B ------------------------------------------------------
    if na < 15:
        return ("insufficient_data", None)
    if act_t[-1] - act_t[0] < 14.0:
        return ("insufficient_data", None)

    # --- fitting set: drop glitches ---------------------------------------
    bad = detect_glitches(act_t, act_y)
    ft = []
    fy = []
    for i in range(na):
        if not bad[i]:
            ft.append(act_t[i])
            fy.append(act_y[i])
    if len(ft) < 15:
        # too few clean readings to judge shape; keep glitches in
        ft, fy = act_t, act_y
    # Recurring operating levels: if the fit values split into two groups
    # separated by a clear log gap, and the low group recurs interleaved
    # with the high group across the series (not a level that vanishes
    # part-way through, which would be a step), fit the high group only.
    ft, fy = drop_recurring_low_level(ft, fy)

    # --- spike search ------------------------------------------------------
    spike = find_spike(ft, fy)
    if spike is not None:
        return spike

    # --- step / rise changepoint search ------------------------------------
    change = find_step_rise(ft, fy)
    if change is not None:
        return change

    # --- rule C: departure only at the very end ---------------------------
    if rule_c_insufficient(act_t, act_y, bad, ft, fy):
        return ("insufficient_data", None)

    return ("no_change", None)


def find_spike(ft, fy):
    """A genuine multi-reading, multi-day elevation that recovers toward
    the earlier baseline.  Returns (label, onset) or None."""
    nf = len(ft)
    if nf < 20:
        return None
    rm = rolling_median(fy)
    # baseline levels from the first / last quarter of the series
    q = max(5, nf // 4)
    pre_level = median(fy[:q])
    post_level = median(fy[-q:])
    i_peak = 0
    for i in range(1, nf):
        if rm[i] > rm[i_peak]:
            i_peak = i
    peak = rm[i_peak]
    if peak - pre_level < SPIKE_PEAK:
        return None
    if peak - post_level < SPIKE_PEAK:
        return None
    if abs(post_level - pre_level) > SPIKE_RECOVER:
        return None
    if (peak - post_level) < SPIKE_RECOVERY_FRAC * (peak - pre_level):
        return None
    # the elevation itself must be genuine: multi-reading and multi-day.
    # Use a high threshold so a brief step overshoot (or the recovered
    # level sitting just above the walk threshold) does not count.
    high_thresh = pre_level + 0.5 * (peak - pre_level)
    lo_e = i_peak
    while lo_e > 0 and rm[lo_e - 1] > high_thresh:
        lo_e -= 1
    hi_e = i_peak
    while hi_e < nf - 1 and rm[hi_e + 1] > high_thresh:
        hi_e += 1
    elevated = hi_e - lo_e + 1
    if elevated < 3:
        return None
    if ft[hi_e] - ft[lo_e] < 2.0:
        return None
    # onset: walk back from the elevated region to the last reading still
    # near the baseline, using a lower threshold
    lo_i = lo_e
    while lo_i > 0 and rm[lo_i - 1] > pre_level + 0.25 * (peak - pre_level):
        lo_i -= 1
    # confirmed-change requirements: enough readings spanning enough time
    # strictly before onset, and at/after onset
    if lo_i < 6 or ft[lo_i - 1] - ft[0] < 10.0:
        return None
    if nf - lo_i < 7 or ft[-1] - ft[lo_i] < 14.0:
        return None
    # onset: midpoint between the last near-baseline reading and the first
    # clearly elevated reading before the peak
    onset = 0.5 * (ft[lo_i - 1] + ft[lo_i]) if lo_i > 0 else ft[0]
    return ("spike_recovery", onset)


def find_step_rise(ft, fy):
    """Best split for step (constant/constant) and rise (continuous hinge:
    constant, then a line starting at the break) models.  Level deltas are
    judged on segment medians, so a brief restart transient cannot pull a
    segment mean.  Returns (label, onset) or None."""
    nf = len(ft)
    st, st2, sy, sty, sy2 = prefix_sums(ft, fy)
    sse_const = seg_sse(st, st2, sy, sty, sy2, 0, nf, False)
    if sse_const <= 1e-12:
        return None
    best_step = None  # (sse, k)
    best_rise = None  # (sse, k, c0, slope, end_level)
    for k in range(nf):
        pre_n = k
        post_n = nf - k
        if pre_n < 6 or post_n < 7:
            continue
        if ft[k - 1] - ft[0] < 10.0:
            continue
        if ft[-1] - ft[k] < 14.0:
            continue
        sse_pre = seg_sse(st, st2, sy, sty, sy2, 0, k, False)
        sse_step_post = seg_sse(st, st2, sy, sty, sy2, k, nf, False)
        sse_step = sse_pre + sse_step_post
        if best_step is None or sse_step < best_step[0]:
            best_step = (sse_step, k)
        hinged = fit_hinge(st, st2, sy, sty, sy2, nf, k, ft[k])
        if hinged is None:
            continue
        sse_rise, c0, slope = hinged
        if best_rise is None or sse_rise < best_rise[0]:
            end_level = c0 + slope * (ft[-1] - ft[k])
            best_rise = (sse_rise, k, c0, slope, end_level)
    if best_step is None:
        return None

    # --- decide rise vs step vs nothing ----------------------------------
    # Segment levels are medians (computed once, for the best split only),
    # so a brief restart transient cannot pull a segment mean.
    step_sse, k_step = best_step
    c0s = median(fy[:k_step])
    c1s = median(fy[k_step:])
    step_delta = abs(c1s - c0s)
    step_improve = (sse_const - step_sse) / sse_const

    rise_ok = False
    if best_rise is not None:
        rise_sse, k_rise, c0r, slope, end_level = best_rise
        rise_delta = end_level - c0r
        rise_improve = (sse_const - rise_sse) / sse_const
        if (
            rise_delta >= MIN_CHANGE
            and slope > 0
            and rise_improve > 0.25
            and rise_sse < step_sse * 0.97
        ):
            # confirm the post segment is still rising in its second half
            half = k_rise + (nf - k_rise) // 2
            first_half = median(fy[k_rise:half]) if half > k_rise else fy[k_rise]
            second_half = median(fy[half:])
            if second_half - first_half >= 0.10:
                rise_ok = True
    if rise_ok:
        k = k_rise
        onset = 0.5 * (ft[k - 1] + ft[k])
        # The hinge split lands early on an accelerating rise, so refine
        # the onset: the first sustained crossing of the pre-rise baseline
        # plus a departure that clears the baseline noise (at least
        # RISE_CROSS log, or 2.5 robust noise sigmas, capped at 0.35).
        # The hinge split is the fallback when no clear crossing exists.
        pre_seg = fy[:k] if k >= 6 else fy[: max(5, nf // 4)]
        base = median(pre_seg)
        mad = median([abs(y - base) for y in pre_seg])
        sigma = 1.4826 * mad
        cross = min(0.30, max(RISE_CROSS, 2.0 * sigma))
        rm = rolling_median(fy)
        thresh = base + cross
        for i in range(max(1, k - 10), nf - 2):
            if rm[i] >= thresh and rm[i + 1] >= thresh and rm[i + 2] >= thresh:
                onset = 0.5 * (ft[i - 1] + ft[i])
                break
        return ("sustained_rise", onset)
    if step_delta >= MIN_CHANGE and step_improve > 0.25:
        k = k_step
        # refine onset: first sustained crossing of the mid level, using a
        # rolling median so single noisy readings do not trigger it
        mid = 0.5 * (c0s + c1s)
        rm = rolling_median(fy)
        cross = None
        for i in range(1, nf):
            if rm[i] >= mid and rm[i - 1] < mid:
                # require the crossing to hold for the next reading too
                if i + 1 >= nf or rm[i + 1] >= mid:
                    cross = i
                    break
        if cross is not None and cross > 0:
            onset = 0.5 * (ft[cross - 1] + ft[cross])
        else:
            onset = 0.5 * (ft[k - 1] + ft[k])
        # keep the refined onset near the split (within a few days)
        split_onset = 0.5 * (ft[k - 1] + ft[k])
        if abs(onset - split_onset) > 5.0:
            onset = split_onset
        return ("step_stable", onset)
    return None


def rule_c_insufficient(act_t, act_y, bad, ft, fy):
    """Rule C: a clear upward departure only at the very end, with 2-5
    elevated active readings (glitches excluded) and under 7 days from
    the departure midpoint to the last active reading."""
    na = len(act_t)
    if na < 15:
        return False
    # baseline from the bulk of the series, excluding the last 6 readings
    base = median(act_y[:-6]) if na > 12 else median(act_y)
    # earlier regime level, to reject a return to an earlier high regime
    q = max(5, na // 4)
    early = median(act_y[:q])
    # try tail lengths 5 down to 2 (fit-set readings at the end)
    nf = len(ft)
    for k in range(5, 1, -1):
        if nf < k + 6:
            continue
        tail = fy[-k:]
        if min(tail) < base + TAIL_MIN:
            continue
        # readings just before the tail must sit at the baseline
        pre_tail = fy[-k - 5:-k] if nf >= k + 5 else fy[: nf - k]
        if pre_tail and median(pre_tail) > base + TAIL_MIN:
            continue
        tail_level = median(tail)
        if abs(tail_level - early) < 0.15:
            continue  # return to an earlier high regime, not a departure
        # midpoint between last pre-departure active reading and first
        # elevated tail reading, using full active timestamps
        t_first_tail = ft[-k]
        # last active reading strictly before the tail start
        pre_times = [t for t in act_t if t < t_first_tail]
        if not pre_times:
            continue
        t_last_pre = pre_times[-1]
        mid = 0.5 * (t_last_pre + t_first_tail)
        if act_t[-1] - mid < 7.0:
            return True
    return False


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[: -len(".in")]
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, stem + ".out")
        label, onset = "no_change", None
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                data = json.load(f)
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "no_change", None
        if onset is not None:
            onset = round(float(onset), 4)
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
