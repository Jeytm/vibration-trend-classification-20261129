"""Vibration trend classification and onset estimation.

Reads one irregularly sampled vibration series per case and writes one
answer per case: {"label": ..., "onset_time": ...}.

Input: a UTF-8 JSON line {"timestamps": [...], "values": [...]} read from a
.in file in MAKEFUN_INPUT_DIR (default /input).  Times are strictly
increasing elapsed days; values are positive amplitudes.

Output: a UTF-8 JSON line with exactly the keys "label" and "onset_time"
written to the matching .out file in MAKEFUN_OUTPUT_DIR (default /output).

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data (rules A/B/C of the brief).

Method (pure Python 3.13 standard library, deterministic, no network):
  1. Work in log10 amplitude so multiplicative levels become additive.
  2. Drop inactive (floor) readings: 7-day bins whose 90th percentile sits
     a factor 10 below the series' high level mark inactive blocks, plus
     short runs of consecutive very low readings spanning days.  Floor
     readings leave the active count/span; isolated wild readings
     (glitches) and brief restart transients still count as active
     timestamps but leave level fitting.
  3. Two trailing 75th-percentile smoothers track the high operating
     level: a long one for the start level, immune to brief restart
     transients, and a short one for peaks and onset, responsive to real
     changes.  Their windows shrink for short series so they cannot look
     past a change.
  4. Compare start level, end level and mid peak: a lasting end elevation
     is a step (one sharp, persistent jump and a flat level after it, even
     a slow ramp ends) or a sustained rise (the level keeps climbing to
     the end, judged by comparing the level just after the jump with the
     level at the end); an elevation that returns to baseline is a spike;
     neither is no change.  A clear elevation confined to the last few
     readings is checked directly (rule C), reading the run off the
     smoother so a recurring operating level cannot fake a departure.
  5. A change is confirmed only with enough post-onset active readings
     spanning enough days, else insufficient_data (rules B/C).
  6. Onset: for a step, the midpoint around the best jump.  For a gradual
     change, the breakpoint of a flat-then-rising fit — flat at the
     baseline before the breakpoint (scored in relative value terms above
     a small hinge, so an early rise counts even while it is still a
     small log departure) and linear after it, up to just past the
     half-elevation crossing — and the onset is the midpoint between the
     readings either side of the breakpoint.  The checker allows +-4 days
     around the readings bracketing the true onset.
"""

import json
import math
import os
import sys
from bisect import bisect_left, insort
from collections import deque

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

# --- tunables (log10 units unless noted) -----------------------------------
BIN_DAYS = 7.0          # time bin for inactive-block detection
FLOOR_GAP = 1.0         # a bin is inactive when its p90 is this far below q90
LOW_OFF = 0.5           # "low" reading: below q90 - LOW_OFF
GLITCH_DEV = 0.7        # |deviation from rolling median| marking a glitch
GLITCH_NB = 0.35        # neighbours must be this calm for it to be a glitch
LONG_W = 31             # trailing window of the level smoother
SHORT_W = 9             # trailing window of the onset/peak smoother
SMOOTH_PCT = 75.0       # percentile of both smoothers (tracks the high level)
E_MIN = 0.055            # end elevation (log10) that counts as a change
HINGE = 0.04             # relative departure over baseline that counts in the onset fit
SPIKE_M_MIN = 0.10      # peak elevation above both ends that counts as a spike
SPIKE_END_FRAC = 0.5    # spike end elevation must be under this share of peak
LATE_RISE_MAX = 0.06    # late rise (log10) under which a level has flattened
SPIKE_MIN_COUNT = 6     # readings above half-peak needed for a spike
SPIKE_MIN_SPAN = 7.0    # days above half-peak needed for a spike
CONFIRM_COUNT = 6       # post-onset active readings needed to confirm a change
CONFIRM_SPAN = 12.0     # post-onset active span (days) needed to confirm


def median(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return float("nan")
    if n % 2:
        return xs[n // 2]
    return 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def quantile(xs, q):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    if len(xs) == 1:
        return xs[0]
    pos = q * (len(xs) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(xs) - 1)
    frac = pos - lo
    return xs[lo] * (1.0 - frac) + xs[hi] * frac


def rolling_percentile(vals, window, pct):
    """Trailing rolling percentile: out[i] uses vals[max(0, i-window+1):i+1].

    For the first readings the window grows forward (vals[0:i+window]) so
    the smoother has a stable value from the start instead of a noisy
    few-reading percentile.
    """
    n = len(vals)
    out = []
    # forward-filled start: the first readings all use the first full
    # window, so the smoother has a stable value from the start instead
    # of a noisy few-reading percentile (and a window that looks ahead
    # into a change further down the series).
    for i in range(min(n, window - 1)):
        out.append(quantile(vals[0:window], pct / 100.0))
    buf = []
    idx = deque()
    for i, v in enumerate(vals):
        insort(buf, v)
        idx.append(v)
        if len(idx) > window:
            old = idx.popleft()
            del buf[bisect_left(buf, old)]
        if i < window - 1:
            continue  # already emitted above
        k = len(buf)
        pos = pct / 100.0 * (k - 1)
        lo = int(math.floor(pos))
        hi = min(lo + 1, k - 1)
        frac = pos - lo
        out.append(buf[lo] * (1.0 - frac) + buf[hi] * frac)
    return out


def rolling_median(vals, window):
    """Centred rolling median: out[i] uses vals[max(0, i-h):i+h+1]."""
    n = len(vals)
    h = window // 2
    return [median(vals[max(0, i - h):min(n, i + h + 1)]) for i in range(n)]


# --- step 2: floor / glitch separation -------------------------------------

def detect_floor(t, y):
    """True for readings logged while the sensor was inactive (floor level)."""
    n = len(y)
    floor = [False] * n
    if n < 4:
        return floor
    q90 = quantile(y, 0.90)
    theta = q90 - LOW_OFF

    # (a) inactive blocks: 7-day bins whose p90 sits far below the high level
    t0 = t[0]
    bins = {}
    for i in range(n):
        bins.setdefault(int((t[i] - t0) / BIN_DAYS), []).append(i)
    for idxs in bins.values():
        if len(idxs) < 2:
            continue
        if quantile([y[i] for i in idxs], 0.90) < q90 - FLOOR_GAP:
            for i in idxs:
                if y[i] < q90 - FLOOR_GAP:
                    floor[i] = True

    # (b) short inactive blocks: a run of >=4 consecutive low readings that
    # spans days (or >=8 readings), with a much higher level around it.
    # (A lone low reading is a glitch; interleaved lows are an operating
    # level, not a block.)
    i = 0
    while i < n:
        if y[i] >= theta:
            i += 1
            continue
        j = i
        while j + 1 < n and y[j + 1] < theta:
            j += 1
        run = list(range(i, j + 1))
        span = t[j] - t[i] if j > i else 0.0
        if len(run) >= 4 and (span >= 1.0 or len(run) >= 8):
            wlo = max(0, i - 10)
            whi = min(n, j + 11)
            if quantile(y[wlo:whi], 0.90) - median([y[k] for k in run]) > FLOOR_GAP:
                for k in run:
                    floor[k] = True
        i = j + 1
    return floor


def detect_glitch(ya):
    """True for isolated readings wildly off the local level (both directions)."""
    n = len(ya)
    glitch = [False] * n
    if n < 5:
        return glitch
    med = rolling_median(ya, 15)
    dev = [ya[i] - med[i] for i in range(n)]
    for i in range(n):
        if abs(dev[i]) <= GLITCH_DEV:
            continue
        nb = dev[max(0, i - 3):i] + dev[i + 1:i + 4]
        if nb and abs(median(nb)) < GLITCH_NB:
            glitch[i] = True
    return glitch


def detect_transient(ya, allowed=None):
    """True for a brief excursion that decays back to the local level.

    A restart transient raises values for a few readings and then returns;
    a step stays up and a spike stays up for many readings, so a short run
    (2-6 readings) whose following readings are back at baseline is a
    transient, not a change.  Transients stay active timestamps but leave
    level fitting, so they cannot inflate the start level or fake a peak.

    A transient only makes sense after a restart, so a run is flaggable
    only if it starts near the series start or shortly after a gap in the
    readings (inactive block / missing data); ``allowed`` marks those
    readings (pass None to allow everywhere).  Once flagged, the run
    extends over the decaying tail (readings still > 0.06 log above the
    median) so the decay does not inflate the start level.
    """
    n = len(ya)
    tr = [False] * n
    if n < 8:
        return tr
    if allowed is None:
        allowed = [True] * n
    med = rolling_median(ya, 15)
    dev = [ya[i] - med[i] for i in range(n)]
    i = 0
    while i < n:
        if abs(dev[i]) <= 0.12:
            i += 1
            continue
        sgn = 1 if dev[i] > 0 else -1
        j = i
        while j + 1 < n and dev[j + 1] * sgn > 0.12:
            j += 1
        if 2 <= j - i + 1 <= 6:
            nxt = dev[j + 1:j + 4]
            if nxt and abs(median(nxt)) < 0.06:
                if any(allowed[max(0, i - 5):i + 1]):
                    # extend over the decaying tail
                    k = j + 1
                    while k < n and dev[k] * sgn > 0.06:
                        j = k
                        k += 1
                    for k in range(i, j + 1):
                        tr[k] = True
        i = j + 1
    return tr


def onset_breakpoint(tf, s, l0, elev):
    """Onset of a gradual change: the breakpoint of a flat-then-rising fit.

    A level threshold cannot locate a slow or accelerating rise (the level
    stays near baseline long after the rise begins, and the pre-change
    level itself wanders), so fit the smoothed series from the start to
    the half-elevation crossing as flat at the baseline level before a
    breakpoint and linear after it, and take the breakpoint that
    minimises the squared residuals.

    The rising part is fitted linearly over the readings from the
    breakpoint to just past the half-elevation crossing: a long window,
    so a breakpoint far too early (whose rising part must cover the
    flat baseline too) is penalised.  Prefix sums make every candidate
    O(1), so the whole series before the crossing is searched.
    Returns the midpoint between the readings either side of the breakpoint.
    """
    nf = len(tf)
    if nf < 4:
        return tf[0]
    half = l0 + 0.5 * elev
    c = None
    for i in range(nf):
        if s[i] >= half:
            c = i
            break
    if c is None:
        c = max(range(nf), key=lambda i: s[i])
    end = min(nf - 1, c + 5)
    # prefix sums: hinged relative departure from baseline, and the sums
    # a linear fit needs
    v0 = 10.0 ** l0
    rel = [((10.0 ** x) - v0) / v0 for x in s]
    pre = [0.0] * (nf + 1)
    sx = [0.0] * (nf + 1)
    sxx = [0.0] * (nf + 1)
    sy = [0.0] * (nf + 1)
    syy = [0.0] * (nf + 1)
    sxy = [0.0] * (nf + 1)
    for i in range(nf):
        h = rel[i] - HINGE
        pre[i + 1] = pre[i] + (h * h if h > 0 else 0.0)
        x = tf[i]
        y = s[i]
        sx[i + 1] = sx[i] + x
        sxx[i + 1] = sxx[i] + x * x
        sy[i + 1] = sy[i] + y
        syy[i + 1] = syy[i] + y * y
        sxy[i + 1] = sxy[i] + x * y

    def lin_sse(j, m):
        n = m - j + 1
        if n < 2:
            return 0.0
        X = sx[m + 1] - sx[j]
        XX = sxx[m + 1] - sxx[j]
        Y = sy[m + 1] - sy[j]
        YY = syy[m + 1] - syy[j]
        XY = sxy[m + 1] - sxy[j]
        den = n * XX - X * X
        if den <= 0:
            return max(0.0, YY - Y * Y / n)
        slope = (n * XY - X * Y) / den
        inter = (Y - slope * X) / n
        val = (YY - 2 * inter * Y - 2 * slope * XY + n * inter * inter
               + 2 * inter * slope * X + slope * slope * XX)
        return max(0.0, val)

    def score(j):
        return pre[j] + lin_sse(j, end)

    step = max(1, c // 120)
    cands = list(range(0, c + 1, step))
    if cands[-1] != c:
        cands.append(c)
    best_j, best_sc = cands[0], score(cands[0])
    for j in cands[1:]:
        sc = score(j)
        if sc < best_sc:
            best_sc, best_j = sc, j
    lo = max(0, best_j - step)
    hi = min(c, best_j + step)
    for j in range(lo, hi + 1):
        sc = score(j)
        if sc < best_sc:
            best_sc, best_j = sc, j
    j = best_j
    if j <= 0:
        return tf[0]
    if j >= nf:
        return tf[-1]
    return 0.5 * (tf[j - 1] + tf[j])


# --- step 3-6: classify one series -----------------------------------------

def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    y = [math.log10(max(x, 1e-300)) for x in v]

    floor = detect_floor(t, y)
    active_idx = [i for i in range(n) if not floor[i]]
    if len(active_idx) < 15:
        return "insufficient_data", None
    ta = [t[i] for i in active_idx]
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    ya = [y[i] for i in active_idx]
    glitch = detect_glitch(ya)
    # a transient only makes sense after a restart: the series start, or
    # shortly after a gap in the active readings (inactive block / missing
    # data).  Readings in those zones are the only ones a run may start in.
    na = len(ta)
    allowed = [False] * na
    for i in range(na):
        if i < 10:
            allowed[i] = True
        elif (active_idx[i] - active_idx[i - 1] > 1
              or ta[i] - ta[i - 1] > 3.0):
            for k in range(i, min(na, i + 5)):
                allowed[k] = True
    transient = detect_transient(ya, allowed)
    fit = [(ta[i], ya[i]) for i in range(len(ta))
           if not glitch[i] and not transient[i]]
    if len(fit) < 10:
        return "insufficient_data", None
    tf = [p[0] for p in fit]
    yf = [p[1] for p in fit]
    nf = len(fit)

    # smoothers: long window for the start level, short window for peaks/onset
    # (windows shrink for short series so they cannot look past a change)
    lw = min(LONG_W, max(9, nf // 3))
    sw = min(SHORT_W, max(5, nf // 5))
    s_long = rolling_percentile(yf, lw, SMOOTH_PCT)
    s_short = rolling_percentile(yf, sw, SMOOTH_PCT)
    k0 = max(3, nf // 5)
    # start level from the long smoother once its window has filled
    start = min(8, nf - 1)
    l0 = median(s_long[start:start + k0])
    # end level from the raw last readings: a trailing smoother would still
    # be looking back into a spike that ended shortly before the series end
    l1 = quantile(yf[-k0:], 0.75)
    e = l1 - l0
    # peak from the short smoother, skipping only the opening readings where
    # a restart transient may sit (transients are filtered, this is a guard)
    pk_lo = min(6, nf - 1)
    peak = max(s_short[pk_lo:]) if pk_lo < nf else max(s_short)
    m_above_ends = peak - max(l0, l1)
    m_above_start = peak - l0

    # best single jump (6-reading medians either side), guarded: the level
    # before it must sit near the start baseline (not a floor recovery) and
    # the new level must persist (not a restart transient)
    best_j, best_jump = 0, 0.0
    for j in range(6, nf - 6):
        pre = median(yf[j - 6:j])
        if abs(pre - l0) > 0.25:
            continue
        post = median(yf[j:j + 6])
        jump = post - pre
        if jump <= best_jump:
            continue
        post2 = yf[j + 6:min(nf, j + 18)]
        if len(post2) < 3:
            continue
        if median(post2) - pre < 0.6 * jump:
            continue
        best_jump, best_j = jump, j
    post = yf[best_j:]
    # is the level still rising at the end?  A step flattens after its
    # transition (even a slow ramp ends), a rise keeps climbing.  Compare
    # the level just after the jump (skipping the transition itself) with
    # the level at the end, using medians so a few noisy readings cannot
    # fake a rise.  Bands are anchored to the jump, not to fixed
    # fractions of the series, so a transition sitting inside a fixed
    # band cannot inflate the comparison.
    late_rise = 0.0
    if best_j > 0 and nf - best_j > 12:
        q2 = max(8, nf // 8)
        early = yf[best_j + 6:best_j + 6 + q2]
        late = yf[-q2:]
        if early and late:
            late_rise = median(late) - median(early)

    def spike_sustained(level, elev):
        """True when readings stay above half the elevation for days."""
        thr = level + 0.5 * elev
        idx = [i for i in range(nf) if yf[i] > thr]
        if len(idx) < SPIKE_MIN_COUNT:
            return False
        return tf[idx[-1]] - tf[idx[0]] >= SPIKE_MIN_SPAN

    # ---- tail departure (rule C) -----------------------------------------
    # A clear elevation confined to the last few readings does not move the
    # end level (it is too small a share of the last readings), so check
    # it directly: too little post-onset data to confirm a change means
    # insufficient_data, enough means a late step.  The departure is
    # detected on the raw readings, but the run and the level before it
    # are read off the smoother: in a series with recurring operating
    # levels the raw tail alternates high/low, so a raw walk-back would
    # mistake the normal alternating tail for a late departure.
    tail_n = min(5, nf)
    if median(yf[-tail_n:]) - l0 > 0.12 and nf >= 3:
        dep = nf - 1
        while dep > 0 and s_short[dep - 1] > l0 + 0.08:
            dep -= 1
        if 0 < dep and nf - dep <= 8:
            pre_tail = s_short[max(0, dep - 3):dep]
            if pre_tail and median(pre_tail) < l0 + 0.05:
                onset_c = 0.5 * (tf[dep - 1] + tf[dep])
                pc = sum(1 for x in ta if x >= onset_c)
                ps = ta[-1] - onset_c
                if pc < CONFIRM_COUNT or ps < CONFIRM_SPAN:
                    return "insufficient_data", None
                return "step_stable", round(float(onset_c), 4)

    # ---- label ------------------------------------------------------------
    label = None
    elev = 0.0  # elevation the onset breakpoint measures against
    if e > E_MIN:
        # ends elevated: spike that mostly recovered, else step or rise
        if (m_above_start > SPIKE_M_MIN and e < SPIKE_END_FRAC * m_above_start
                and spike_sustained(l0, m_above_start)):
            label = "spike_recovery"
            elev = m_above_start
        elif best_jump >= 0.3 * e and late_rise < LATE_RISE_MAX:
            label = "step_stable"
            elev = e
        else:
            label = "sustained_rise"
            elev = e
    else:
        if m_above_ends > SPIKE_M_MIN and spike_sustained(max(l0, l1), m_above_ends):
            label = "spike_recovery"
            elev = m_above_ends
        if label is None:
            label = "no_change"

    if label == "no_change":
        return "no_change", None

    # ---- onset ------------------------------------------------------------
    if label == "step_stable" and best_j > 0:
        onset = 0.5 * (tf[best_j - 1] + tf[best_j])
    else:
        # gradual change: the breakpoint of a flat-then-rising fit
        onset = onset_breakpoint(tf, s_short, l0, elev)
    onset = round(float(onset), 4)

    # ---- confirmation (rules B/C): enough post-onset active data ---------
    post_count = sum(1 for x in ta if x >= onset)
    post_span = ta[-1] - onset if ta else 0.0
    if post_count < CONFIRM_COUNT or post_span < CONFIRM_SPAN:
        return "insufficient_data", None
    return label, onset


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not names:
        sys.stderr.write("no .in files in %s\n" % in_dir)
        return 1
    for name in names:
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
