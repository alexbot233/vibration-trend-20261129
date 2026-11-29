"""Vibration trend classifier: reads <id>.in files and writes <id>.out answers."""
import json
import math
import os


def q(xs, p):
    """Linear-interpolated quantile."""
    s = sorted(xs)
    if not s:
        return 0.0
    k = (len(s) - 1) * p
    i = int(k)
    j = min(i + 1, len(s) - 1)
    return s[i] + (s[j] - s[i]) * (k - i)


def floor_cut(v):
    """Split off a tight low cluster of inactive floor readings, if one exists."""
    s = sorted(v)
    n = len(s)
    best, cut = 0.0, 0
    for k in range(1, n - 1):
        if s[k - 1] > 6 * s[0] or s[k] <= 2.5 * s[k - 1]:
            continue
        r = s[k] / s[k - 1]
        if r > best:
            best, cut = r, k
    return cut if best >= 3 else 0


def tail_info(ta, va, base, noise):
    """First index of the final elevated region, its reading count, its level."""
    thr = base + max(3 * noise, 0.15 * base)
    m = len(va)
    sm = [q(va[max(0, i - 2):i + 3], 0.5) for i in range(m)]
    s = m
    while s and sm[s - 1] > thr:
        s -= 1
    return s, sum(x > thr for x in sm[s:]), thr


def spike_run(ta, va, b):
    """A multi-reading, multi-day elevated group that returns to the old level."""
    m = len(va)
    thr = 1.45 * b
    runs = []
    i = 0
    while i < m:
        if va[i] <= thr:
            i += 1
            continue
        last = i
        k = i + 1
        while k < m:
            if va[k] > thr:
                last, k = k, k + 1
            elif k + 1 < m and va[k + 1] > thr:  # tolerate one low reading
                k += 2
            else:
                break
        runs.append((i, last))
        i = last + 1
    best = None
    for a, z in runs:
        if a == 0 or z >= m - 3 or z - a + 1 < 3 or ta[z] - ta[a] < 1.5:
            continue
        peak = max(va[a:z + 1])
        first = q(va[a:a + 3], 0.6)
        if first >= 0.85 * peak and first > 1.3 * va[z]:  # decaying restart transient
            continue
        pre = q(va[max(0, a - 12):a], 0.6)
        post = q(va[z + 1:], 0.6)
        if (peak > 1.5 * pre and peak > 1.3 * post and post < 0.85 * peak
                and post < 1.3 * pre and post < 1.35 * b
                and q(va[z + 1:], 0.8) < 1.4 * pre):
            score = (ta[z] - ta[a]) * peak / min(pre, post)
            if best is None or score > best[0]:
                best = (score, a, z)
    return (best[1], best[2]) if best else None


def confirmed(ta, va, a):
    """Enough active readings on both sides of a change, with long enough spans."""
    return a >= 6 and ta[a - 1] - ta[0] >= 10 and len(va) - a >= 7 and ta[-1] - ta[a] >= 14


def onset_index(ta, va, target):
    """First sustained reading above the target with a higher level after it."""
    m = len(va)
    gaps = [ta[i + 1] - ta[i] for i in range(m - 1)]
    above = [0] * (m + 1)  # suffix counts; avoid sorting long tails
    for i in range(m - 1, -1, -1):
        above[i] = above[i + 1] + (va[i] > target)
    for i in range(6, m - 6):
        lim = max(14.0, 9.0 * q(gaps[max(0, i - 5):min(m - 1, i + 8)], 0.5))
        if ta[min(i + 8, m - 1)] - ta[i] > lim or va[i] < target:
            continue
        if (q(va[i:i + 7], 0.5) > target and q(va[i + 1:i + 9], 0.6) > target
                and 2 * above[i + 1] > m - i - 1 and confirmed(ta, va, i)):
            return i
    return None


def fit_start(ta, va, j, pre, late):
    """Extrapolate a gradual ramp/acceleration back to its starting level."""
    if va[j] > pre + 0.6 * (late - pre):  # abrupt jump: no ramp to extrapolate
        return None
    a, z = max(6, j - 2), min(len(va), j + 9)
    xs, ys = ta[a:z], va[a:z]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    den = sum((x - mx) ** 2 for x in xs)
    if not den:
        return None
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
    if slope <= 0:
        return None
    t0 = mx + (pre - my) / slope
    return t0 if ta[j] - 25 <= t0 <= ta[j] else None


def rise_start(ta, va, base, j):
    """Back-extrapolate the first sustained local rise to the earlier baseline."""
    m = len(va)
    sl = []
    for i in range(m):
        a, z = max(0, i - 5), min(m, i + 6)
        xs, ys = ta[a:z], va[a:z]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        den = sum((x - mx) ** 2 for x in xs)
        sl.append((sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den, mx, my)
                  if den else (0.0, mx, my))
    old = [x[0] for x in sl[5:max(10, m // 4)]]
    old_med = q(old, 0.5)
    sd = 1.4826 * q([abs(x - old_med) for x in old], 0.5)
    thr = max(2 * sd, 0.002 * base)
    for i in range(6, min(m - 8, j + 11)):
        if all(x[0] > thr for x in sl[i:i + 4]):
            slope, mx, my = sl[i]
            return mx + (base - my) / slope
    return None


def rising_trend(ta, va):
    """Does the level still climb near the end, rather than holding a plateau?"""
    end = ta[-1]
    bs = []
    for a, b in ((end - 24, end - 16), (end - 16, end - 8), (end - 8, end + 1)):
        w = [v for t, v in zip(ta, va) if a <= t < b]
        bs.append(q(w, 0.5) if len(w) >= 2 else None)
    if None not in bs:
        return bs[1] > 1.05 * bs[0] and bs[2] > 1.05 * bs[1]
    return q(va[-8:], 0.5) > 1.12 * q(va[-16:-8], 0.5)


def classify(t, v):
    p = sorted((x, y) for x, y in zip(t or (), v or ())
               if isinstance(x, (int, float)) and isinstance(y, (int, float))
               and math.isfinite(x) and math.isfinite(y))  # tolerate unsorted input
    if len(p) < 4:  # tiny input: no change can be confirmed
        return 'insufficient_data', None
    t = [x for x, _ in p]
    v = [y for _, y in p]
    cut = floor_cut(v)
    floor = sorted(v)[cut - 1] if cut else float('-inf')
    idx = [i for i, x in enumerate(v) if x > floor]
    ta = [t[i] for i in idx]
    va = [v[i] for i in idx]
    m = len(va)
    if not m or m < 15 or ta[-1] - ta[0] < 14:  # rules A and B
        return 'insufficient_data', None

    def out(label, x=None):
        return label, None if x is None else min(max(x, ta[0]), ta[-1])

    early = va[:max(5, min(20, m // 4))]
    med, high = q(early, 0.5), q(early, 0.7)
    bimodal = high > 1.5 * med
    base = q(early, 0.8 if bimodal else 0.55)
    noise = 1.4826 * q([abs(x - med) for x in early], 0.5)
    late = q(va[-max(5, min(15, m // 4)):], 0.8 if bimodal else 0.6)

    spike = spike_run(ta, va, base)
    if spike is not None:
        a, z = spike
        return out('spike_recovery', (ta[a - 1] + ta[a]) / 2) if confirmed(ta, va, a) else ('insufficient_data', None)

    s, k, thr = tail_info(ta, va, base, noise)
    if k >= 2 and (k <= 6 or ta[-1] - ta[s] < 14) and (not s or q(va[:s], 0.6) <= thr):
        return 'insufficient_data', None  # rule C / ambiguous short tail

    if late / base < 1.14:
        return 'no_change', None

    middle = q(va[m // 3:2 * m // 3], 0.5)
    rising = rising_trend(ta, va) or (middle > 1.3 * base and late > 1.17 * middle)
    target = (base + max(0.03 * (late - base), 1.3 * noise) if rising
              else base + 0.35 * (late - base))
    j = onset_index(ta, va, target)
    if j is None:
        return ('insufficient_data', None) if k >= 2 else ('no_change', None)
    if not confirmed(ta, va, j):
        return 'insufficient_data', None
    onset = ta[j] if ta[j] - ta[j - 1] > 8 else (ta[j - 1] + ta[j]) / 2
    t0 = fit_start(ta, va, j, q(va[max(0, j - 15):j], 0.6), late)
    if rising:
        st = rise_start(ta, va, base, j)
        if st is not None and st <= ta[j] and (st >= ta[j] - 8 or noise > 0.08 * base):
            onset = max(ta[j] - 12, st)
        elif t0 is not None and ta[j] - t0 <= 12:
            onset = t0
    elif t0 is not None and ta[j] - t0 <= 8:
        onset = t0
    return out('sustained_rise' if rising else 'step_stable', onset)


def main():
    indir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outdir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(outdir, exist_ok=True)
    for name in sorted(os.listdir(indir)):
        if not name.endswith('.in'):
            continue
        with open(os.path.join(indir, name), encoding='utf-8') as f:
            try:
                data = json.loads(f.readline())
            except ValueError:
                data = {}
        if not isinstance(data, dict):
            data = {}
        label, onset = classify(data.get('timestamps'), data.get('values'))
        answer = json.dumps({'label': label, 'onset_time': onset}, separators=(',', ':'))
        with open(os.path.join(outdir, name[:-3] + '.out'), 'w', encoding='utf-8') as f:
            f.write(answer + '\n')


if __name__ == '__main__':
    main()
