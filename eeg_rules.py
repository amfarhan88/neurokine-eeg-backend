"""Workshop-derived refinement rules for eeg_report.py (10th National EEG Workshop notes in docs/workshop_notes).
All functions are CANDIDATE detectors: the reporting physician confirms every statement.
"""
import numpy as np

FS = 256
# transverse bipolar chains (for the end-of-chain check): chain order left -> right
TRANSVERSE = [["F7", "Fp1", "Fp2", "F8"], ["F7", "F3", "Fz", "F4", "F8"], ["T3", "C3", "Cz", "C4", "T4"], ["T5", "P3", "Pz", "P4", "T6"], ["O1", "O2"]]
END_CHAIN = {"FP1", "FP2", "O1", "O2", "F7", "F8", "T3", "T4", "T5", "T6"}


def _idx(labels, lab):
    return labels.index(lab) if lab in labels else None


def event_criteria(e, X, labels, carM, car_names):
    """Six IFCN-style criteria (Beniczky 2017) as far as they can be measured from the trace."""
    ci = _idx(labels, e["ch"])
    if ci is None:
        return {"n": 0}
    x = X[ci]; i0 = int(e["t"] * FS)
    a0, a1 = max(0, i0 - 3 * FS), min(len(x), i0 + 3 * FS)
    seg = x[a0:a1]; sig = float(np.median(np.abs(seg - np.median(seg))) * 1.4826) + 1e-6
    ratio = e["amp"] / sig
    pre = x[max(0, i0 - FS):max(1, i0 - int(0.2 * FS))]; post = x[i0 + int(0.1 * FS):i0 + int(0.6 * FS)]
    rms = lambda v: float(np.sqrt(np.mean(v ** 2))) if len(v) else 0.0
    field = 0
    if carM is not None:
        w = np.abs(carM[:, max(0, i0 - 6):i0 + 7]).max(1); field = int((w >= 0.3 * w.max()).sum())
    win = x[max(0, i0 - int(0.1 * FS)):i0 + int(0.1 * FS)]
    cross = int((np.diff(np.sign(win - np.mean(win))) != 0).sum()) if len(win) > 3 else 0
    c = {
        "spiky": e["width"] < 200 and ratio >= 2.5,
        "after_slow": bool(e.get("sw")),
        "field": e["n"] >= 3 or field >= 3,
        "differs": ratio >= 4,
        "disrupts": rms(post) > 1.3 * rms(pre) if len(pre) and len(post) else False,
        "multiphasic": cross >= 2,
    }
    c["n"] = sum(c.values())
    c["heavy"] = c["spiky"] and c["after_slow"] and c["field"]
    return c


def refine_events(strong, X, labels, carM, car_names, drowsy, sw_epoch_sec=2.0):
    """IFCN counting rule, benign-variant exclusion and end-of-chain (transverse) check. Returns (kept, info)."""
    info = {"ifcn_rejected": 0, "mimic": {}, "eoc_resolved": 0, "eoc_open": 0}
    for e in strong:
        i0 = int(e["t"] * FS)
        e["pol"] = 0
        if carM is not None and e.get("focus") in car_names:
            e["pol"] = float(np.sign(carM[car_names.index(e["focus"]), i0]))
        ep = min(int(e["t"] // sw_epoch_sec), len(drowsy) - 1)
        e["drowsy"] = bool(drowsy[ep]) if len(drowsy) else False
        e["crit"] = event_criteria(e, X, labels, carM, car_names)
    # benign variants: no after-coming slow wave, typical state/site/size (lectures 05, 02)
    kept = []
    for e in strong:
        tag = None
        if not e["crit"].get("after_slow"):
            if e["f_reg"] == "posterior" and e["drowsy"] and e["pol"] > 0 and 80 <= e["width"] <= 200 and 50 <= e["amp"] <= 100:
                tag = "POSTS"
            elif e["f_reg"] == "temporal" and e["drowsy"] and 60 <= e["amp"] <= 200 and e["n"] <= 2:
                tag = "wicket spike"
            elif e["f_reg"] == "central" and not e["drowsy"] and e["n"] <= 2 and e["amp"] < 80:
                tag = "mu-like"
        if tag:
            info["mimic"][tag] = info["mimic"].get(tag, 0) + 1
        else:
            kept.append(e)
    # IFCN counting rule for doubtful transients only (lecture 18)
    sure = lambda e: e["n"] >= 3 and e["crit"].get("after_slow") and e["amp"] >= 100
    doubt = [e for e in kept if not sure(e)]
    nB = sum(e["crit"].get("heavy", False) for e in doubt)
    nC = sum(e["crit"].get("n", 0) >= 4 for e in doubt)
    nD = sum(e["crit"].get("n", 0) >= 3 for e in doubt)
    out = []
    for e in kept:
        if sure(e):
            out.append(e); continue
        c = e["crit"].get("n", 0)
        ok = c >= 5 or (e["crit"].get("heavy") and nB >= 2) or (c >= 4 and nC >= 4) or (c >= 3 and nD >= 5)
        if ok:
            out.append(e)
        else:
            info["ifcn_rejected"] += 1
    # end-of-chain: does the focus electrode reverse across the transverse chain? (needs referential data)
    if carM is not None:
        for e in out:
            f = str(e.get("focus") or "").upper()
            if f not in END_CHAIN:
                continue
            i0 = int(e["t"] * FS); names = [n.upper() for n in car_names]
            res = None
            for ch in TRANSVERSE:
                chu = [c.upper() for c in ch]
                if f in chu and 0 < chu.index(f) < len(chu) - 1:
                    a, b, c = chu[chu.index(f) - 1], f, chu[chu.index(f) + 1]
                    if a in names and b in names and c in names:
                        v1 = carM[names.index(a), i0] - carM[names.index(b), i0]; v2 = carM[names.index(b), i0] - carM[names.index(c), i0]
                        res = bool(np.sign(v1) != np.sign(v2))
                        break
            e["eoc"] = "reversal" if res else "open"
            info["eoc_resolved" if res else "eoc_open"] += 1
    return out, info


def electrodecrement(X, labels, art_samples, side_of):
    """Sudden >50% fall of background amplitude lasting >=1 s versus the preceding 10 s (still >3 uV: attenuation, not silence)."""
    from scipy import signal as _sg
    X = _sg.sosfiltfilt(_sg.butter(3, [7.5, 13.5], btype="bandstop", fs=FS, output="sos"), X, axis=1)   # ignore alpha: eye opening is not electrodecrement
    W = FS // 2; nw = X.shape[1] // W
    R = np.sqrt((X[:, :nw * W].reshape(len(labels), nw, W) ** 2).mean(2))
    sd = np.array([side_of(l) for l in labels])
    groups = {"generalised": R.mean(0), "left": R[sd == "L"].mean(0) if (sd == "L").any() else None, "right": R[sd == "R"].mean(0) if (sd == "R").any() else None}
    out, i = [], 20
    art = np.array([art_samples[k * W:(k + 1) * W].mean() > 0.2 for k in range(nw)]) if len(art_samples) >= nw * W else np.zeros(nw, bool)
    while i < nw - 3:
        if art[i - 20:i + 3].mean() > 0.3:
            i += 1; continue
        g = groups["generalised"]; base = float(np.median(g[i - 20:i])); cur = float(g[i:i + 2].mean())
        hit = None
        if base >= 15 and cur < 0.5 * base and cur > 3:
            hit = "generalised"
        else:
            for k in ("left", "right"):
                v = groups[k]
                o = groups["right" if k == "left" else "left"]
                if v is None or o is None:
                    continue
                b1, c1 = float(np.median(v[i - 20:i])), float(v[i:i + 2].mean()); b2, c2 = float(np.median(o[i - 20:i])), float(o[i:i + 2].mean())
                if b1 >= 15 and c1 < 0.5 * b1 and c1 > 3 and c2 > 0.8 * b2:
                    hit = k
        if hit:
            out.append({"t": i * 0.5, "side": hit, "drop_pct": round(100 * (1 - cur / base)) if hit == "generalised" else None})
            i += 20
        else:
            i += 1
    return out[:5]


def sleep_indices(strong, drowsy, n_ep, total_sec):
    """Spike-wave index in sleep (ESES / EE-SWAS screen) and sleep:awake discharge-rate ratio."""
    nd = int(drowsy.sum())
    if nd < 30:
        return None
    ev_ep = {min(int(e["t"] // 2), n_ep - 1) for e in strong if e["crit"].get("after_slow") or e["gen"]}
    swi = 100 * sum(1 for ep in ev_ep if drowsy[ep]) / nd
    n_sleep = sum(1 for e in strong if e["drowsy"]); n_awake = len(strong) - n_sleep
    r_sleep = n_sleep / (nd * 2 / 60); r_awake = n_awake / (max(n_ep - nd, 1) * 2 / 60)
    return {"swi": round(swi), "rate_sleep": round(r_sleep, 1), "rate_awake": round(r_awake, 1), "drowsy_epochs": nd}


def rmtd(P, regs, sides, drowsy, clean, bp):
    """Rhythmic mid-temporal theta of drowsiness: narrow 5-7 Hz peak over temporal leads for >=3 consecutive epochs.
    Constant frequency = benign RMTD; frequency/amplitude that evolves = possible ictal rhythm (lecture 05/10)."""
    tem = np.where(regs == "temporal")[0]
    if len(tem) < 2:
        return []
    n_ep = P.shape[1]
    pk = np.zeros(n_ep); ok = np.zeros(n_ep, bool)
    for ep in range(n_ep):
        if not clean[ep]:
            continue
        p = P[tem, ep].mean(0)
        k = 10 + int(np.argmax(p[10:15])); peak = p[k - 1:k + 2].mean(); flank = (bp(p, 3.5, 4.5) + bp(p, 8, 9.5)) / 2.0
        if peak > 3 * max(flank, 1e-9) and bp(p, 5, 7.5) / (bp(p, 1, 30) + 1e-9) > 0.2:
            ok[ep] = True; pk[ep] = k / 2
    runs, i = [], 0
    while i < n_ep:
        if not ok[i]:
            i += 1; continue
        j = i
        while j + 1 < n_ep and ok[j + 1]:
            j += 1
        if j - i + 1 >= 3:
            f = pk[i:j + 1]; sd = float(f.std()); drift = float(f[-1] - f[0])
            runs.append({"t": i * 2.0, "dur": (j - i + 1) * 2.0, "hz": round(float(np.median(f)), 1), "stable": sd <= 0.5 and abs(drift) < 1.0,
                         "drowsy": bool(drowsy[i:j + 1].mean() > 0.5), "drift": round(drift, 1)})
        i = j + 1
    return runs[:4]


# ───────────── developmental / epileptic encephalopathy patterns (NIMHANS DEE deck, ILAE 2022 syndromes) ─────────────
def bs_metrics(X):
    """Burst-suppression durations from the 0.5 s RMS envelope (EIDEE: bursts 150-330 uV for 1-5 s, suppression <5-10 uV for 3-10 s)."""
    W = FS // 2; nw = X.shape[1] // W
    env = np.sqrt((X[:, :nw * W].reshape(len(X), nw, W) ** 2).mean(2)).mean(0)
    sup = env < 10
    runs = []; i = 0
    while i < nw:
        j = i
        while j + 1 < nw and sup[j + 1] == sup[i]:
            j += 1
        runs.append((bool(sup[i]), (j - i + 1) * 0.5)); i = j + 1
    s = [d for k, d in runs if k][1:-1] or [d for k, d in runs if k]; b = [d for k, d in runs if not k][1:-1] or [d for k, d in runs if not k]
    return {"suppression_s": round(float(np.median(s)), 1) if s else None, "burst_s": round(float(np.median(b)), 1) if b else None,
            "burst_uv": round(float(np.percentile(env[~sup], 90) * 2.8), 0) if (~sup).any() else None}


def paroxysmal_fast(X, art_samples, drowsy_t):
    """Generalised paroxysmal fast activity (>=10 Hz bursts, bilateral): LGS / sleep. Bandpass 10-25 Hz vs 30-70 Hz (muscle) in 0.5 s windows."""
    from scipy import signal as sg
    f1 = sg.sosfiltfilt(sg.butter(3, [10, 25], btype="band", fs=FS, output="sos"), X, axis=1)
    f2 = sg.sosfiltfilt(sg.butter(3, [30, 70], btype="band", fs=FS, output="sos"), X, axis=1)
    W = FS // 2; nw = X.shape[1] // W
    r1 = np.sqrt((f1[:, :nw * W].reshape(len(X), nw, W) ** 2).mean(2)); r2 = np.sqrt((f2[:, :nw * W].reshape(len(X), nw, W) ** 2).mean(2))
    g = r1.mean(0); base = np.median(g) + 1e-6
    frac = (r1 > 3 * np.median(r1, axis=1, keepdims=True) + 3).mean(0)
    ok = (g > 3 * base) & (frac >= 0.5) & (g / (r2.mean(0) + 1e-6) > 1.5) & (g > 5)
    if len(art_samples) >= nw * W:
        ok &= ~np.array([art_samples[k * W:(k + 1) * W].mean() > 0.2 for k in range(nw)])
    bursts, i = [], 0
    while i < nw:
        if not ok[i]:
            i += 1; continue
        j = i
        while j + 1 < nw and ok[j + 1]:
            j += 1
        d = (j - i + 1) * 0.5
        if 0.5 <= d <= 10:
            bursts.append({"t": i * 0.5, "dur": d, "sleep": bool(drowsy_t(i * 0.5))})
        i = j + 1
    return bursts


def hypsarrhythmia(age, strong, P, clean, bp, regs, rel_slow, ptp_med):
    """Candidate hypsarrhythmia: age <2 y, chaotic high-amplitude slowing, no organised rhythm, multifocal discharges."""
    if age is None or age >= 2 or not clean.any():
        return None
    foci = {(e["f_side"], e["f_reg"]) for e in strong}
    rate = len(strong)
    if rel_slow >= 0.6 and ptp_med >= 200 and len(foci) >= 3 and rate >= 5:
        return {"foci": len(foci), "amp_uv": int(ptp_med)}
    return None


def biparietal_theta(P, labels, drowsy, clean, bp):
    ix = [i for i, l in enumerate(labels) if l.upper().startswith(("P3-", "P4-")) and "O" in l.upper()]
    if len(ix) < 2:
        return None
    awake = clean & ~drowsy
    if awake.sum() < 10:
        return None
    hit = 0
    for ep in np.where(awake)[0]:
        p = P[ix, ep].mean(0); k = 8 + int(np.argmax(p[8:14])); peak = p[k - 1:k + 2].mean(); flank = (bp(p, 2.5, 3.5) + bp(p, 8, 9.5)) / 2
        if peak > 3 * max(flank, 1e-9) and bp(p, 4, 7) / (bp(p, 1, 30) + 1e-9) > 0.25:
            hit += 1
    pct = round(100 * hit / awake.sum())
    return {"pct": pct} if pct >= 40 else None


def run_frequency(ts):
    """Spike-wave run frequency at onset versus termination (Glut1 / absence: ~3.5 Hz falling to ~2.5 Hz)."""
    ts = np.asarray(ts)
    if len(ts) < 7:
        return None
    a = 1 / float(np.mean(np.diff(ts[:4]))); b = 1 / float(np.mean(np.diff(ts[-4:])))
    return {"start": round(a, 1), "end": round(b, 1)}


def syndrome_hints(age, m):
    """Pattern-level suggestions only; every one needs the clinical syndrome criteria (ILAE 2022)."""
    h = []
    if age is None:
        return h
    if age < 0.25 and m.get("burst_suppression"):
        h.append("Burst-suppression in an infant under 3 months: pattern compatible with early infantile DEE (Ohtahara / early myoclonic encephalopathy); look for KCNQ2, STXBP1, SCN2A and metabolic causes, and consider pyridoxine.")
    if age < 2 and m.get("hypsarrhythmia"):
        h.append("Chaotic high-amplitude multifocal pattern under 2 years: candidate hypsarrhythmia (infantile epileptic spasms syndrome); record a sleep EEG and watch for an electrodecremental response with spasms.")
    if age < 2 and m.get("electrodecrement") and not m.get("hypsarrhythmia"):
        h.append("Electrodecrement in an infant: correlate with video/EMG for epileptic spasms.")
    if m.get("slow_sw") and (m.get("pfa") or m.get("sleep_swi", 0) >= 50) and age < 18:
        h.append("Generalised slow spike-wave (<=2.5 Hz) with paroxysmal fast activity / sleep activation: pattern compatible with Lennox-Gastaut syndrome (needs multiple seizure types and cognitive impairment).")
    if 2 <= age <= 12 and m.get("sleep_swi", 0) >= 85:
        h.append("Spike-wave index in sleep 85% or more: DEE-SWAS / EE-SWAS pattern (check for regression); confirm in NREM stage 2 on a dedicated sleep recording.")
    if 1 <= age <= 10 and m.get("biparietal_theta") and m.get("gen_sw"):
        h.append("Monomorphic biparietal theta with generalised 2-6 Hz spike-wave bursts: compatible with epilepsy with myoclonic-atonic seizures (Doose); biparietal theta also occurs in normal drowsy children.")
    return h


# ───────────── NCSE screen: Salzburg / ACNS criteria (workshop lecture 08) ─────────────
def ncse_screen(strong, periodic, total_sec, abs_t=lambda e: e["t"]):
    """Screens the EEG part of the criteria; the clinical correlate and ASM response are supplied by the reporting physician.
    Segment = >=4 candidate discharges, gaps <=0.5 s. Primary class: >2.5 Hz for >=10 s. Status duration: one episode
    >=10 min, or >=12 min in a rolling hour (>=20%). Evolution: frequency / amplitude / spatial change across thirds."""
    ev = sorted(strong, key=lambda e: e["t"])
    segs, i = [], 0
    while i < len(ev):
        j = i
        while j + 1 < len(ev) and ev[j + 1]["t"] - ev[j]["t"] <= 0.5:
            j += 1
        n = j - i + 1
        if n >= 4:
            m = ev[i:j + 1]; t0, t1 = m[0]["t"], m[-1]["t"]; dur = t1 - t0
            if dur >= 2:
                segs.append({"t": round(t0, 1), "end": round(t1, 1), "dur": round(dur, 1), "n": n, "hz": round((n - 1) / dur, 2),
                             "gen": sum(e["gen"] for e in m) / n >= 0.5, "ev": m})
        i = j + 1
    for p in periodic:   # periodic discharges are <=2.5 Hz class patterns
        segs.append({"t": round(p["t"], 1), "end": round(p["t"] + p["dur"], 1), "dur": round(p["dur"], 1), "n": p["n"], "hz": p["hz"], "gen": p["kind"] == "GPDs", "ev": [], "periodic": True})

    def evolution(sg):
        m = sg["ev"]
        if len(m) < 9:
            return None
        th = np.array_split(np.arange(len(m)), 3); out = {}
        hz = [((len(ix) - 1) / max(m[ix[-1]]["t"] - m[ix[0]]["t"], 0.1)) for ix in th]
        am = [float(np.mean([m[k]["amp"] for k in ix])) for ix in th]
        sp = [len({(m[k].get("f_side"), m[k].get("f_reg")) for k in ix}) for ix in th]
        mono = lambda v: (v[0] < v[1] < v[2]) or (v[0] > v[1] > v[2])
        out["frequency"] = bool(mono(hz) and abs(hz[2] - hz[0]) >= 0.5)
        out["amplitude"] = bool(mono(am) and abs(am[2] - am[0]) / (am[0] + 1e-6) >= 0.3)
        out["spread"] = bool(sp[2] > sp[0])
        out["fluct"] = bool(not mono(hz) and (max(hz) - min(hz)) >= 0.5)
        out["any"] = out["frequency"] or out["amplitude"] or out["spread"]
        out["hz"] = [round(x, 1) for x in hz]
        return out

    fast = [s for s in segs if s["hz"] > 2.5 and not s.get("periodic") and s["dur"] >= 10]
    slow = [s for s in segs if s["hz"] <= 2.5 and s["dur"] >= 10]
    for sg in segs:
        sg["evolution"] = evolution(sg)
    burden = sum(s["dur"] for s in fast)
    burden_all = sum(s["dur"] for s in fast + slow)
    longest = max([s["dur"] for s in fast + slow] or [0])
    # rolling-hour burden (the record may be shorter than an hour: then the whole record is the window)
    win = min(total_sec, 3600.0)
    best = 0.0
    for s0 in segs:
        a = s0["t"]; b = a + win
        best = max(best, sum(max(0, min(s["end"], b) - max(s["t"], a)) for s in fast + slow))
    status_dur = longest >= 600 or (best >= 720 and best / win >= 0.2)
    clean = [{k: v for k, v in s.items() if k != "ev"} for s in segs]
    return {"segments": clean[:8], "primary": bool(fast), "pattern_le_2_5": bool(slow), "evolution": any((s["evolution"] or {}).get("any") for s in fast + slow),
            "fluctuation": any((s["evolution"] or {}).get("fluct") for s in fast + slow), "status_duration": bool(status_dur),
            "longest_s": round(longest), "burden_s": round(burden_all), "best_window_s": round(best), "window_s": round(win), "burden_pct": round(100 * best / win, 1) if win else 0}
