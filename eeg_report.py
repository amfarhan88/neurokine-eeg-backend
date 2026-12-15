"""NeuroKine rule-based EEG analysis + report writer (MNE/NumPy/SciPy, no AI).

analyze_recording(path, age_years) -> dict with
  metrics      : everything measured (for the UI "review notes", never printed)
  fields       : values for the report form (background, pdr, symmetry, activation, epileptiform, SCORE rows, ILAE grade ...)
  findingsText : the written report sections (same headings the AI report used)
  impression   : numbered impression
  review_notes : candidate-detection caveats for the reporting physician (shown in the app only)
Detections are CANDIDATES; the reporting physician reviews and confirms every statement.
"""
import re
from fractions import Fraction

import numpy as np
from scipy import signal

import mne

import eeg_rules

_REF = {}
_QRS = np.array([])
EARS = ("A1", "A2", "M1", "M2")

FS = 256
EP = 2 * FS                      # 2 s epochs
BANDS = {"delta": (1, 4), "theta": (4, 8), "alpha": (8, 13), "beta": (13, 30)}
ALIAS = {"T7": "T3", "T8": "T4", "P7": "T5", "P8": "T6"}
ELEC = re.compile(r"^(FP\d|F\d|FZ|C\d|CZ|P\d|PZ|O\d|OZ|T\d|A\d)$", re.I)
BANANA = [("Fp1", "F7"), ("F7", "T3"), ("T3", "T5"), ("T5", "O1"), ("Fp2", "F8"), ("F8", "T4"), ("T4", "T6"), ("T6", "O2"),
          ("Fp1", "F3"), ("F3", "C3"), ("C3", "P3"), ("P3", "O1"), ("Fp2", "F4"), ("F4", "C4"), ("C4", "P4"), ("P4", "O2"),
          ("Fz", "Cz"), ("Cz", "Pz")]
NORMAL_PDR = {"neonate": (0.5, 4), "infant": (3.5, 6), "child": (6, 10), "adolescent": (8, 13), "adult": (8, 13), "elderly": (7, 12)}


# ───────────────────────────── helpers ─────────────────────────────
def clean_label(raw):
    s = re.sub(r"^EEG\s+", "", str(raw).strip(), flags=re.I)
    s = re.sub(r"[-\s]*(REF|AV|AVG|LE|A1A2|M1M2)$", "", s, flags=re.I).replace(" ", "")
    out = []
    for p in s.split("-"):
        u = ALIAS.get(p.upper(), p.upper())
        out.append("Fp" + u[2:] if u.startswith("FP") else u[0] + u[1:].lower() if len(u) > 1 and u[1:] in ("Z",) else u)
    return "-".join(out)


def pretty(l):  # Fp1, Fz, T3 ...
    return re.sub(r"^FP", "Fp", l.upper()).replace("Z", "z") if "-" not in l else "-".join(pretty(x) for x in l.split("-"))


def side_of(label):
    sd = []
    for e in label.upper().split("-"):
        m = re.search(r"(\d+)$", e)
        sd.append(("L" if int(m.group(1)) % 2 else "R") if m else ("M" if e.endswith("Z") else "?"))
    return sd[0] if len(set(sd)) == 1 else ("M" if "M" in sd else "?")


def region_of(label):
    es = label.upper().split("-")
    e = es[1] if es[0].startswith("FP") and len(es) > 1 else es[0]
    if e.startswith("FP") or (e.startswith("F") and e not in ("F7", "F8")):
        return "frontal"
    if e in ("F7", "F8", "T3", "T4"):
        return "temporal"
    if e.startswith("C"):
        return "central"
    return "posterior"


def to_256(x, sr):
    if abs(sr - FS) < 1e-6:
        return x
    f = Fraction(FS / sr).limit_denominator(1000)
    return signal.resample_poly(x, f.numerator, f.denominator)


def fmt_t(sec):
    sec = int(max(0, sec)); return f"{sec // 60}:{sec % 60:02d}"


def welch_epochs(x):  # x: (n_ep, EP) -> psd (n_ep, 257) uV^2/Hz
    w = np.hanning(EP)
    X = np.fft.rfft((x - x.mean(1, keepdims=True)) * w, axis=1)
    return (2 / (FS * np.sum(w ** 2))) * np.abs(X) ** 2


def bp(p, lo, hi):  # band power from psd rows (bin 0.5 Hz)
    k0, k1 = int(np.ceil(lo * 2)), int(hi * 2)
    return p[..., k0:k1].sum(-1) * 0.5


# ───────────────────────────── loading ─────────────────────────────
def load_montage(path):
    raw = mne.io.read_raw_edf(path, preload=True, verbose=False)
    sr = raw.info["sfreq"]
    data = raw.get_data() * 1e6
    labels = list(raw.ch_names)
    ref, bip, ecg = {}, [], None
    for i, l in enumerate(labels):
        if re.search(r"ecg|ekg", l, re.I) and ecg is None:
            ecg = (data[i], sr)
        if re.search(r"annot|ecg|ekg|emg|eog|photic|resp|spo2|dc\d", l, re.I):
            continue
        c = clean_label(l); parts = c.split("-")
        if len(parts) == 1 and ELEC.match(parts[0]):
            ref[parts[0].upper()] = data[i]
        elif len(parts) == 2 and parts[1].upper() in EARS and ELEC.match(parts[0]) and parts[0].upper() not in EARS:
            ref[parts[0].upper()] = data[i]          # electrode recorded against an ear reference
        elif len(parts) == 2 and all(ELEC.match(p) for p in parts):
            bip.append((c, data[i]))
    sos_bp = signal.butter(4, [0.5, 70], btype="band", fs=FS, output="sos")
    b_n, a_n = signal.iirnotch(50, 30, fs=FS)

    def prep(x):
        x = to_256(np.asarray(x, float), sr)
        x = signal.sosfiltfilt(sos_bp, x)
        return signal.filtfilt(b_n, a_n, x)

    chans, montage, R = [], "", {}
    if len(bip) >= 8:
        chans = [(pretty(c), prep(x)) for c, x in bip]; montage = "bipolar (as recorded)"
    else:
        R = {k: prep(v) for k, v in ref.items()}
        for a, b in BANANA:
            if a.upper() in R and b.upper() in R:
                n = min(len(R[a.upper()]), len(R[b.upper()]))
                chans.append((f"{pretty(a)}-{pretty(b)}", R[a.upper()][:n] - R[b.upper()][:n]))
        montage = "longitudinal bipolar (derived from the ear-referenced / referential recording)"
    global _REF, _QRS
    _REF = R
    _QRS = np.array([])
    if ecg is not None:
        try:
            e_ = prep(ecg[0]) if False else to_256(np.asarray(ecg[0], float), ecg[1])
            e_ = signal.sosfiltfilt(signal.butter(3, [5, 25], btype="band", fs=FS, output="sos"), e_)
            _QRS = signal.find_peaks(np.abs(e_), height=np.percentile(np.abs(e_), 99) * 0.5, distance=int(0.4 * FS))[0] / FS
        except Exception:
            _QRS = np.array([])
    if len(chans) < 8:
        raise ValueError("Could not identify enough 10-20 EEG channels in this file")
    n = min(len(x) for _, x in chans)
    ann = [(float(o), float(d), str(t)) for o, d, t in zip(raw.annotations.onset, raw.annotations.duration, raw.annotations.description)]
    return [l for l, _ in chans], np.stack([x[:n] for _, x in chans]), montage, ann, n / FS, len(labels)


# ───────────────────────────── detection ─────────────────────────────
def detect_events(X, labels, art_mask_samples):
    """Candidate spikes / sharp waves per channel, clustered across channels (80 ms)."""
    raw_ev = []
    for ci, x in enumerate(X):
        a = np.abs(x)
        blk = FS * 10
        sig = np.array([np.median(np.abs(x[i:i + blk] - np.median(x[i:i + blk]))) * 1.4826 for i in range(0, len(x), blk)])
        sig = np.repeat(sig, blk)[:len(x)]
        thr = np.maximum(60.0, 3.5 * sig * 1.0 + 20)
        pk, pr = signal.find_peaks(a, height=thr, prominence=thr * 0.6, distance=int(0.1 * FS), width=(int(0.02 * FS), int(0.2 * FS)), rel_height=0.5)
        for j, p in enumerate(pk):
            if art_mask_samples[p]:
                continue
            w = pr["widths"][j] / FS * 1000
            tail = x[p + int(0.08 * FS):p + int(0.4 * FS)]
            sw = len(tail) > 10 and np.sign(x[p]) != np.sign(tail.mean()) and np.abs(tail).max() > 0.3 * a[p] and np.abs(tail).max() < 1.2 * a[p] + 50
            raw_ev.append((p / FS, ci, float(a[p]), float(w), bool(sw), float(np.sign(x[p]))))
    raw_ev.sort()
    events, i = [], 0
    while i < len(raw_ev):
        j = i
        while j + 1 < len(raw_ev) and raw_ev[j + 1][0] - raw_ev[i][0] <= 0.08:
            j += 1
        grp = raw_ev[i:j + 1]; i = j + 1
        chs = sorted({g[1] for g in grp})
        best = max(grp, key=lambda g: g[2])
        events.append({"t": best[0], "chs": chs, "ch": labels[best[1]], "amp": best[2], "width": best[3],
                       "sw": any(g[4] for g in grp), "n": len(chs)})
    return events


def classify_events(events, labels, carM=None):
    """Strong candidates only. Drops (workshop rules): single-channel pops (no field), small sharp spikes
    (<50 uV and <50 ms, 1-2 channels), and events locked to the ECG QRS."""
    drop = {"pop": 0, "sss": 0, "ecg": 0}; out = []
    for e in events:
        sides = {side_of(labels[c]) for c in e["chs"]}
        regs = {region_of(labels[c]) for c in e["chs"]}
        e["gen"] = e["n"] >= 6 and "L" in sides and "R" in sides and len(regs) >= 2
        if e["n"] == 1:
            # electrode pop = one electrode in the referential view with NO field around it; a spike has neighbours following it
            field = 0
            if carM is not None:
                i0 = int(e["t"] * FS); w = np.abs(carM[:, max(0, i0 - 6):i0 + 7]).max(1); field = int((w >= 0.3 * w.max()).sum())
            if field < 2:
                drop["pop"] += 1; continue
            e["n"] = 2
        if e["n"] <= 2 and e["amp"] < 50 and e["width"] < 50:
            drop["sss"] += 1; continue
        if e["n"] <= 2 and len(_QRS) and (np.min(np.abs(_QRS - e["t"])) < 0.06 or np.min(np.abs(_QRS + 0.2 - e["t"])) < 0.06):
            drop["ecg"] += 1; continue
        diverse = len(sides | regs) >= 2
        e["strong"] = e["n"] >= 3 or (e["n"] == 2 and diverse and (e["sw"] or e["amp"] >= 100)) or (e["n"] == 2 and e["amp"] >= 120)
        if e["strong"]:
            out.append(e)
    return out, drop


def prevalence(n, total_sec):
    mins = max(total_sec / 60, 1e-9); rate = n / mins
    hi = (3 if n == 0 else n + 1.96 * np.sqrt(n) + 1) / mins; lo = 0 if n == 0 else max(0, (n - 1.96 * np.sqrt(n)) / mins)
    band = lambda r: "Abundant" if r >= 6 else "Frequent" if r >= 1 else "Occasional/Rare"
    if n == 0:
        label = "None"
    elif rate >= 6:
        label = "Abundant"
    elif rate >= 1:
        label = "Frequent"
    else:
        label = "Rare/Occasional"
    return {"n": n, "rate_per_min": round(rate, 1), "lo": round(lo, 1), "hi": round(hi, 1), "label": label, "crosses": band(lo) != band(hi) and n > 0,
            "score": {"None": "", "Abundant": "Abundant", "Frequent": "Frequent", "Rare/Occasional": "Occasional" if total_sec >= 3600 else "Rare"}[label]}


# ───────────────────────────── main ─────────────────────────────
def analyze_recording(path, age_years=None, exclude=None):
    EX = [(k.strip(), float(t)) for k, t in (x.rsplit(':', 1) for x in (exclude or '').split(',') if ':' in x)]
    labels, X, montage, ann, dur, n_raw = load_montage(path)
    total = X.shape[1] / FS
    n_ep = X.shape[1] // EP
    E = X[:, :n_ep * EP].reshape(len(labels), n_ep, EP)
    P = np.stack([welch_epochs(E[c]) for c in range(len(labels))])         # (ch, ep, 257)
    ptp = E.max(2) - E.min(2)
    tot = bp(P, 1, 30) + 1e-9
    hf = bp(P, 30, 70) / (bp(P, 1, 70) + 1e-9)
    bad = (ptp > 300) | (hf > 0.4) | (ptp < 1.0)
    art_ep = bad.mean(0) > 0.3
    clean = ~art_ep
    n_clean = int(clean.sum())
    art_samples = np.repeat(art_ep, EP); art_samples = np.pad(art_samples, (0, X.shape[1] - len(art_samples)))
    sides = np.array([side_of(l) for l in labels]); regs = np.array([region_of(l) for l in labels])
    metrics = {"duration_sec": round(total), "channels": len(labels), "montage": montage, "epochs": n_ep, "artifact_pct": round(100 * art_ep.mean(), 1)}
    notes = []

    # age group
    a = age_years or 40
    grp = "neonate" if a < 0.08 else "infant" if a < 1 else "child" if a < 13 else "adolescent" if a < 18 else "adult" if a <= 60 else "elderly"
    pdr_lo, pdr_hi = NORMAL_PDR[grp]

    # relative band power
    rel = {k: float(np.median((bp(P, *v) / tot)[:, clean])) if n_clean else 0 for k, v in BANDS.items()}
    metrics["bands"] = {k: round(v * 100) for k, v in rel.items()}

    # PDR (posterior bipolar chains, per epoch)
    W0 = FS // 2; nw0 = X.shape[1] // W0
    env0 = np.sqrt((X[:, :nw0 * W0].reshape(len(labels), nw0, W0) ** 2).mean(2)).mean(0)
    burst_guard = float(np.median(env0)) < 8
    post = np.where((regs == "posterior") & np.isin(sides, ["L", "R"]))[0]
    pdr = None
    if len(post) and n_clean:
        pp = P[post].mean(0)                                               # (ep, 257)
        ks = np.arange(12, 27)                                             # 6-13 Hz
        pk = ks[np.argmax(pp[:, ks], axis=1)]
        prom = np.array([(pp[i, pk[i] - 1:pk[i] + 2].mean()) / (np.r_[pp[i, 6:10], pp[i, 28:34]].mean() + 1e-9) for i in range(n_ep)])
        ok = clean & (prom > 2.0) & (pk >= 14)                             # >=7 Hz
        if ok.sum() >= max(3, 0.1 * n_clean) and not burst_guard:
            f = float(np.median(pk[ok]) / 2)
            pw = bp(pp[ok][:, None, :], f - 1, f + 1).mean()
            pdr = {"freq": round(f, 1), "amp_uv": int(round(2 * np.sqrt(2 * pw))), "pct": round(100 * ok.sum() / n_clean), "range": (round(float(pk[ok].min() / 2), 1), round(float(pk[ok].max() / 2), 1))}
            L = bp(P[np.intersect1d(post, np.where(sides == "L")[0])][:, ok], 8, 13).mean(); R = bp(P[np.intersect1d(post, np.where(sides == "R")[0])][:, ok], 8, 13).mean()
            if all(k in _REF for k in ("O1", "O2", "P3", "P4")):      # robust: common-average referential homologous pairs
                car = np.mean([v[:n_ep * EP] for v in _REF.values() if len(v) >= n_ep * EP], axis=0)
                def alpha(k):
                    return bp(welch_epochs((_REF[k][:n_ep * EP] - car).reshape(n_ep, EP)), 8, 13)
                L = np.mean([alpha(k)[ok].mean() for k in ("O1", "P3") + (("T5",) if "T5" in _REF else ())])
                R = np.mean([alpha(k)[ok].mean() for k in ("O2", "P4") + (("T6",) if "T6" in _REF else ())])
            ratio = float(R / (L + 1e-9)); pdr["ratio_rl"] = round(ratio, 2); pdr["asym"] = ratio > 2.0 or ratio < 0.5
    metrics["pdr"] = pdr

    # regional slowing asymmetry
    slow_rel = (bp(P, 1, 8) / tot)
    slowing = []
    for rg in ("frontal", "temporal", "central", "posterior"):
        l = np.where((regs == rg) & (sides == "L"))[0]; r = np.where((regs == rg) & (sides == "R"))[0]
        if len(l) and len(r) and n_clean:
            sl, sr_ = float(np.median(slow_rel[l][:, clean])), float(np.median(slow_rel[r][:, clean]))
            for name, a_, b_ in (("left", sl, sr_), ("right", sr_, sl)):
                chs_ = l if name == "left" else r
                dfrac = float(((bp(P[chs_], 1, 4) / tot[chs_]).mean(0) > 0.45)[clean].mean()) if n_clean else 0
                if a_ >= 0.45 and a_ / (b_ + 1e-9) >= 2.0 and dfrac >= 0.3:
                    slowing.append({"site": f"{name} {rg}", "ratio": round(a_ / (b_ + 1e-9), 1), "rel": round(a_, 2), "delta_pct": round(100 * dfrac)})
    metrics["slowing"] = slowing
    bg_slow = rel["delta"] + rel["theta"]

    # events
    # sleep / drowsiness
    alpha_rel = bp(P[post], 8, 13).mean(0) / (bp(P[post], 1, 30).mean(0) + 1e-9) if len(post) else np.zeros(n_ep)
    drowsy = clean & (alpha_rel < 0.12) & ((bp(P, 1, 8) / tot).mean(0) > 0.55)
    cen = np.where(regs == "central")[0]
    sigma = (bp(P[cen], 11, 15) / (bp(P[cen], 1, 30) + 1e-9)).mean(0) if len(cen) else np.zeros(n_ep)
    spind = drowsy & (sigma > 0.15)
    metrics["drowsy_pct"] = round(100 * drowsy.sum() / max(n_clean, 1)); metrics["spindle_epochs"] = int(spind.sum())

    ev_all = detect_events(X, labels, art_samples)
    # focus electrode of each event from the common-average referential view (max amplitude); bipolar gives the phase reversal
    car_names = [k for k, v in _REF.items() if len(v) >= X.shape[1]]
    carM = None
    if len(car_names) >= 8:
        M = np.stack([_REF[k][:X.shape[1]] for k in car_names]); carM = M - M.mean(0)
    strong, dropped = classify_events(ev_all, labels, carM)
    for e in strong:
        e["focus"] = None
        if carM is not None:
            i0 = int(e["t"] * FS); w = carM[:, max(0, i0 - 6):i0 + 7]
            if w.shape[1]:
                k = int(np.argmax(np.abs(w).max(1))); e["focus"] = car_names[k]
        f = e["focus"] or e["ch"].split("-")[0]
        e["f_side"] = side_of(f); e["f_reg"] = region_of(f)
    strong, rinfo = eeg_rules.refine_events(strong, X, labels, carM, car_names, drowsy)
    def _chain(evs, t0):
        evs = sorted(evs, key=lambda e: e["t"]); out = set(); i = next((k for k, e in enumerate(evs) if e["t"] >= t0 - 1.0), None)
        while i is not None and i < len(evs) and (not out or evs[i]["t"] - evs[i - 1]["t"] <= 0.5):
            out.add(id(evs[i])); i += 1
        return out
    drop_ids = set()
    for k_, t_ in EX:
        if k_ == "discharge":
            drop_ids |= {id(e) for e in strong if abs(e["t"] - t_) <= 1.5}
        elif k_ == "seizure pattern":
            drop_ids |= _chain(strong, t_)
    n_excluded = len(drop_ids)
    strong = [e for e in strong if id(e) not in drop_ids]
    decr = eeg_rules.electrodecrement(X, labels, art_samples, side_of)
    decr = [d for d in decr if not any(k_ == "electrodecrement" and abs(d["t"] - t_) <= 5 for k_, t_ in EX)]
    sleepx = eeg_rules.sleep_indices(strong, drowsy, n_ep, total)
    dee = {}
    ncse = None
    pfa = eeg_rules.paroxysmal_fast(X, art_samples, lambda tt: bool(drowsy[min(int(tt // 2), n_ep - 1)]))
    bth = eeg_rules.biparietal_theta(P, labels, drowsy, clean, bp)
    bs_m = eeg_rules.bs_metrics(X)
    ptp_med = float(np.median(ptp[:, clean])) if n_clean else 0.0
    hyps = eeg_rules.hypsarrhythmia(age_years, strong, P, clean, bp, regs, rel["delta"] + rel["theta"], ptp_med)
    rm = eeg_rules.rmtd(P, regs, sides, drowsy, clean, bp)
    rm = [r_ for r_ in rm if not any(k_ == "rhythmic theta" and r_["t"] - 2 <= t_ <= r_["t"] + r_["dur"] + 2 for k_, t_ in EX)]
    gen = [e for e in strong if e["gen"]]; foc = [e for e in strong if not e["gen"]]
    tally = {}
    for e in foc:
        s = e["f_side"]; k = ("left " if s == "L" else "right " if s == "R" else "") + e["f_reg"]; lab = e["focus"] or e["ch"]
        tally.setdefault(k, {"n": 0, "chs": {}})["n"] += 1; tally[k]["chs"][lab] = tally[k]["chs"].get(lab, 0) + 1
    sites = sorted(((k, v["n"], max(v["chs"], key=v["chs"].get)) for k, v in tally.items()), key=lambda z: -z[1])
    nL = sum(1 for e in foc if e["f_side"] == "L"); nR = sum(1 for e in foc if e["f_side"] == "R")
    lateral = None
    if nL + nR >= 5:
        fr_ = max(nL, nR) / (nL + nR)
        lateral = {"L": nL, "R": nR, "side": "left" if nL > nR else "right", "pct": round(100 * fr_), "lateralised": fr_ >= 0.7}
    prev = prevalence(len(strong), total)
    gts = sorted(e["t"] for e in gen); runs = []
    i = 0
    while i < len(gts):
        j = i
        while j + 1 < len(gts) and 0.15 <= gts[j + 1] - gts[j] <= 0.6:
            j += 1
        if j - i + 1 >= 3:
            runs.append({"t": gts[i], "dur": gts[j] - gts[i], "n": j - i + 1, "hz": (j - i) / max(gts[j] - gts[i], .1), "ts": gts[i:j + 1]})
        i = j + 1
    # periodic discharges
    periodic = []
    se = sorted(strong, key=lambda e: e["t"]); i = 0
    while i < len(se):
        j = i
        while j + 1 < len(se) and 0.4 <= se[j + 1]["t"] - se[j]["t"] <= 2.0:
            j += 1
        if j - i + 1 >= 6:
            g = np.diff([e["t"] for e in se[i:j + 1]])
            if g.std() / g.mean() < 0.5:
                mem = se[i:j + 1]; isg = np.mean([e["gen"] for e in mem]) >= .5
                L_ = sum(e["f_side"] == "L" for e in mem); R_ = sum(e["f_side"] == "R" for e in mem)
                quasi = bool(g.std() / g.mean() >= 0.25)
                periodic.append({"quasi": quasi, "kind": "GPDs" if isg else "LPDs (left)" if L_ and not R_ else "LPDs (right)" if R_ and not L_ else "BIPDs", "n": len(mem), "hz": round(1 / g.mean(), 1), "cv": round(float(g.std() / g.mean()), 2), "t": mem[0]["t"], "dur": mem[-1]["t"] - mem[0]["t"]})
        i = j + 1
    metrics.update({"pfa": pfa, "bs_metrics": bs_m, "biparietal_theta": bth, "hypsarrhythmia": hyps, "refine": rinfo, "electrodecrement": decr, "sleep_indices": sleepx, "rmtd": rm, "dropped_candidates": dropped, "lateral": lateral, "events": len(strong), "generalised": len(gen), "focal": len(foc), "sites": sites[:4], "runs": runs[:4], "periodic": periodic[:3], "prevalence": prev})

    # rhythmic delta (2 s epochs, narrow 1.5-3.5 Hz peak dominating the band)
    rd = {"frontal": 0, "posterior": 0, "generalised": 0, "temporal": 0}
    rd_best = (0, None)
    dshare = bp(P, 1, 4) / tot
    for ep in range(n_ep):
        if not clean[ep]:
            continue
        chs = []
        for c in range(len(labels)):
            if dshare[c, ep] < 0.5:
                continue
            p = P[c, ep]; kb = 3 + int(np.argmax(p[3:8])); peak = p[kb - 1:kb + 2].mean(); flank = (bp(p, 4.5, 7) + bp(p, 0.5, 1.2)) / 3.2
            if peak / max(flank * 1.5, 1e-9) >= 4:
                chs.append(c)
        if len(chs) < 3:
            continue
        if len(chs) > rd_best[0]:
            rd_best = (len(chs), ep * 2.0)
        fr = sum(regs[c] == "frontal" for c in chs); po = sum(regs[c] == "posterior" for c in chs)
        both = {sides[c] for c in chs} >= {"L", "R"}
        if len(chs) >= 8 and both:
            rd["frontal" if fr >= .35 * len(chs) else "posterior" if po >= .5 * len(chs) else "generalised"] += 1
        elif sum(regs[c] == "temporal" for c in chs) >= 2 and len({sides[c] for c in chs if regs[c] == "temporal"}) == 1:
            rd["temporal"] += 1
        elif fr >= 3:
            rd["frontal"] += 1
        elif po >= 3:
            rd["posterior"] += 1
    rd_pct = {k: round(100 * v / max(n_clean, 1)) for k, v in rd.items()}
    if any(k_ == "rhythmic delta" for k_, _ in EX):
        rd = {k: 0 for k in rd}; rd_pct = {k: 0 for k in rd}; rd_best = (0, None)
    metrics["rhythmic_delta"] = rd_pct

    # burst-suppression / low voltage (0.5 s RMS envelope)
    W = FS // 2; nw = X.shape[1] // W
    env = np.sqrt((X[:, :nw * W].reshape(len(labels), nw, W) ** 2).mean(2)).mean(0)
    low_f = float((env < 10).mean()); hi_f = float((env > 30).mean()); flips = int((np.diff((env < 10).astype(int)) != 0).sum())
    burst = 0.25 < low_f < 0.95 and hi_f > 0.1 and flips >= 6
    ecs = float(np.median(env)) < 10 and low_f > 0.9
    metrics.update({"burst_suppression": bool(burst), "low_voltage_silence": bool(ecs), "env_median_uv": round(float(np.median(env)), 1)})

    # annotations: HV / photic / eyes
    def span(rx):
        return [(o, o + (d if d > 0 else 180)) for o, d, t in ann if rx.search(t)]

    HV = re.compile(r"hyperv|\bhv\b", re.I); PH = re.compile(r"photic|\bips\b|flash", re.I)
    act = {}
    t_ep = np.arange(n_ep) * 2.0
    base_mask = clean.copy()
    for name, rx in (("hv", HV), ("photic", PH)):
        sp = span(rx)
        if sp:
            m = np.zeros(n_ep, bool)
            for a0, a1 in sp:
                m |= (t_ep >= a0) & (t_ep < a1)
            base_mask &= ~m
            act[name] = {"spans": [(round(a), round(b)) for a, b in sp], "mask": m & clean}
    if "hv" in act and act["hv"]["mask"].sum() >= 3 and base_mask.sum() >= 3:
        sl = bp(P, 1, 8).sum(0) / (bp(P, 1, 30).sum(0) + 1e-9)
        act["hv"]["buildup"] = round(float(sl[act["hv"]["mask"]].mean() / (sl[base_mask].mean() + 1e-9)), 2)
    if "hv" in act and act["hv"].get("buildup") is not None:
        end = act["hv"]["spans"][-1][1]
        sl_ = bp(P, 1, 8).sum(0) / (bp(P, 1, 30).sum(0) + 1e-9)
        post = clean & (t_ep >= end + 60) & (t_ep < end + 150)
        if post.sum() >= 3 and base_mask.sum() >= 3:
            act["hv"]["post_ratio"] = round(float(sl_[post].mean() / (sl_[base_mask].mean() + 1e-9)), 2)
    for name in act:
        sp = act[name]["spans"]
        act[name]["after"] = sum(any(a1 <= e["t"] < a1 + 5 for a0, a1 in sp) for e in strong)
        act[name]["events"] = sum(any(a0 <= e["t"] < a1 for a0, a1 in sp) for e in strong)
        act[name].pop("mask")
    metrics["activation"] = act

    periodic = [p_ for p_ in periodic if not any(k_ == "seizure pattern" and p_["t"] - 1 <= t_ <= p_["t"] + p_["dur"] + 1 for k_, t_ in EX)]
    ncse = eeg_rules.ncse_screen(strong, periodic, total)
    metrics["ncse"] = ncse

    # ───────── report fields ─────────
    bgopt = "Normal for age"
    if ecs:
        bgopt = "Electrocerebral silence / Isoelectric (ECS)"
    elif burst:
        bgopt = "Burst suppression (specify burst rate and suppression ratio)"
    elif pdr is None and bg_slow > 0.6:
        bgopt = "Severely slow (delta predominant, poor reactivity)" if rel["delta"] > rel["theta"] else "Moderately slow (PDR <7 Hz or theta-delta predominance)"
    elif (pdr and pdr["freq"] < 6) or bg_slow > 0.55:
        bgopt = "Moderately slow (PDR <7 Hz or theta-delta predominance)"
    elif (pdr and pdr["freq"] < pdr_lo) or (pdr and pdr["freq"] < 8 and grp not in ("elderly", "child", "infant", "neonate")) or bg_slow > 0.4:
        bgopt = "Mildly slow (PDR 7-8 Hz or mild excess theta)"
    if pdr and pdr["asym"] and bgopt == "Normal for age":
        bgopt = "Asymmetric (specify side and magnitude)"
    grade = 5 if ecs else 4 if burst else 3 if (bgopt.startswith("Moderately") or bgopt.startswith("Severely") or slowing or strong) else 2 if bgopt.startswith("Mildly") else 1
    if bgopt.startswith("Severely"):
        grade = max(grade, 4)

    epi = []
    if gen and any(r["hz"] >= 2.5 for r in runs):
        epi.append("Generalised spike-and-wave 3 Hz — typical absence (CAE/JAE)")
    elif gen and runs and all(r["hz"] < 2.5 for r in runs):
        epi.append("Generalised spike-and-wave <3 Hz (1.5-2.5 Hz) — atypical absence (Lennox-Gastaut)")
    for k, n_, ch in sites[:3]:
        reg = k.split()[-1]
        epi.append({"temporal": "Focal spikes — temporal (anterior temporal / mesiobasal)" if ch.split("-")[0].upper() in ("F7", "F8", "T3", "T4") else "Focal spikes — temporal (posterior temporal / lateral)",
                    "frontal": "Focal spikes — frontal", "central": "Focal spikes — vertex / midline" if "Z" in ch.upper() else "Focal spikes — centrotemporal (rolandic / BECTS pattern)",
                    "posterior": "Focal spikes — occipital" if "O" in ch.upper() else "Focal spikes — parietal"}[reg])
    for p in periodic:
        epi.append({"GPDs": "GPDs — Generalised Periodic Discharges, specify rate and morphology", "BIPDs": "BIPDs — Bilateral Independent Periodic Discharges"}.get(p["kind"], "LPDs — Lateralised Periodic Discharges (PLEDs), specify side and rate"))
    if rd_pct["frontal"] >= 10 and bgopt == "Normal for age":
        bgopt = "FIRDA — Frontal intermittent rhythmic delta activity"; grade = max(grade, 3)
    elif rd_pct["posterior"] >= 10 and bgopt == "Normal for age":
        bgopt = "OIRDA — Occipital intermittent rhythmic delta activity (children, absence)"; grade = max(grade, 3)
    epi = list(dict.fromkeys(epi)) or ["None detected"]

    focal_sides = {k.split()[0] for k, _, _ in sites if k.split()[0] in ("left", "right")}
    etype = "Generalised epilepsy" if gen and not foc else "Focal epilepsy" if foc and not gen else "Combined generalised and focal epilepsy" if gen and foc else ""
    def st_of(evs):
        if not evs:
            return "Awake" if metrics["drowsy_pct"] <= 10 else "Both"
        f_ = sum(1 for e in evs if e.get("drowsy")) / len(evs)
        return "Sleep" if f_ >= 0.85 else "Awake" if f_ <= 0.15 else "Both"
    def key_of(e):
        return ("left " if e["f_side"] == "L" else "right " if e["f_side"] == "R" else "") + e["f_reg"]
    state = st_of(strong)
    rows = []
    if gen:
        rows.append({"type": "Generalised spike-wave" if runs else "Generalised sharp transients", "location": "Generalised", "prevalence": prev["score"], "state": st_of([e for e in strong if e["gen"]])})
    for k, n_, ch in sites[:3]:
        rows.append({"type": "Spikes / sharp waves", "location": f"{k.title()} ({ch})", "prevalence": prevalence(n_, total)["score"], "state": st_of([e for e in foc if key_of(e) == k])})
    for p in periodic:
        rows.append({"type": p["kind"], "location": "", "prevalence": "Frequent", "state": "Sleep" if p.get("drowsy") else ("Both" if metrics["drowsy_pct"] > 10 else "Awake")})
    abnormal = bool(strong or periodic or slowing or burst or ecs or bgopt != "Normal for age" or (pdr and pdr["asym"]))
    sig = ("Epileptiform activity: supports " + (etype.lower() or "epilepsy") + " in the appropriate clinical setting") if strong else ("Non-specific cerebral dysfunction" if abnormal else "None")

    # ───────── text ─────────
    mmss = f"{int(total // 60)} min {int(total % 60)} s"
    L = []
    L.append(f"RECORDING TECHNIQUE: EEG recorded for {mmss} with standard 10-20 electrode placement, {len(labels)} channels reviewed in longitudinal bipolar (localisation by phase reversal) and common-average referential (amplitude, symmetry and field) montages (source: {montage}), filtered 0.5-70 Hz with 50 Hz notch for analysis.")
    act_txt = []
    if "hv" in act:
        act_txt.append("hyperventilation")
    if "photic" in act:
        act_txt.append("photic stimulation")
    L[-1] += (" Activation: " + " and ".join(act_txt) + ".") if act_txt else " No activation procedures were annotated."
    # background
    if pdr:
        pf = pdr["freq"]; verdict = "within normal limits for age" if pdr_lo <= pf <= pdr_hi else "slower than expected for age" if pf < pdr_lo else "faster than expected for age"
        bgs = f"BACKGROUND ACTIVITY: The posterior dominant rhythm is {pf:g} Hz, approximately {pdr['amp_uv']} uV, {verdict} ({grp} range {pdr_lo}-{pdr_hi} Hz), seen in {pdr['pct']}% of clean epochs. "
        bgs += ("It is symmetric between the hemispheres (right/left power ratio %.2f). " % pdr["ratio_rl"]) if not pdr["asym"] else f"It is asymmetric, {'right' if pdr['ratio_rl'] < 1 else 'left'}-sided attenuation (right/left power ratio {pdr['ratio_rl']}). "
    else:
        bgs = "BACKGROUND ACTIVITY: A posterior dominant rhythm is not clearly identified. "
    bgs += f"Relative power: delta {metrics['bands']['delta']}%, theta {metrics['bands']['theta']}%, alpha {metrics['bands']['alpha']}%, beta {metrics['bands']['beta']}%."
    if ecs:
        bgs += " The record is of very low voltage (median RMS %.1f uV), compatible with electrocerebral silence under the recording conditions." % metrics["env_median_uv"]
    if burst:
        bgs += " Periods of suppression alternate with high-voltage bursts (burst-suppression pattern)."
    if slowing:
        bgs += " Regional slowing: " + "; ".join(f"{s['site']} (x{s['ratio']} versus the contralateral side)" for s in slowing) + "."
    for k, lab in (("frontal", "frontal"), ("posterior", "occipital"), ("generalised", "generalised"), ("temporal", "unilateral temporal (TIRDA-like, a marker of temporal lobe epilepsy)")):
        if rd_pct[k] >= 10:
            bgs += f" Intermittent {lab} rhythmic delta activity in about {rd_pct[k]}% of epochs."
    L.append(bgs)
    L.append("SLEEP AND DROWSINESS: " + (f"Drowsiness is present in about {metrics['drowsy_pct']}% of the record" + (", with spindle-range activity" if spind.sum() else "") + ("; spike-wave index in sleep about %d%%%s; discharge rate %s/min in sleep versus %s/min awake" % (sleepx["swi"], " (85% or more raises the question of electrical status epilepticus in sleep)" if sleepx["swi"] >= 85 else "", sleepx["rate_sleep"], sleepx["rate_awake"]) if sleepx and strong else "") + "." if metrics["drowsy_pct"] > 10 else "The record is predominantly awake; sleep was not recorded."))
    if strong:
        s_ = f"INTERICTAL FINDINGS: Spikes and sharp waves are seen: "
        parts = []
        if gen:
            parts.append(f"{len(gen)} generalised discharge(s)" + (f", including generalised spike-wave run(s) at about {runs[0]['hz']:.1f} Hz lasting up to {max(r['dur'] for r in runs):.1f} s" if runs else ""))
        if sites:
            parts.append("focal discharges over the " + ", ".join(f"{k} region (maximal {ch}, n={n_})" for k, n_, ch in sites[:3]))
        if lateral:
            parts.append(("lateralised to the " + lateral["side"] + f" hemisphere ({lateral['pct']}% of focal discharges; L:R {lateral['L']}:{lateral['R']})") if lateral["lateralised"] else f"independent bilateral foci (L:R {lateral['L']}:{lateral['R']}, no hemisphere reaches 70%)")
        L.append(s_ + "; ".join(parts) + f". Overall {prev['n']} event(s) in {mmss}, {prev['rate_per_min']}/min; prevalence {prev['score'] or prev['label']}.")
    else:
        L.append("INTERICTAL FINDINGS: No epileptiform discharges are identified.")
    pr = []
    for p in periodic:
        pr.append(f"{p['kind']} at about {p['hz']} Hz for {p['dur']:.0f} s from {fmt_t(p['t'])}")
    for r_ in rm:
        pr.append(("rhythmic mid-temporal theta of drowsiness (benign variant) " if r_["stable"] and r_["drowsy"] else "rhythmic temporal theta, frequency evolving by %+.1f Hz (possible ictal rhythm, review) " % r_["drift"] if not r_["stable"] else "rhythmic temporal theta (stable frequency, state not drowsy) ") + f"~{r_['hz']:g} Hz for {r_['dur']:.0f} s from {fmt_t(r_['t'])}")
    if pfa:
        ns = sum(b["sleep"] for b in pfa)
        pr.append(f"generalised paroxysmal fast activity (>=10 Hz) in {len(pfa)} burst(s) of {min(b['dur'] for b in pfa):g}-{max(b['dur'] for b in pfa):g} s" + (f", {ns} in sleep" if ns else "") + f", first at {fmt_t(pfa[0]['t'])}")
    if hyps:
        pr.append(f"chaotic high-amplitude (~{hyps['amp_uv']} uV) slowing with multifocal discharges at {hyps['foci']} sites - a hypsarrhythmic pattern (candidate)")
    if burst and bs_m.get("burst_s"):
        pr.append(f"burst-suppression: bursts about {bs_m['burst_s']:g} s (peak ~{bs_m['burst_uv']:.0f} uV) alternating with suppression about {bs_m['suppression_s']} s")
    for d_ in decr:
        pr.append(f"candidate electrodecrement ({d_['side']}) at {fmt_t(d_['t'])}")
    L.append("PERIODIC OR RHYTHMIC PATTERNS: " + ("; ".join(pr) + "." if pr else "None identified."))
    ep_txt = []
    for r in runs:
        if r["hz"] > 2.5 and r["dur"] >= 10:
            ep_txt.append(f"generalised spike-wave at ~{r['hz']:.1f} Hz for {r['dur']:.0f} s from {fmt_t(r['t'])} (meets the ACNS electrographic-seizure criterion: >2.5 Hz for >=10 s)")
        elif r["dur"] >= 3:
            ep_txt.append(f"brief generalised spike-wave run ~{r['hz']:.1f} Hz for {r['dur']:.1f} s at {fmt_t(r['t'])}" + (" (>5 s: a clinical correlate, absence, is likely - correlate with the patient's state)" if r["dur"] >= 5 else " (brief rhythmic discharge, shorter than 10 s)"))
    for r in runs:
        ev_ = eeg_rules.run_frequency(r.get("ts", []))
        if ev_ and ev_["start"] - ev_["end"] >= 0.7:
            ep_txt.append(f"the spike-wave frequency fell from ~{ev_['start']} to ~{ev_['end']} Hz within the run at {fmt_t(r['t'])} (as in absence seizures)")
    if ncse["primary"] or ncse["pattern_le_2_5"]:
        st = []
        if ncse["primary"]:
            st.append("discharges faster than 2.5 Hz lasting 10 s or more (Salzburg/ACNS primary criterion)" + ("; evolution in frequency, amplitude or spread is present" if ncse["evolution"] else ""))
        if ncse["pattern_le_2_5"]:
            st.append("periodic or rhythmic discharges at 2.5 Hz or slower lasting 10 s or more" + (", with evolution in frequency, amplitude or spread (secondary criterion met on EEG)" if ncse["evolution"] else (", with fluctuation but no evolution (ictal-interictal continuum)" if ncse["fluctuation"] else ", without evolution")))
        st.append(f"longest episode {ncse['longest_s']} s; burden {ncse['best_window_s']} s of {ncse['window_s']} s ({ncse['burden_pct']}%)" + ("; duration criterion for status met" if ncse["status_duration"] else ""))
        ep_txt.append("NCSE screen (EEG criteria only): " + "; ".join(st))
    L.append("EPISODES / CLINICAL EVENTS: " + ("; ".join(ep_txt) + "." if ep_txt else "No clinical or electrographic seizures are recorded."))
    L.append(f"ARTIFACTS: {metrics['artifact_pct']}% of epochs were excluded for muscle/movement or electrode artifact.")
    hv = "HYPERVENTILATION / PHOTIC: "
    hp = []
    if "hv" in act:
        b = act["hv"].get("buildup")
        hp.append("Hyperventilation " + (f"produced {'a marked' if b and b > 1.5 else 'no marked'} slow-wave build-up (slow-wave power x{b})" if b else "was performed") + (f"; {act['hv']['events']} discharge(s) during the procedure" if act["hv"]["events"] else "; no discharges were provoked") + ("; the slow-wave build-up was still present more than 1 minute after hyperventilation ended (prolonged build-up: consider hypoglycaemia or low glucose - last meal >3 h - or cerebral dysfunction)" if (act["hv"].get("post_ratio") or 0) > 1.5 else ""))
    if "photic" in act:
        hp.append("Photic stimulation: " + (f"{act['photic']['events']} discharge(s) during stimulation" + (f", continuing after the stimulus stopped ({act['photic']['after']} within 5 s), a sustained photoparoxysmal response" if act["photic"]["after"] else "") if act["photic"]["events"] else "no photoparoxysmal response"))
    L.append(hv + (". ".join(hp) + "." if hp else "Not performed / not annotated."))
    findings = "\n".join(L)

    imp = []
    imp.append(("Abnormal" if abnormal else "Normal") + " EEG" + ("." if not abnormal else ": " + "; ".join(x for x in [
        "epileptiform activity" if strong else "", "background slowing" if bgopt.startswith(("Mildly", "Moderately", "Severely")) else "", "regional slowing" if slowing else "",
        "posterior rhythm asymmetry" if pdr and pdr["asym"] else "", "ecs" if False else "",
        "periodic discharges" if periodic else "", "burst-suppression" if burst else "", "rhythmic delta" if rd_pct["frontal"] + rd_pct["posterior"] + rd_pct["generalised"] >= 10 else ""] if x) + "."))
    if strong:
        imp.append("Epileptiform discharges (" + ("generalised" if gen and not foc else "focal" if foc and not gen else "generalised and focal") + ") support " + (etype.lower() or "an epileptic tendency") + " in the appropriate clinical context.")
    else:
        imp.append("No epileptiform discharges were recorded. A normal or non-epileptiform interictal EEG does not exclude epilepsy.")
    impression = "\n".join(f"{i + 1}. {t}" for i, t in enumerate(imp))

    # reviewer notes (UI only)
    if strong:
        notes.append(f"{len(strong)} candidate discharge(s) were detected automatically: confirm morphology (wicket spikes, SSS, 14&6 Hz, POSTS, lambda, mu and artifact mimic spikes).")
    if prev["crosses"]:
        notes.append("Prevalence band is uncertain on this record length: quote the count and duration.")
    if total < 3600:
        notes.append("Hourly prevalence bands (rare/occasional) cannot be resolved in a short record.")
    if "hv" not in act and "photic" not in act:
        notes.append("No HV/photic annotations in the file: add activation details manually.")
    if art_ep.mean() > 0.3:
        notes.append("High artifact load: check electrode contact and gain before relying on the measurements.")
    if dropped["pop"] or dropped["sss"] or dropped["ecg"]:
        notes.append(f"Candidates rejected automatically: {dropped['pop']} single-channel pop(s) (no field), {dropped['sss']} small sharp spike(s) (<50 uV, <50 ms), {dropped['ecg']} ECG-locked event(s).")
    if any(str(e.get("focus", "")).upper() in ("FP1", "FP2", "O1", "O2") and e["n"] <= 2 for e in strong):
        notes.append("Some discharges are maximal at an end-of-chain electrode (Fp1/Fp2/O1/O2): the bipolar reversal may be incomplete. Re-check on the transverse bipolar and average montages before localising.")
    if metrics["drowsy_pct"] > 10 and strong:
        notes.append("Part of the record is drowsy/asleep: check that temporal sharp transients are not wicket spikes or rhythmic mid-temporal theta, posterior ones not POSTS, and vertex sharp waves not K-complexes/vertex waves. Benign variants have no after-coming slow wave and do not disturb the background.")
    if lateral and not lateral["lateralised"]:
        notes.append("Focal discharges are bilateral: lateralise only with a >=70:30 spike ratio; with bilateral spikes the ipsilateral onset rate falls to about 50%.")
    if rinfo["mimic"]:
        notes.append("Excluded as possible benign variants (no after-coming slow wave, typical state/site/size): " + ", ".join(f"{k} x{v}" for k, v in rinfo["mimic"].items()) + ". Confirm on the trace.")
    if rinfo["ifcn_rejected"]:
        notes.append(f"{rinfo['ifcn_rejected']} doubtful transient(s) did not meet the IFCN counting rule (too few criteria or too few repeats) and were not counted.")
    if rinfo["eoc_open"]:
        notes.append(f"{rinfo['eoc_open']} end-of-chain discharge(s) did not reverse on the transverse chain (still unresolved); {rinfo['eoc_resolved']} were resolved.")
    if sleepx and sleepx["swi"] >= 85:
        notes.append("Spike-wave index in sleep is 85% or more: consider EE-SWAS/ESES; count properly in NREM sleep on a longer record.")
    if decr:
        notes.append("Candidate electrodecrement is an amplitude fall of the non-alpha background: confirm it is not eye opening, arousal, or the end of a high-amplitude burst, and compare left and right.")
    hm = {"burst_suppression": burst, "hypsarrhythmia": bool(hyps), "electrodecrement": bool(decr), "pfa": bool(pfa), "sleep_swi": (sleepx or {}).get("swi", 0),
          "biparietal_theta": bool(bth), "slow_sw": any(r["hz"] <= 2.5 for r in runs) or any(e["gen"] and False for e in strong), "gen_sw": any(2 <= r["hz"] <= 6 for r in runs)}
    hints = eeg_rules.syndrome_hints(age_years, hm); metrics["syndrome_hints"] = hints
    for h_ in hints:
        notes.append("Pattern-level hint (clinical criteria needed): " + h_)
    if ncse["primary"] or ncse["pattern_le_2_5"]:
        notes.append("NCSE screen: tick the clinical correlate / IV anti-seizure-medication response in the NCSE panel if present; compress the time-base (C key in the viewer, 30-60 s per screen) to see evolution.")
    if n_excluded or EX:
        notes.append(f"Re-analysed excluding {len(EX)} finding(s) rejected on the trace ({n_excluded} candidate discharge(s) removed from counts, prevalence and locations).")
    notes.append("Reactivity (eye opening), sleep staging and morphology-dependent variants are not judged automatically.")

    fields = {"ageGroup": {"neonate": "Neonate (0-28 days)", "infant": "Infant (1-12 months)", "child": "Child (1-12 years)", "adolescent": "Adolescent (13-17 years)", "adult": "Adult (18-60 years)", "elderly": "Elderly (>60 years)"}[grp],
              "duration": f"{int(round(total))} seconds", "numChannels": str(len(labels)),
              "montage": "Standard 10-20 system", "background": bgopt, "pdr": f"{pdr['freq']:g}" if pdr else "", "pdrAmplitude": f"{pdr['amp_uv']} µV (approx.)" if pdr else "",
              "symmetry": "Asymmetric" if pdr and pdr["asym"] else "Symmetric",
              "asymmetryDetails": (f"Posterior alpha power right/left ratio {pdr['ratio_rl']}" if pdr and pdr["asym"] else ""),
              "activation": [n for n in ("hv", "photic") if n in act], "sleepElements": "Sleep spindles" if metrics["spindle_epochs"] >= 3 else "Not recorded",
              "epileptiformActivity": epi, "ilaeGrade": grade, "epilepsyType": etype if strong else "",
              "scoreInterpretation": "Abnormal" if abnormal else "Normal", "scoreSignificance": sig, "scoreInterictal": rows,
              "ictalActivity": "Subclinical seizure" if any(r["hz"] > 2.5 and r["dur"] >= 10 for r in runs) else "None"}
    side_w = lambda k: k.replace("posterior", "posterior (parieto-occipital)")
    loc_parts = [f"{side_w(k)} (maximal {ch}, {n_} discharge(s))" for k, n_, ch in sites[:3]]
    if gen:
        loc_parts.insert(0, "generalised / bilateral synchronous")
    for p_ in periodic:
        loc_parts.append(p_["kind"])
    freq_parts = [f"{p_['kind']} ~{p_['hz']} Hz for {p_['dur']:.0f} s from {fmt_t(p_['t'])}" for p_ in periodic]
    freq_parts += [f"spike-wave run ~{r_['hz']:.1f} Hz for {r_['dur']:.1f} s at {fmt_t(r_['t'])}" for r_ in runs[:2]]
    if strong:
        freq_parts.append(f"{prev['rate_per_min']}/min overall ({prev['n']} in {mmss})")
    fields["epileptiformLocation"] = "; ".join(loc_parts)
    fields["epileptiformFrequency"] = "; ".join(freq_parts)

    # pages worth verifying on the trace (time in seconds from start)
    items = []
    for p_ in periodic[:2]:
        items.append({"t": round(p_["t"], 1), "kind": "periodic", "label": f"{p_['kind']} ~{p_['hz']} Hz"})
    for r_ in runs[:2]:
        items.append({"t": round(r_["t"], 1), "kind": "spike-wave", "label": f"Spike-wave run ~{r_['hz']:.1f} Hz, {r_['dur']:.1f} s"})
    taken = [i["t"] for i in items]
    for e in sorted(strong, key=lambda e: (-e["n"], -e["amp"])):
        if len(items) >= 10:
            break
        if all(abs(e["t"] - t0) > 8 for t0 in taken):
            taken.append(e["t"]); items.append({"t": round(e["t"], 1), "kind": "discharge", "label": f"Candidate discharge {e['ch']}" + (" (generalised)" if e["gen"] else "")})
    if rd_best[1] is not None and max(rd_pct.values()) >= 10:
        items.append({"t": round(rd_best[1], 1), "kind": "rhythmic delta", "label": "Rhythmic delta"})
    if "hv" in act and act["hv"]["spans"]:
        items.append({"t": float(act["hv"]["spans"][0][0]), "kind": "activation", "label": "Hyperventilation start"})
    if "photic" in act and act["photic"]["spans"]:
        items.append({"t": float(act["photic"]["spans"][0][0]), "kind": "activation", "label": "Photic stimulation start"})
    if spind.sum():
        items.append({"t": float(np.argmax(spind) * 2.0), "kind": "sleep", "label": "Spindle-range activity"})
    for sg_ in ncse["segments"][:3]:
        items.append({"t": float(sg_["t"]), "kind": "seizure pattern", "label": f"{'Periodic' if sg_.get('periodic') else 'Discharge train'} {sg_['hz']} Hz, {sg_['dur']:g} s"})
    for d_ in decr[:2]:
        items.append({"t": float(d_["t"]), "kind": "electrodecrement", "label": f"Electrodecrement ({d_['side']})"})
    for r_ in rm[:2]:
        items.append({"t": float(r_["t"]), "kind": "rhythmic theta", "label": "Temporal theta " + ("(RMTD?)" if r_["stable"] else "(evolving)")})
    items.sort(key=lambda i: i["t"])
    for i, it in enumerate(items):
        it["clock"] = fmt_t(it["t"])
    rec = []
    sleep_seen = metrics["drowsy_pct"] > 10 or metrics.get("spindle_epochs", 0) > 0
    focal_sp = [e for e in strong if not e["gen"]]
    if strong or periodic:
        rec.append("Correlate with seizure semiology and the clinical course.")
        if focal_sp or lateral:
            rec.append("MRI brain with an epilepsy protocol if not already done, to look for a structural substrate at the site of the focus.")
        if any(e["gen"] for e in strong):
            rec.append("Generalised discharges: review for photosensitivity and avoid sleep deprivation or other triggers; choose anti-seizure medication appropriate to a generalised syndrome.")
        if ncse["primary"] or ncse["pattern_le_2_5"]:
            rec.append("Possible ictal pattern: urgent clinical assessment; if consciousness is altered, consider an IV anti-seizure-medication trial with EEG monitoring.")
        if periodic:
            rec.append("Periodic discharges: look for an acute structural, metabolic, infective or toxic cause.")
    elif slowing or bgopt != "Normal for age":
        rec.append("Non-specific cerebral dysfunction: correlate clinically; consider neuroimaging, metabolic and drug causes, and repeat the EEG to document change.")
    else:
        rec.append("A normal interictal EEG does not exclude epilepsy; if the clinical suspicion persists, repeat with sleep or a prolonged recording.")
    if not sleep_seen:
        rec.append("No sleep was captured; a sleep or sleep-deprived EEG would raise the diagnostic yield.")
    corr = ("Interpret together with the clinical history, examination, medications and neuroimaging. "
            + ("Interictal epileptiform activity supports the clinical diagnosis of epilepsy but does not by itself give seizure type, aetiology or syndrome; its absence would not have excluded it." if strong else "Findings are not by themselves diagnostic and should be read in the clinical setting."))
    return {"ok": True, "recommendations": " ".join(rec), "clinicalCorrelation": corr, "metrics": metrics, "review_items": items, "fields": fields, "findingsText": findings, "impression": impression, "review_notes": notes}
