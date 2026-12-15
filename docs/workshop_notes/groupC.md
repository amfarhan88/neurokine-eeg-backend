# Group C rule-extraction note: 08 NCSE (Beniczky), 09 Slowing/Asymmetry/Periodic/Encephalopathy (Reema Chaudhary + Samita Panda), 14 Pseudo-localisation (Manjari Tripathi)
Source: Whisper transcripts, timestamps [m:ss]. "(?)" = uncertain/mis-heard. Only what lecturers said; my implementation comments are marked **ALGO**.

---------------------------------------------------------------
# 08 — NON-CONVULSIVE STATUS EPILEPTICUS (Sándor Beniczky)
---------------------------------------------------------------
## 1. Key teaching points
- EEG is mandatory to diagnose NCSE ("You cannot diagnose this condition without EEG") [1:22–1:30]. High index of suspicion, low threshold for EEG [2:35–2:53].
- Red flags: known epilepsy with rapid altered consciousness; postictal state still present half an hour after a convulsive seizure [2:05]; subtle phenomena (perioral jerks, tongue jerks, myoclonus); unexplained altered consciousness [2:53–3:31].
- Yield in no-clinical-seizure-sign patients: NCSE on EEG in 8% of ICU patients and >1/3 of ER patients [3:45]; ~30% of EEG-monitored critically ill ICU patients had NCSE [4:46]. NCSE usually develops after the acute illness, not at admission [5:07].
- CERTA trial: continuous EEG 30–48 h vs two routine 20-min EEGs; cEEG detects more seizures and changes ASM more, but no outcome difference at 6 months [5:49–6:56].
- Ictal EEG patterns in ICU = the same as in epilepsy-monitoring-unit seizures ("not rocket science") [7:34–8:01].
- **Evolution in time and space is "the fingerprint" of a seizure**; ictal pattern is "not a dead pattern… not a machine going on"; this distinguishes ictal from artefact and from interictal patterns (which do not evolve) [43:47–44:32].
- Trick: **compress the EEG time-base (30–40 s/screen) to assess evolution/fluctuation** [14:10–14:26].
- Subtle clinical phenomena in ICU can be from drugs or brainstem lesion; semiology could NOT discriminate epileptic vs non-epileptic in his study → EEG required [16:49–17:56].
- Surface EMG channels / EMG artefact on scalp channels can show time-locked jerks to a delta focus (case: delta C4 + left arm jerks → electroclinical seizure) [35:13–36:25].
- Post-craniotomy/craniectomy: same principles; spatial sampling changed (missing electrode sites) and "breach" rhythm gives high amplitude/spiky look, which alone is not enough to call a seizure — need evolution [45:21–46:11].
- Post-anoxic case: continuous + reactive (more fast activity on nociceptive stimulus) EEG without criteria = not NCSE [37:03–37:30]. Spiky GPDs >2.5 Hz on suppressed background after cardiac arrest = meets primary criterion (poor prognosis from etiology) [37:55–38:35].
- Prognosis/treatment intensity depends on aetiology (Bauer & Trinka structural vs functional axis) [41:25–42:50]. Clinical improvement may lag EEG improvement [53:13, 57:23]. Non-sedating ASM (non-benzo) raises chance of seeing clinical improvement [48:52].
- Interrater agreement of Salzburg criteria >0.8; sensitivity ≈100% (missed one patient), specificity ≈90% (false positives mainly from "fluctuation") [25:03–25:49].

## 2. Montage rules (explicit)
No formal "use X for Y" rule. What was said/shown:
- Same ictal patterns shown in **common average** and **longitudinal bipolar** montages for both generalised and focal examples [11:30–11:51, 15:07–15:56, 21:22–21:35]; pattern had to be recognisable in both. Focal spike-waves "mainly in P4 but also midline" in average montage [11:37].
- Case sequences (fluctuation, delta in C4, post-anoxic) shown in common average [32:57, 34:57]. Left=red, right=blue colour code [12:26–12:49].
- No statement that one montage is better; compression of time-base is the recommended display trick, not a montage choice.
- **ALGO:** compute criteria on both an average-reference and a bipolar derivation and require agreement (or report per-montage); don't base frequency on a single derivation.

## 3. Numeric criteria (Salzburg → ACNS 2021, as spoken)
**Entry (Salzburg):** clinical suspicion of NCSE with **≥10 minutes** of clinical symptoms before flowchart applies [8:50–9:06]. Not a screening tool for everyone [8:35].
**Primary criterion:** epileptiform discharges (spikes/polyspikes/sharp-waves/spike-wave) **>2.5 Hz** (">2.5 cycles per second") [9:14–9:28; 10:55–11:21]. Applies generalised or focal [11:30–12:00].
- **How to measure frequency:** NOT reciprocal of single cycle or 1-s count because rhythm is quasi-rhythmic; **count cycles in a 10-second epoch** [9:38–10:21]. Example: ">3 Hz, more than 30 cycles per second during 10 seconds" (as spoken; means >30 cycles per 10 s) [10:21–10:29].
**Secondary criteria** (for rhythmic activity ≤2.5 Hz or no clear discharges) [13:40–13:52]:
 1. **Evolution in time and space**: gradual change in the same direction of morphology, amplitude, frequency (time) + propagation (space). Example: starts as low-voltage high-frequency in left channels then spreads right [12:57–13:32].
 2. **Subtle clinical ictal phenomena time-locked to EEG** (poly-spike ↔ myoclonus) [15:56–18:41].
 3. **Response to IV ASM**: documented clinical AND electrographic improvement during recording (given as a test, not treatment) [18:49–19:29].
 - If only EEG improves (no clinical assessable) → **possible NCSE** [19:54–20:01].
 - **Fluctuation** (ping-pong: e.g. 2 → 2.5 → 2 → 2.5 Hz, back and forth, not monotonic) = **possible NCSE** [20:10–20:47]. Example: ~1 Hz or <1 Hz then abruptly higher frequency then lower [21:09–21:22]. Wording: "not an evolution… still suspicious" [20:47].
**Duration:** EEG criteria need only be met for **10 continuous seconds** at the peak of the abnormality (the 10-min requirement is carried by the clinical entry criterion) [22:59–23:07].
**Epileptic encephalopathy (children/baseline abnormal):** additionally need increase in prominence or frequency vs baseline EEG (1–2 months earlier), OR (if no baseline/unknown caregiver) IV ASM trial becomes compulsory [23:14–24:35].
**ACNS adaptation for ICU** (no clinical-suspicion entry step) [26:08–27:29]:
- Pattern must be present **≥10 minutes continuously**, OR fragmented summing to **≥20% of a 1-hour recording (≥12 min/h)** [27:03–27:27].
- Terms: first two criteria (>2.5 Hz discharges; evolution) = **electrographic** seizure/SE; subtle time-locked clinical phenomena or clinical+EEG improvement on IV ASM = **electroclinical** seizure/SE; fluctuation = **ictal–interictal continuum (IIC)** (replaces "possible NCSE") [27:52–29:44].
- **Seizure vs SE by duration: seizure ≥10 s; status epilepticus ≥10 min in one block, or fragmented ≥12 min summed (per hour)** [30:41–31:02].
**Upcoming consensus (unpublished, flag as tentative):** in ICU, improvement of background is rarely useful; for IIC pattern present ≥10 min continuous, ASM response = **≥1 min cessation** of the pattern; for fragmented (≥12 min/h) need breaks **≥3× longer** than spontaneous [50:33–52:22].
**Therapeutic EEG goal:** total cessation of ictal/IIC pattern, then significant drop in epileptiform discharges [53:13–53:32].
Clinical window quote: GCS example, 72 y thalamic bleed, GCS 10, fluctuation → IIC [32:32–34:14].

## 4. Look-alikes / mimics
- Muscle artefact on scalp channel mimicking/obscuring (EMG channel confirms) [35:27–35:41].
- Quasi-rhythmic delta without clinical correlate is "nothing" (not ictal) without time-locked jerk [35:13].
- Periodic discharges: GPD at ≥~3 Hz immediately meets criteria; below 2.5 Hz → IIC, needs IV ASM trial [46:35–47:15].
- Fluctuation vs evolution: monotonic vs ping-pong; fluctuation yields false positives [20:36–20:47, 25:49].
- Artefact/interictal patterns do not evolve [44:20–44:32].
- Subtle perioral/tongue jerks in ICU may be drug/brainstem, not seizure [16:57].
- Large amplitude "breach" rhythm post-craniectomy [45:33].
- Epileptic-encephalopathy children: chronic bad EEG, avoid over-treating [23:14–23:29].

## 5. Algorithm candidates
**Implementable (concrete/testable):**
- Detect epileptiform discharge trains; compute rate as **count in a sliding 10-s window** (not inter-spike reciprocal); flag if >25 discharges/10 s (>2.5 Hz) sustained for ≥10 s.
- Duration accounting: longest continuous run (≥10 min → "SE-duration") and cumulative fraction per rolling 60 min (≥20% / ≥12 min → duration criterion).
- Evolution score: across consecutive windows of a rhythmic pattern, test monotonic trend of dominant frequency, amplitude, and spatial spread (channel-count / hemisphere onset→spread); monotone in one direction → "evolution"; non-monotone alternation (e.g. 2↔2.5 Hz) → "fluctuation / IIC". Requires ≥ a few windows; thresholds for "gradual" not given by lecturer (tunable).
- Compressed 30–40 s view for evolution analysis (rendering/plot level).
- Compare against baseline recording (increase in discharge prominence/frequency) when prior EEG available.
- Optional EMG channel cross-correlation: time-lock of EMG bursts to delta/spike transients.
- Reactivity test (post-anoxic example): spectral change after annotated stimulus.
- Run on both average and bipolar and require consistency.
**Needs human judgement:** clinical suspicion/entry criterion, subtle clinical phenomena, IV ASM response (clinical improvement), etiology/prognosis, distinguishing evolution from artefact in noisy ICU data, breach rhythm, epileptic-encephalopathy baseline.

---------------------------------------------------------------
# 09 — SLOWING, ASYMMETRY, PERIODIC PATTERNS, EEG IN ENCEPHALOPATHY
(Part A: Reema Chaudhary, slowing & symmetry; Part B: Samita Panda, periodic patterns/encephalopathy)
---------------------------------------------------------------
## 1. Key teaching points
**Part A**
- EEG should be interpreted before reading the history ("Luders": analysed and classified before reading history; as objective as possible) [14:06–14:37]; localisation is essential part of classification [14:37].
- Slowing is only slowing relative to **age**; and "regional or lateralised activity slower than the homotopic contralateral side" [15:00–15:17]. Always look at the opposite side before saying one side is slow [15:20–15:31].
- Regional vs lateralised: regional = part of brain, e.g. frontotemporal (two or more regions) ; lateralised = restricted to one hemisphere [15:40–15:57, 19:16–19:22]. Scalp EEG: do not use "focal" (intracranial term); use "regional" [23:48–23:58].
- Verify background slowing is not drowsiness: arouse patient; tech should annotate alerting [18:20–18:38, 38:21].
- Types: background slow, intermittent slow (IS), continuous slow (CS); each can be generalised/regional/lateralised; adjectives to report: regional/generalised, intermittent/continuous, rhythmic [38:27–38:32].
- Intermittent slow: background stays normal, not in drowsiness context [18:54–19:16]. Intermittent rhythmic slow (IRS): more rhythmic, similar morphology, ≥2 waves/s(?) "two or more waves per second, or maybe even more delta frequency" (as spoken, ambiguous) [23:03–23:20].
- Delta slowing persisting after arousal (e.g. on multiple ASMs) → classify; theta intermittent slowing may be state change [22:00–22:22].
- Normal for old age: some regional (usually temporal, intermittent) slowing at 60–65+ is normal; classify only if delta, habitual/repeated and **>30% of the EEG** [24:44–25:08].
- Regional slowing must show a "fall-off"/field across adjacent chains (e.g. anterior + posterior temporal chains) – not just anterior two chains (which could be lateral eye movements) [25:26–25:59]. Sinusoidal/rhythmic look supports pathology → IRS left frontotemporal; imaging showed lesion [26:03–26:23].
- FIRDA/OIRDA: Cobb 1945; deep midline and posterior-fossa lesions; adults frontal (FIRDA), children posterior/occipital (OIRDA, more in kids with epilepsy); **reactive**: augmented by eye closure, exaggerated by HV, attenuated by alerting; also seen with metabolic/post-ictal [26:30–27:55].
- Hypnagogic hypersynchrony and HV in children produce generalised rhythmic theta/delta – don't call pathological [20:00–20:34].
- Continuous slow (CS): non-reactive, exceeds age-physiologic, usually irregular/polymorphic delta–theta, regional or lateralised; destructive cortical/subcortical lesions [29:07–29:39]. **Labelling CS requires >90% of the recording** and non-reactivity [31:44–31:51]. Reactivity testing (sternal rub, tactile, auditory) must be annotated by tech [30:09–30:48].
- Asymmetry = **amplitude only**; frequency difference = slowing, not asymmetry [32:24–32:43, 38:40–38:46].
- Too-high amplitude one side: skull defect (breach), craniotomy; too low: destructive lesion/hematoma/neuronal loss, malignant MCA infarct post-decompression (right side no background, attenuated to delta) [33:00–33:52, 35:00–35:52]. Terms "decreased background" (focal suppression) and "increased background" (e.g. left craniotomy/ left frontal glioma post-op) [35:20–36:50].
- Some asymmetry is physiological (e.g. IGE patient with mild asymmetry not commented) [37:30–37:48, 38:46].
**Part B**
- Encephalopathy EEG questions: truly encephalopathic vs prolonged sleep/FND; severity; aetiologic markers; NCSE?; prognosis; brain death [43:14–44:20].
- Background changes: slowing, amplitude low or high-slow, added beta/alpha-like/spindle-like activity [44:36–44:55].
- Periodic vs rhythmic: **if background is visible between discharges → periodic; if continuous delta-delta-delta with no interposed background → rhythmic** [50:02–50:12, 52:23–52:42].
- Brain ischaemia: CBF falling from 50–70 to 25–30 ml/100 g/min → slowing; isoelectric below 10–12 [67:48–68:15] (as spoken: "starts becoming normal" likely mis-speak for abnormal).
- Pattern specificity is weak: LPDs in HSV but also stroke; burst suppression not specific; triphasic waves not hepatic-specific [62:20–62:34, 63:02, 61:11–61:29].
- Triphasic-like GPDs can be NCSE → give benzodiazepine (lorazepam) test and watch EEG [59:46, 61:24–61:37, 94:36–94:56].
- ICU EEG: always test reactivity (tactile/auditory/verbal) before leaving the patient [71:35–71:52].
- Brain death: EEG only ancillary, not mandatory, not foolproof (posterior circulation stroke, bilateral large SDH can give false ECI); WBDP gives EEG less credence than angiography/TCD [74:19–75:16].

## 2. Montage rules (explicit)
- **Standard longitudinal bipolar** is the working montage "used in the clinic" ("montage one"), with chains LFT, RFT, L parasagittal, R parasagittal (+ vertex), and nomenclature T7/P7/T8/P8 for T3/T5/T4/T6 [13:20–13:53, 17:03–17:17]. All slowing examples (background, IS, IRS, regional, CS) were shown in this montage [17:20–31:00].
- **Amplitude asymmetry MUST be assessed on a referential montage**: "every time we are talking about amplitudes… it has always to be done on a referential… because I am going to talk about comparison between left and right" [34:21–34:41]; compare e.g. O1–Cz vs O2–Cz (last two derivations) [34:44–34:56]. Bipolar amplitude depends on inter-electrode distance/field orientation so is not a reliable L–R amplitude comparator (my gloss; lecturer's reason is "need to compare against a common something").
- Practice: "I am not playing with the montages here… but this is an exercise we should do every time" (switch to referential to verify asymmetry seen in bipolar) [36:47–36:56].
- Even rhythmic classification: "even on a referential it looks more rhythmic and similar in morphology" for IRS [23:12].
- Slowing localisation: assess fall-off over adjacent bipolar chains and homotopic contralateral chain [25:26–25:59].
- Transverse montage: shown from a book for LPDs of HSV encephalitis (whole left hemisphere shows periodic discharges) [62:03–62:15]. No rule beyond that.
- Sensitivity: ECI/brain death needs sensitivity **2 µV/mm** (lowest), recording ≥30 min, full electrode set [70:44–70:54, 75:38–76:04].
- **ALGO:** compute L/R amplitude ratios in referential derivations (e.g. F3/F4, C3/C4, T7/T8, P3/P4, O1/O2 vs Cz or ear/avg), use bipolar for slowing field/fall-off chains.

## 3. Numeric criteria
**Age-normal PDR / "8 for 8" rule** [16:08–16:34]: minimum posterior frequency ~8 Hz at 8 y; each year back drops 1 Hz: <7 Hz at 5 y, <6 Hz at 4 y, <5 Hz at 1 y = abnormal. (Spoken as "less than 7 hertz for 5, 6 for 4, 5 for a year old".)
**Background slow severity:** >6 Hz mild abnormality; <6 Hz moderate abnormality [18:09–18:20].
**Regional slowing in elderly:** pathologic if delta, recurrent, **>30%** of EEG [24:57–25:08].
**Continuous slow:** **>90%** of recording, non-reactive [31:44].
**Asymmetry:** more than **2:1 ratio / one side <50% of other amplitude** [32:45–33:01]; "background asymmetry of more than 50%" [34:11–34:14]. Only amplitude counts. Skull defect → increased amplitude [33:37]; destructive lesion → decreased [33:53].
**Periodic pattern definition** [45:45–46:04]: repetitive waveforms, relatively uniform morphology & duration, quantifiable inter-discharge interval, near-regular recurrence. Need **≥6 cycles** to call it periodic ("six cycle pairs"(?)) [50:17–50:32, 53:41].
**Periodicity classification via inter-burst/inter-discharge interval variability** [50:32–51:53]: example 4-s interval: ±25% (3–5 s) in >50% of cycles → periodic; 25–50% variability (2–6 s) → **quasi-periodic**; (rest of sentence garbled/missing, presumably >50% variation → no periodicity/aperiodic) ["more than 50%" fragment at 51:53–52:23 lost; (?)].
**Discharge vs burst:** duration **<0.5 s = discharge; ≥0.5 s = burst** [53:04–53:18, 78:35].
**Short vs long interval GPD:** **<4 s = short-interval; >4 s = long-interval** [56:49–57:04].
**Attenuation vs suppression** [57:21–57:58; 91:53–92:57]: attenuation = amplitude <50% of maximum ongoing background but >10 µV; **suppression = <10 µV**. Burst-suppression if bursts + suppression (<10 µV); burst-attenuation if >10 µV. In Q&A: suppression <10 µV, attenuation >10 µV, "less than 20 is what may be considered as a cutoff"; always compare to max voltage of preceding background, drop >50% [91:53–92:57]. Grade-4 description: low voltage <20 µV; ECI <10 µV, nothing at 2 µV/mm [70:28–70:54].
**Triphasic wave vs complex:** three phases: negative–positive (tallest)–negative slow; each phase longer than previous. **<200 ms = triphasic wave; >200 ms = triphasic complex** [55:03–55:48]. **Gradient (AP or PA) must last >100 ms** across leads to count [55:54–56:30]. AP gradient classic hepatic; PA gradient/posterior predominance reported in renal/metabolic (renal failure) cases [82:00–82:35].
**Periodic-pattern terminology (pre-2013 → 2012/2021 ACNS):** PLEDs/GPEDs → LPD, LPD-plus, BIPD (bilateral independent), UIPD(?)/"ipsilateral independent", MPD (multifocal); GPD short/long interval; BSP; triphasic; SIRPIDs (stimulus-induced rhythmic periodic or ictal discharges) [46:38–48:05]. "Plus" = superimposed rhythmic/fast activity or epileptiform component, indicating greater epileptogenicity [49:11–49:30; 78:50–78:58; 93:39–94:26].
**Status/seizure thresholds restated by Panda:** evolving or fast (>2.5 Hz or even <2.5 Hz) pattern lasting **>10 s** = electrographic (or electroclinical if clinical) seizure; <10 s lasting patterns classified as the pattern [58:34–59:18].
**Time base example:** SSPE complexes ~2–2.5 s long, recurring every 8–9 s at 15 mm/s (compressed) [64:37–64:54]. CJD: short-interval 1–2 Hz GPDs evolving over serial EEGs 2 weeks apart [65:47–66:13].
**Encephalopathy grading (5 grades)** [68:30–71:00]:
 - G1 mild: dominant alpha (may be reactive) + intermittent theta/delta.
 - G2 mild–moderate: dominant theta, detectable/reactive alpha, some delta.
 - G3 moderate–severe: diffuse theta/delta (spindles possible), variable reactivity/frequency/amplitude; polymorphic high-amp delta example.
 - G4 severe: burst-suppression/attenuation, or monomorphic non-reactive background (alpha/beta/theta coma); very low voltage <20 µV.
 - G5: ECI, <10 µV, none at 2 µV/mm.
 - Outcome: grade 4/5 → higher death or persistent vegetative state; grade 5 → higher death [72:11–72:27].
**Favourable ICU patterns:** reactivity, adequate amplitude, continuity, spontaneous variability, sleep spindles, polymorphic delta [71:00–71:30]. **Unfavourable:** loss of reactivity, low amplitude, burst suppression, alpha coma, periodic patterns, electrographic seizures [71:30–72:05]. Monomorphic delta/theta "more sinister" than polymorphic [69:48–70:21].
**Brain-death EEG:** ≥30 min, 2 µV/mm, full electrode set [75:45–76:04].
**Periodic discharge aetiologies as spoken:** LPD – HSV encephalitis (left frontotemporal LPD + asymmetric slowing) [54:15–54:40], also stroke [62:20]; GPD triphasic – hepatic originally, later toxic/metabolic, renal, also NCSE [61:00–61:29, 82:10–82:35]; burst suppression – anaesthetic-induced (target in NCSE), post-hypoxic (very long interburst, highly suppressed) [62:57–63:31]; poly-spike-containing bursts → not time to reduce anaesthetics [63:31–64:25]; Radermecker complexes (long interval ~8–9 s, burst ≈2–2.5 s) – SSPE [64:25–64:54]; short-interval GPDs 1–2 Hz → CJD [66:02–66:13]; BIPDs – post-SDH surgery recurrent seizures [79:06–80:17]; extreme delta brush (rhythmic delta + fast brushes on up/down slopes, stereotyped, sometimes with LPDs) – anti-NMDAR encephalitis [66:24–67:08; 83:26–84:33; 87:26–87:59]; GPDs plus fast/polyspikes in CVT patient → probable NCSE [78:06–79:02]; SSPE/other "long-duration periodic discharges" [53:54]; triphasic with PA gradient, renal failure [81:48–82:35]; GPD plus; FIRDA with metabolic; thyroid: hypothyroid → alpha attenuation, hyperthyroid → alpha accentuation, beta, mu; triphasics with TPO-Ab (Hashimoto's) and occasional epileptiform [90:12–91:16].

## 4. Look-alikes / mimics
- Drowsiness theta/hypnagogic hypersynchrony vs pathological intermittent slow → arouse, delta persists after arousal = abnormal [20:00–22:22, 23:19–23:45]. Child HV slowing = physiological [20:25].
- Glossokinetic artefact ≈ bifrontal-maximum intermittent rhythmic delta (FIRDA); check tongue-movement annotation, artefact disappears with no tongue movement [28:14–28:48].
- Lateral eye movements ≈ anterior temporal slowing: check homotopic opposite side and posterior fall-off [25:29–25:59].
- Normal elderly regional temporal slowing vs pathologic (30% + delta + persistent) [24:44–25:08].
- Triphasic waves vs NCSE GPDs vs genuine GPD: look at gradient, response to benzodiazepine [61:11–61:45].
- Rhythmic vs periodic: background between discharges [50:02–52:42].
- Lateral skull-defect high amplitude vs true increased cortical activity [33:37].
- Physiologic asymmetry vs pathological: only >2:1 [32:45–33:01, 37:38–37:48]; not frequency.
- Hypothyroid/hyperthyroid effects on alpha; ICU patient "alpha" vs real background: check reactivity [77:25–77:43].
- Attenuation vs suppression and fixed bad recording (patient not relaxing, low background) [92:25–92:43].
- ECI vs real low-amplitude activity in posterior-circulation stroke/bilateral SDH [74:36–74:55].
- Alpha coma / beta coma / theta coma = non-reactive monomorphic (not normal alpha) [69:38–69:45].

## 5. Algorithm candidates
**Implementable:**
- Age-adjusted PDR flag using "8 for 8" table (8 Hz@8y, 7@5y, 6@4y, 5@1y) as minimum; severity: PDR/background dominant >6 Hz mild, <6 Hz moderate.
- Slowing: relative theta/delta power per region vs age norm and vs homotopic side (frequency asymmetry reported as *slowing*, not asymmetry); fraction of epochs with focal delta → ">30% of EEG" rule for regional slowing (esp. age ≥60–65), ">90% of recording" for continuous slow; "intermittent" otherwise.
- Rhythmicity of slowing: autocorrelation/spectral peak sharpness over ≥ several cycles (IRS/FIRDA/OIRDA) with frontal vs occipital maxima and reactivity to eye opening/closing/HV/alerting (needs annotations).
- Amplitude asymmetry on referential channels: ratio of RMS/envelope for homotopic pairs; flag <50% (>2:1) and report "decreased/increased" side; require sustained across epochs; exclude artefact; compute bipolar only for localisation.
- Periodic vs rhythmic: detect discrete discharges; compute inter-discharge intervals; require ≥6 consecutive; IDI variability ±25% (>50% of cycles) → periodic, 25–50% → quasi-periodic; interposed background present → periodic vs continuous → rhythmic; duration <0.5 s discharge vs ≥0.5 s burst; <4 s short vs >4 s long interval; "plus" if fast/rhythmic superimposed; distribution (lateralised/bilateral/generalised) from channel involvement.
- Attenuation/suppression: envelope vs running max of background; <50% & >10 µV = attenuation; <10 µV = suppression; burst-suppression ratio; ECI check (<2 µV amplitude equivalents) over ≥30 min with caveat.
- Triphasic features: duration of complex (<200 ms vs >200 ms), AP/PA lag via cross-correlation across ≥100 ms.
- Encephalopathy grade 1–5 from dominant frequency, reactivity, continuity, amplitude (<20 µV, <10 µV), monomorphic vs polymorphic (variance of spectral content over time).
- Spectral flag: extreme delta brush (continuous rhythmic delta ~1–3 Hz with beta bursts riding the slopes) — template/spectrogram-based, tentative.
- Favourable vs unfavourable ICU feature checklist (reactivity, continuity, variability, spindles vs BS, periodic patterns, seizures).
**Needs human judgement:** drowsiness vs pathology (state scoring), glossokinetic/eye movement artefact discrimination, etiologic attribution, triphasic vs NCSE (benzodiazepine test), brain death, comparing to clinical context, interpreting quasi-periodicity cut (partially garbled), physiologic asymmetry.

---------------------------------------------------------------
# 14 — PSEUDO-LOCALISATION (Manjari Tripathi)
---------------------------------------------------------------
## 1. Key teaching points
- Semiology + EEG lateralise in ~95% of focal epilepsy, but several entities falsely localise or lateralise [0:26–1:03].
- Don't localise from initial semiology or onset alone: semiology often results from propagation to expressive cortex; true onset may be in a "non-expressive" area (large frontal regions) [4:38–6:03; 7:04].
- Examples: occipital seizure → focal tonic (patient doesn't perceive visual symptoms) [6:03–6:18]; mesial temporal dystonia/abdominal aura due to propagation to basal ganglia, SMA, insula/peri-insula rather than hippocampus [6:27–6:58]; SMA-type fencing posture can come from distant onset [5:14–5:30].
- **Children <6 y:** focal lesions give generalised seizures (Nordli): <2 y tonic symmetric (spasms), 2–6 y global unresponsiveness without focal features, >6 y typical focal features (dystonia, perioral automatisms, aura) [7:12–8:31]. Large perinatal encephaloclastic lesions in India → generalised interictal abnormality (e.g. generalised 2 Hz spike-wave, pseudo-Lennox–Gastaut) and generalised semiology [8:31–9:12].
- Remy et al. surgical series (1991–2009; interictal and ictal onset vs resected lesional lobe) [9:21–15:58]:
  - Interictal discharges exclusively in lesional lobe: temporal just under **60%**, frontal ~**30%**, central ~**15–18%**, parieto-occipital ~**10%** [11:16–12:04].
  - "Gray" ≤50% in lesional lobe; white = no interictal discharges at all; white highest in central lesions → many central epilepsies have no interictal discharges; ~5–10% of focal epilepsies (more posterior/extratemporal) have none [11:30–14:04].
  - Ictal onsets exclusively from lesional lobe: temporal ~**60%**; central lesion: ictal onset in lesional lobe only ~**30%**, **~60% outside** lesional lobe [14:34–15:45].
  - Take-home: more non-temporal/posterior/central → less chance that interictal/ictal EEG lobe equals lesional lobe; "not very prudent to be dogmatic"; report electrode (e.g. "P4 shows phase reversal"), not "parietal lobe epilepsy" [12:25–13:22].
- Normal EEG doesn't exclude focal epilepsy: first interictal EEG without sleep/short duration picks up ~**50%**; with sleep, 40-min recording, sleep-deprived → ~**80%** [57:17–57:45]. Focal postictal slowing supports a seizure when spikes absent [58:05–58:16]. Diagnosis is clinical; EEG corroborates [57:13, 58:00].

## 2. Montage rules (explicit)
- **End-of-chain phenomenon:** at the end of a bipolar chain you get O1/O2 confusion; remedies: **switch to average or Laplacian montage**, or **add extra electrode beyond O1/O2 / increase electrode density at chain end**; otherwise false lateralisation even in end-of-chain lesions [2:20–2:51].
- Filters: muscle artefact at ictal onset can hide onset; ensure **high-frequency filter above 60 Hz** (not set lower) or it looks falsely contralateral/concordant [3:39–4:03] (as spoken: "haven't put the high frequency filter above 60").
- Ictal EEG examples reported by electrode chain (T5–O1 sharps; F8/T4 broad sharps; T4 onset delta) [42:17–42:37, 49:03–49:15]; recommended reporting at the electrode/phase-reversal level not lobe level [12:49–13:10].
- No other montage-specific rule given (e.g. no explicit average vs bipolar rule for midline dipoles). "Midline lesion buried deep may have dipoles oriented so negativity is picked up on the opposite scalp" [2:07–2:23] — implication: scalp polarity/side can be misleading for midline sources; no montage fix given.

## 3. Causes of false localisation / lateralisation and recommended checks
| Cause | Mechanism as said | Lecturer's check/recommendation | ts |
|---|---|---|---|
| Hypothalamic hamartoma (HH) | midline lesion; scalp onset temporal, frontal, or global/GPFA; interictal falsely localising; MEG also temporal/frontal not hypothalamic | Look at hypothalamus on MRI when MRI "normal" in West/LGS/tonic spasms/drop attacks, esp. India; gelastic semiology (mirthless, stereotyped, mechanical, brief); only video-EEG, high-res MRI, neuropsychology needed; PET/SPECT/MEG not needed | 16:07–37:52, 25:22–26:14 |
| Large encephaloclastic cavity | no tissue to propagate → onset on contralateral side via commissures | think false lateralisation when large malacia | 1:26–2:01 |
| Deep midline lesion | dipole orientation: negativity opposite side | (no fix given) | 2:07–2:23 |
| End-of-chain | O1/O2 confusion | switch to average/Laplacian; add electrodes | 2:20–2:51 |
| "Burnt-out" hippocampal sclerosis | atrophic hippocampus has little tissue → fast spread via hippocampal/anterior commissure → scalp onset contralateral to HS | consider pseudo-lateralisation | 2:56–3:33 |
| Muscle artefact at onset | hides onset; poor HFF | ensure HFF >60 Hz | 3:33–4:03 |
| Frontal onsets | falsely lateralising and falsely generalised; secondary bilateral synchrony with few-ms delay looks generalised | (none) | 4:03–4:22 |
| Non-expressive-area origin | propagation to motor/SMA/language/sensory cortex | don't localise on semiology alone; use all modalities | 4:22–6:03 |
| Mesial temporal semiology | dystonia, abdominal aura via basal ganglia/SMA/insula | same | 6:27–6:58 |
| Age <6 y | generalised seizures from focal lesions | age-specific semiology (see §1) | 7:12–8:31 |
| Large perinatal lesions (India) | generalised interictal; pseudo-LGS; generalised semiology; pseudo-lateralisation | consider structural lesion | 8:31–9:12 |
| Lobar interictal/ictal discordance (Remy) | non-temporal lobes mismatch | report electrodes; don't over-localise; absence of IED ≠ no epilepsy | 9:21–15:58 |
| Precuneus | rich connectivity; anterior=sensorimotor, central=cognitive/associative, posterior=visual; propagates via IFOF/ILF to give frontal or temporal semiology; ictal EEG temporal; MEG/PET/SPECT used (PET hypometabolism right precuneus; SPECT lateral to it; MEG similar) | multimodality: MRI cortical thickening, PET, SPECT, MEG; ictal speech favoured right in that case | 38:00–43:28 |
| Fusiform/occipital/posterior temporal | IFOF, ILF → temporal/frontal semiology | same | 43:31–44:23 |
| Insula | buried; networks: temporo-perisylvian-insular, temporolimbic, mesial/orbitofrontal-insular; semiology frontal/perisylvian/temporal; sensory phenomena (face/throat) mimic sensory cortex; ictal onset rhythmic delta evolving on scalp | consider insula when imaging/ictal onset discordant; SEEG/tractography | 44:23–47:23 |
| Peri-Rolandic | propagation to frontal gives gelastic/other | e.g. perirolandic gliosis with gelastic seizures labelled pseudo-seizures | 34:46–35:35 |
| Pseudo-temporal-lobe epilepsy (posterior temporal/lingual/occipital-temporal) | temporal-like prolonged oral automatisms; sharps T5-O1 | **Red flags**: atypical auras (auditory/visual/sensory, early blinking), non-localising scalp EEG, no hippocampal sclerosis, posterior temporal EEG (T5/O1), generalises more often (temporal-plus). Do ictal SPECT, MEG, PET, SEEG; avoid temporal resection on normal-looking temporal lobe based only on PET hypermetabolism (PET area is broader than lesion) | 47:27–49:55, 52:14–52:27, 54:07–54:58 |
| Temporal-plus | generalises more often than mesial TLE | | 56:30–56:52 |
| Gelastic seizure sources | hypothalamus (mirthless, brief, stereotyped, mechanical), temporal (prolonged, with mirth, more natural; basi/pole/posterior temporal/amygdala), frontal (cingulate/orbitofrontal/opercular – unnatural, no mirth); also dacrystic (cry) with posterior temporal (tears) vs frontal forced vs hypothalamic brief | search order: hypothalamus → anterior cingulate → frontal pole, temporal pole, basitemporal | 22:13–24:12, 36:26–36:47, 56:02–56:21 |
| Ictal SPECT/MEG | HH ictal onset on scalp is temporal; MEG localises to temporal/frontal; | don't trust single modality | 37:12–37:52 |
Further statements: PET hypermetabolism can be broader than lesion; concordant semiology+EEG with no MRI lesion → suspect pseudo-localisation, do ictal SPECT ± MEG before resection [54:07–54:58]; resource-limited: confirm true drug resistance, need ≥1.5 T MRI + video-EEG concordance; avoid surgery with normal MRI [60:38–61:58].

## 4. Look-alikes / mimics
- Gelastic seizure vs cataplexy (REM intrusion, laugh then collapse) vs gelastic syncope vs psychiatric laughter [24:12–24:51]. Pseudo-seizures label wrongly applied to perirolandic lesion [35:16].
- Pseudo-TLE vs true TLE: auras and T5-O1 sharps; no HS [47:27–48:06].
- HH EEG mimics LGS/West/GPFA/generalised EEG; or temporal lesion [28:48–33:22].
- Central epilepsy w/o IED vs non-epileptic [14:04].
- Insular sensory seizure vs sensory cortex [47:09–47:23].
- Frontal secondary bilateral synchrony vs primary generalised [4:10–4:22].
- Muscle artefact at onset vs contralateral onset [3:39–4:03].

## 5. Algorithm candidates
**Implementable:**
- Report localisation at **electrode/chain level** (phase reversal channel, max amplitude electrode), with confidence caveats; avoid "X-lobe epilepsy" claims, especially for central/parieto-occipital/frontal (add caveat text using Remy percentages).
- Auto-flag end-of-chain: if maximal activity is in O1/O2 (or first/last electrode of a bipolar chain) re-evaluate in average and Laplacian montages and suggest extra electrodes; compare lateralisation between montages; flag disagreement.
- Flag if HFF <60 Hz in recording or muscle-band (>~30–60 Hz) power at ictal onset.
- Age <6 y: flag generalised-appearing EEG as possibly focal lesion (caveat), >6 for focal.
- Generalised/bilateral-synchronous interictal patterns with asymmetric amplitude/slowing → caveat "possible large unilateral lesion".
- Report caveat when midline/vertex/frontal discharges are encountered (HH, SMA, deep midline) with generalised paroxysmal fast activity + electrodecrement.
- "Absence of epileptiform activity does not exclude epilepsy"; apply to normal-EEG statement; note sleep/duration (~50% vs ~80% yield).
- Postictal focal slowing as supportive finding.
**Needs human judgement:** semiology interpretation, lesion detection on MRI (HH, precuneus, insula), PET/SPECT/MEG/SEEG integration, gelastic type discrimination, mesial vs pseudo-temporal decision, decisions on surgery.

---------------------------------------------------------------
# CROSS-LECTURE NOTES FOR ANALYSER DESIGN
- Frequency criteria: epileptiform >2.5 Hz (counted per 10-s window); ≥10 s for seizure; ≥10 min/≥12 min per h for SE; discharge <0.5 s; short-interval GPD <4 s.
- Amplitude rules: asymmetry only amplitude (>2:1/<50%), on referential; attenuation <50% of background and >10 µV; suppression <10 µV; ECI <10 µV / nothing at 2 µV/mm for ≥30 min.
- Slowing: PDR minima by age (8 for 8), >6 Hz mild/<6 Hz moderate, regional slow ≥30% of record in elderly, CS >90%.
- Montage policy extracted: bipolar longitudinal for slowing/fall-off and pattern recognition; referential for amplitude comparison; average/Laplacian + extra electrodes when end-of-chain; both average and bipolar for ictal patterns (Beniczky); HFF >60 Hz.
- Caveats list: transcript gaps (09 [51:53–52:23] periodicity >50% sentence lost; 14 [33:52], [39:39] hallucinated "hall hall" loops; Panda "starts becoming normal" likely "abnormal").
