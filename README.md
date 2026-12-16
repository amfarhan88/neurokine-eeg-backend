# neurokine-eeg-backend

FastAPI + MNE service for NeuroKine EMR (Railway). Endpoints: `/analyze` (older metrics), `/analyze-report` (rule-based, no-AI EEG report), EDF study storage routes.

## Files
- `main.py` - routes. `eeg_report.py` - analyser (`analyze_recording(path, age_years, exclude)`). `eeg_rules.py` - workshop-derived rule helpers (IFCN counting, benign variants, end-of-chain, electrodecrement, sleep index, RMTD, DEE patterns, NCSE screen).
- `docs/workshop_notes/` - rule notes from the 10th National EEG Workshop and the NIMHANS DEE deck.

## Rules
- **Every new `.py` module must be added to the Dockerfile `COPY` line**, otherwise production returns 500 (`ModuleNotFoundError`) which the browser reports as a CORS error.
- Detections are candidates for physician confirmation; wording stays in the frontend (`src/lib/reportNote.js`).
- Tested on synthetic EDFs only; validate thresholds on real recordings.
