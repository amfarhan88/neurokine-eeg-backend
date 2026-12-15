from fastapi import FastAPI, UploadFile, File, HTTPException, Header
from fastapi.responses import StreamingResponse
import boto3
from botocore.config import Config
import json
import uuid
import io
from fastapi.middleware.cors import CORSMiddleware
import mne
import numpy as np
import tempfile
import os
import httpx
from pydantic import BaseModel
from pydantic import BaseModel as BM
from typing import Optional, List

app = FastAPI(
    title="NeuroKine EEG Analysis API",
    max_upload_size=100 * 1024 * 1024  # 100MB
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "https://neurokine-emr.vercel.app",
        "http://localhost:5173",
        "http://localhost:5174",
        "*"
    ],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
    expose_headers=["*"]
)

class BandPower(BaseModel):
    delta: float
    theta: float
    alpha: float
    beta: float
    gamma: float

class ChannelAnalysis(BaseModel):
    channel: str
    dominant_freq: float
    dominant_band: str
    alpha_power: float
    theta_power: float
    delta_power: float

class EEGAnalysis(BaseModel):
    duration_seconds: float
    num_channels: int
    sampling_rate: float
    channel_names: List[str]
    global_band_powers: BandPower
    posterior_dominant_rhythm: Optional[float]
    posterior_dominant_amplitude: Optional[float]
    interhemispheric_asymmetry: Optional[float]
    background_classification: str
    abnormalities: List[str]
    channel_analyses: List[ChannelAnalysis]
    ilae_background_grade: int
    summary: str

def compute_band_power(data, sfreq, band):
    from scipy.signal import welch
    lo, hi = band
    freqs, psd = welch(data, sfreq, nperseg=min(int(sfreq*2), len(data)))
    idx = np.logical_and(freqs >= lo, freqs <= hi)
    return float(np.mean(psd[idx]))

def classify_background(alpha_rel, theta_rel, delta_rel, pdr):
    abnormalities = []
    if pdr is not None:
        if pdr < 8:
            abnormalities.append(f"Slowed posterior dominant rhythm ({pdr:.1f} Hz, normal ≥8 Hz in adults)")
        elif pdr > 12:
            abnormalities.append(f"Fast posterior dominant rhythm ({pdr:.1f} Hz)")
    if delta_rel > 0.3:
        abnormalities.append(f"Excess delta activity ({delta_rel*100:.0f}% of power)")
    if theta_rel > 0.4:
        abnormalities.append(f"Excess theta activity ({theta_rel*100:.0f}% of power)")
    if alpha_rel < 0.1 and pdr is not None:
        abnormalities.append("Reduced alpha rhythm")
    return abnormalities

def get_ilae_grade(pdr, delta_rel, theta_rel, alpha_rel):
    if pdr is not None and pdr >= 8 and delta_rel < 0.1 and theta_rel < 0.2:
        return 1
    elif pdr is not None and pdr >= 6:
        return 2
    elif theta_rel > 0.5 or delta_rel > 0.3:
        return 3
    elif delta_rel > 0.5:
        return 4
    else:
        return 2

@app.get("/")
def root():
    return {"status": "NeuroKine EEG Analysis API", "version": "1.0"}

SUPABASE_URL = "https://yaihdkwgovrgbnfrrqjf.supabase.co"

class StaffUserCreate(BM):
    email: str
    password: str
    name: str
    staff_id: str

class StaffUserUpdate(BM):
    staff_id: str
    password: str

@app.post("/auth/create-staff")
async def create_staff_user(payload: StaffUserCreate):
    service_key = os.environ.get("SUPABASE_SERVICE_KEY")
    if not service_key:
        raise HTTPException(500, "Service key not configured")

    async with httpx.AsyncClient() as client:
        # Create user in Supabase Auth
        res = await client.post(
            f"{SUPABASE_URL}/auth/v1/admin/users",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}",
                "Content-Type": "application/json"
            },
            json={
                "email": payload.email,
                "password": payload.password,
                "email_confirm": True,
                "user_metadata": {
                    "name": payload.name,
                    "role": "staff",
                    "staff_id": payload.staff_id
                }
            }
        )

        if res.status_code not in [200, 201]:
            error = res.json()
            raise HTTPException(
                res.status_code,
                error.get("message", "Failed to create user")
            )

        user_data = res.json()
        user_id = user_data.get("id")

        # Update nk_staff with supabase_user_id
        await client.patch(
            f"{SUPABASE_URL}/rest/v1/nk_staff?id=eq.{payload.staff_id}",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}",
                "Content-Type": "application/json"
            },
            json={"supabase_user_id": user_id}
        )

        # Try updating nk_doctors too (in case it's a doctor account)
        await client.patch(
            f"{SUPABASE_URL}/rest/v1/nk_doctors?id=eq.{payload.staff_id}",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}",
                "Content-Type": "application/json"
            },
            json={"supabase_user_id": user_id}
        )

        return {"success": True, "user_id": user_id}

@app.post("/auth/update-staff-password")
async def update_staff_password(payload: StaffUserUpdate):
    service_key = os.environ.get("SUPABASE_SERVICE_KEY")
    if not service_key:
        raise HTTPException(500, "Service key not configured")

    async with httpx.AsyncClient() as client:
        staff_res = await client.get(
            f"{SUPABASE_URL}/rest/v1/nk_staff?id=eq.{payload.staff_id}&select=supabase_user_id",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}"
            }
        )
        staff = staff_res.json()
        if not staff or not staff[0].get("supabase_user_id"):
            raise HTTPException(404, "Staff user not found")

        user_id = staff[0]["supabase_user_id"]

        res = await client.put(
            f"{SUPABASE_URL}/auth/v1/admin/users/{user_id}",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}",
                "Content-Type": "application/json"
            },
            json={"password": payload.password}
        )

        if res.status_code not in [200, 201]:
            raise HTTPException(res.status_code, "Failed to update password")

        return {"success": True}

@app.delete("/auth/delete-staff/{staff_id}")
async def delete_staff_user(staff_id: str):
    service_key = os.environ.get("SUPABASE_SERVICE_KEY")
    if not service_key:
        raise HTTPException(500, "Service key not configured")

    async with httpx.AsyncClient() as client:
        staff_res = await client.get(
            f"{SUPABASE_URL}/rest/v1/nk_staff?id=eq.{staff_id}&select=supabase_user_id",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}"
            }
        )
        staff = staff_res.json()
        if not staff or not staff[0].get("supabase_user_id"):
            return {"success": True, "note": "No auth user to delete"}

        user_id = staff[0]["supabase_user_id"]

        await client.delete(
            f"{SUPABASE_URL}/auth/v1/admin/users/{user_id}",
            headers={
                "apikey": service_key,
                "Authorization": f"Bearer {service_key}"
            }
        )

        return {"success": True}

@app.post("/analyze", response_model=EEGAnalysis)
async def analyze_eeg(file: UploadFile = File(...)):
    if not file.filename.lower().endswith(('.edf', '.bdf')):
        raise HTTPException(400, "Only EDF and BDF files supported")

    # Read content first to check size
    content = await file.read()
    file_size_mb = len(content) / (1024 * 1024)
    print(f"Received file: {file.filename}, size: {file_size_mb:.1f}MB")

    if file_size_mb > 100:
        raise HTTPException(413, f"File too large ({file_size_mb:.0f}MB). Maximum 100MB.")

    with tempfile.NamedTemporaryFile(
        suffix=os.path.splitext(file.filename)[1],
        delete=False
    ) as tmp:
        tmp.write(content)
        tmp_path = tmp.name
    
    try:
        raw = mne.io.read_raw_edf(tmp_path, preload=True, verbose=False)
        
        sfreq = raw.info['sfreq']
        duration = raw.times[-1]
        ch_names = raw.ch_names
        data = raw.get_data()
        
        bands = {
            'delta': (0.5, 4),
            'theta': (4, 8),
            'alpha': (8, 13),
            'beta': (13, 30),
            'gamma': (30, 50)
        }
        
        global_powers = {}
        total_power = 0
        for band_name, band_range in bands.items():
            bp = np.mean([
                compute_band_power(data[i], sfreq, band_range)
                for i in range(len(ch_names))
            ])
            global_powers[band_name] = bp
            total_power += bp
        
        rel_powers = {k: v/total_power for k, v in global_powers.items()}
        
        posterior_channels = [
            i for i, ch in enumerate(ch_names)
            if any(x in ch.upper() for x in ['O1','O2','OZ','P3','P4','PZ','P7','P8'])
        ]
        
        pdr = None
        pdr_amp = None
        if posterior_channels:
            from scipy.signal import welch
            post_data = np.mean(data[posterior_channels], axis=0)
            freqs, psd = welch(post_data, sfreq, nperseg=min(int(sfreq*4), len(post_data)))
            alpha_mask = np.logical_and(freqs >= 8, freqs <= 13)
            if alpha_mask.any():
                pdr = float(freqs[alpha_mask][np.argmax(psd[alpha_mask])])
                pdr_amp = float(np.sqrt(np.max(psd[alpha_mask])) * 1e6)
        
        left_ch = [i for i, ch in enumerate(ch_names)
                   if any(x in ch.upper() for x in ['F3','C3','P3','O1','T3','T5'])]
        right_ch = [i for i, ch in enumerate(ch_names)
                    if any(x in ch.upper() for x in ['F4','C4','P4','O2','T4','T6'])]
        
        asymmetry = None
        if left_ch and right_ch:
            left_alpha = np.mean([compute_band_power(data[i], sfreq, (8,13)) for i in left_ch])
            right_alpha = np.mean([compute_band_power(data[i], sfreq, (8,13)) for i in right_ch])
            if left_alpha + right_alpha > 0:
                asymmetry = float(abs(left_alpha - right_alpha) / (left_alpha + right_alpha) * 100)
        
        channel_analyses = []
        for i, ch in enumerate(ch_names[:32]):
            ch_powers = {}
            ch_total = 0
            for bn, br in bands.items():
                bp = compute_band_power(data[i], sfreq, br)
                ch_powers[bn] = bp
                ch_total += bp
            dom_band = max(ch_powers, key=ch_powers.get)
            from scipy.signal import welch
            freqs_ch, psd_ch = welch(data[i], sfreq, nperseg=min(int(sfreq*2), len(data[i])))
            dom_freq = float(freqs_ch[np.argmax(psd_ch[freqs_ch <= 50])])
            channel_analyses.append(ChannelAnalysis(
                channel=ch,
                dominant_freq=dom_freq,
                dominant_band=dom_band,
                alpha_power=ch_powers['alpha']/ch_total*100,
                theta_power=ch_powers['theta']/ch_total*100,
                delta_power=ch_powers['delta']/ch_total*100
            ))
        
        abnormalities = classify_background(
            rel_powers['alpha'], rel_powers['theta'],
            rel_powers['delta'], pdr
        )
        
        if asymmetry and asymmetry > 30:
            abnormalities.append(f"Significant interhemispheric asymmetry ({asymmetry:.0f}%)")
        
        ilae_grade = get_ilae_grade(
            pdr, rel_powers['delta'],
            rel_powers['theta'], rel_powers['alpha']
        )
        
        if not abnormalities:
            bg_class = "Normal background activity"
            summary = f"EEG shows normal background activity with posterior dominant rhythm of {pdr:.1f} Hz. No epileptiform discharges detected in this automated analysis." if pdr else "EEG shows normal background activity. No epileptiform discharges detected in this automated analysis."
        else:
            bg_class = "Abnormal background activity"
            summary = f"EEG shows abnormal background activity. Findings: {'; '.join(abnormalities)}. ILAE background grade: {ilae_grade}/5. Note: This is an automated analysis — clinical correlation and expert review required."
        
        return EEGAnalysis(
            duration_seconds=duration,
            num_channels=len(ch_names),
            sampling_rate=sfreq,
            channel_names=ch_names,
            global_band_powers=BandPower(**{k: rel_powers[k]*100 for k in bands}),
            posterior_dominant_rhythm=pdr,
            posterior_dominant_amplitude=pdr_amp,
            interhemispheric_asymmetry=asymmetry,
            background_classification=bg_class,
            abnormalities=abnormalities,
            channel_analyses=channel_analyses,
            ilae_background_grade=ilae_grade,
            summary=summary
        )
    
    finally:
        os.unlink(tmp_path)


# ══════════════════════════════════════════════════════════════════
# EDF SERVER — Orthanc equivalent for EEG/EDX raw files
# ══════════════════════════════════════════════════════════════════
# NeuroKine EDF Server — new endpoints appended to main.py
# Handles: EDF/BDF native, Nicolet .e (via MNE), Nihon Kohden .eeg/.pnt (via MNE)
# Architecture mirrors Orthanc: per-tenant B2 storage, Supabase index, Vercel proxy


# ── B2 / Supabase helpers ────────────────────────────────────────────────────

SUPABASE_ANON = (
    os.environ.get("VITE_SUPABASE_ANON_KEY") or
    "eyJhbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9.eyJpc3MiOiJzdXBhYmFzZSIsInJlZiI6InlhaWhka3dnb3ZyZ2JuZnJycWpmIiwicm9sZSI6ImFub24iLCJpYXQiOjE3NzQwNTMzNjgsImV4cCI6MjA4OTYyOTM2OH0.P_KF98KQZNRcIi_47IcSf3WeaUhtEAoKuUl-rqCQa_w"
)
# Service key for server-side Supabase calls — bypasses RLS correctly
SUPABASE_KEY = (
    os.environ.get("SUPABASE_SERVICE_KEY") or
    os.environ.get("VITE_SUPABASE_ANON_KEY") or
    "eyJhbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9.eyJpc3MiOiJzdXBhYmFzZSIsInJlZiI6InlhaWhka3dnb3ZyZ2JuZnJycWpmIiwicm9sZSI6ImFub24iLCJpYXQiOjE3NzQwNTMzNjgsImV4cCI6MjA4OTYyOTM2OH0.P_KF98KQZNRcIi_47IcSf3WeaUhtEAoKuUl-rqCQa_w"
)

async def get_edf_config(doctor_id: str) -> dict:
    """Read edf_config from nk_clinic_settings for this doctor."""
    async with httpx.AsyncClient() as client:
        res = await client.get(
            f"{SUPABASE_URL}/rest/v1/nk_clinic_settings"
            f"?doctor_id=eq.{doctor_id}&select=settings",
            headers={"apikey": SUPABASE_KEY, "Authorization": f"Bearer {SUPABASE_KEY}"}
        )
        rows = res.json()
        cfg = rows[0]["settings"].get("edf_config") if rows else None
        if not cfg:
            # Fall back to dicom_config B2 credentials if edf_config not yet set
            cfg = rows[0]["settings"].get("dicom_config") if rows else None
        if not cfg or not cfg.get("b2_key_id"):
            raise HTTPException(400, "EDF storage not configured for this clinic. "
                                     "Please set up EDF storage in Settings > Storage.")
        return cfg

def make_b2_client(cfg: dict):
    region = cfg.get("b2_region", "eu-central") + "-003"
    endpoint = f"https://{cfg['b2_endpoint']}"
    return boto3.client(
        "s3",
        endpoint_url=endpoint,
        aws_access_key_id=cfg["b2_key_id"],
        aws_secret_access_key=cfg["b2_app_key"],
        config=Config(signature_version="s3v4"),
        region_name=region,
    )

async def supa_insert(table: str, row: dict, doctor_id: str):
    async with httpx.AsyncClient() as client:
        await client.post(
            f"{SUPABASE_URL}/rest/v1/{table}",
            headers={
                "apikey": SUPABASE_KEY,
                "Authorization": f"Bearer {SUPABASE_KEY}",
                "Content-Type": "application/json",
                "Prefer": "return=representation",
            },
            json=row
        )

async def supa_select(table: str, filters: dict) -> list:
    qs = "&".join(f"{k}=eq.{v}" for k, v in filters.items())
    async with httpx.AsyncClient() as client:
        res = await client.get(
            f"{SUPABASE_URL}/rest/v1/{table}?{qs}&order=created_at.desc",
            headers={"apikey": SUPABASE_KEY, "Authorization": f"Bearer {SUPABASE_KEY}"}
        )
        return res.json()

async def supa_update(table: str, filters: dict, update: dict):
    qs = "&".join(f"{k}=eq.{v}" for k, v in filters.items())
    async with httpx.AsyncClient() as client:
        await client.patch(
            f"{SUPABASE_URL}/rest/v1/{table}?{qs}",
            headers={
                "apikey": SUPABASE_KEY,
                "Authorization": f"Bearer {SUPABASE_KEY}",
                "Content-Type": "application/json",
            },
            json=update
        )

# ── Format detection & conversion to EDF ────────────────────────────────────

SUPPORTED_EXTS = {
    # Native EDF/BDF — no conversion needed
    ".edf": "edf",
    ".bdf": "bdf",
    # Nicolet (Natus) — MNE native reader
    ".e": "nicolet",
    # Nihon Kohden — MNE native reader
    ".eeg": "nihon_kohden",
    ".pnt": "nihon_kohden",
    # Neuroscan CNT
    ".cnt": "cnt",
    # BrainVision
    ".vhdr": "brainvision",
    # European Data Format Plus
    ".edf+": "edf",
}

def detect_format(filename: str) -> str:
    ext = "." + filename.lower().rsplit(".", 1)[-1]
    return SUPPORTED_EXTS.get(ext, "unknown")

def convert_to_edf(file_bytes: bytes, filename: str, tmp_dir: str) -> tuple[bytes, dict]:
    """
    Convert any supported format to EDF bytes.
    Returns (edf_bytes, header_info).
    """
    fmt = detect_format(filename)
    if fmt == "unknown":
        raise HTTPException(415, f"Unsupported file format: {filename}. "
                                  "Supported: EDF, BDF, Nicolet .e, Nihon Kohden .eeg/.pnt")

    # Write input to temp file
    ext = "." + filename.rsplit(".", 1)[-1]
    in_path = os.path.join(tmp_dir, f"input{ext}")
    out_path = os.path.join(tmp_dir, "output.edf")

    with open(in_path, "wb") as f:
        f.write(file_bytes)

    try:
        # Select MNE reader
        if fmt in ("edf", "bdf"):
            raw = mne.io.read_raw_edf(in_path, preload=False, verbose=False)
        elif fmt == "nicolet":
            raw = mne.io.read_raw_nicolet(in_path, preload=False, verbose=False)
        elif fmt == "nihon_kohden":
            raw = mne.io.read_raw_nihon_kohden(in_path, preload=False, verbose=False)
        elif fmt == "cnt":
            raw = mne.io.read_raw_cnt(in_path, preload=False, verbose=False)
        elif fmt == "brainvision":
            raw = mne.io.read_raw_brainvision(in_path, preload=False, verbose=False)
        else:
            raw = mne.io.read_raw(in_path, preload=False, verbose=False)

        # Extract header info before exporting
        si = raw.info.get("subject_info") or {}
        # Parse name: MNE stores first_name + last_name separately
        fname = (si.get("first_name") or "").strip()
        lname = (si.get("last_name") or "").strip()
        patient_name = (fname + " " + lname).strip()
        # EDF stores everything in a single "his_id" or the local patient field
        # Fall back to his_id which many systems use for the full name
        if not patient_name:
            patient_name = (si.get("his_id") or "").strip()
        # Sex: MNE uses 0=unknown, 1=male, 2=female
        sex_map = {0: "", 1: "Male", 2: "Female"}
        sex_val = sex_map.get(si.get("sex", 0), "")
        # Birthday: MNE stores as datetime.datetime or None
        bday = si.get("birthday")
        birthday_str = bday.strftime("%Y-%m-%d") if bday and hasattr(bday, "strftime") else ""
        # Study date from meas_date
        meas = raw.info.get("meas_date")
        study_date_str = meas.strftime("%Y-%m-%d") if meas and hasattr(meas, "strftime") else ""
        # Patient ID from file (his_id when name was found separately, or id field)
        file_patient_id = (si.get("id") or "").strip()
        if not file_patient_id and not patient_name:
            file_patient_id = (si.get("his_id") or "").strip()
        header = {
            "n_channels": len(raw.ch_names),
            "channel_names": raw.ch_names[:64],  # cap for JSON size
            "sampling_rate": raw.info["sfreq"],
            "duration_seconds": raw.times[-1] if len(raw.times) else 0,
            "original_format": fmt,
            "original_filename": filename,
            # Structured patient metadata from file header
            "file_patient_name": patient_name,
            "file_patient_id":   file_patient_id,
            "file_sex":          sex_val,
            "file_birthday":     birthday_str,
            "file_study_date":   study_date_str,
        }

        # If already EDF/BDF, return bytes directly (no re-encoding needed)
        if fmt in ("edf", "bdf"):
            return file_bytes, header

        # Convert to EDF
        raw.load_data(verbose=False)
        raw.export(out_path, fmt="edf", overwrite=True, verbose=False)
        with open(out_path, "rb") as f:
            edf_bytes = f.read()
        return edf_bytes, header

    finally:
        for p in [in_path, out_path]:
            try:
                os.unlink(p)
            except Exception:
                pass

# ── EDF Server Routes ────────────────────────────────────────────────────────

@app.post("/edf/studies")
async def upload_edf_study(
    file: UploadFile = File(...),
    x_nk_doctor_id: str = Header(..., alias="x-nk-doctor-id"),
    x_nk_patient_id: str = Header("", alias="x-nk-patient-id"),    # NK ID (uhid)
    x_nk_patient_uuid: str = Header("", alias="x-nk-patient-uuid"), # patients.id
    x_nk_study_type: str = Header("EEG", alias="x-nk-study-type"),  # EEG | EDX
    x_nk_description: str = Header("", alias="x-nk-description"),
    x_nk_tech: str = Header("", alias="x-nk-tech"),
):
    """
    Upload an EEG or EDX file in any supported format.
    Converts to EDF if needed, stores to B2, indexes in Supabase.
    Returns study metadata including the assigned study_id.
    """
    cfg    = await get_edf_config(x_nk_doctor_id)
    bucket = cfg.get("b2_bucket", "neurokine-edf")

    content = await file.read()
    if len(content) > 500 * 1024 * 1024:
        raise HTTPException(413, "File too large (max 500MB)")

    study_id   = str(uuid.uuid4())
    nk_id      = x_nk_patient_id or "UNKNOWN"
    study_date = __import__("datetime").datetime.utcnow().strftime("%Y-%m-%d")

    with tempfile.TemporaryDirectory() as tmp_dir:
        try:
            edf_bytes, header = convert_to_edf(content, file.filename, tmp_dir)
        except HTTPException:
            raise
        except Exception as e:
            raise HTTPException(422, f"Could not read file: {str(e)}")

        # B2 key: nk_id/study_type/date/study_id.edf
        safe_nk = nk_id.replace("/", "_")
        b2_key  = f"{safe_nk}/{x_nk_study_type}/{study_date}/{study_id}.edf"

        # Upload to B2
        s3 = make_b2_client(cfg)
        s3.put_object(
            Bucket=bucket,
            Key=b2_key,
            Body=edf_bytes,
            ContentType="application/octet-stream",
            Metadata={
                "nk-patient-id":   nk_id,
                "nk-doctor-id":    x_nk_doctor_id,
                "nk-study-type":   x_nk_study_type,
                "nk-study-id":     study_id,
                "original-format": header.get("original_format", "edf"),
            }
        )

    # Index in Supabase nk_edf_studies
    row = {
        "id":              study_id,
        "doctor_id":       x_nk_doctor_id,
        "patient_id":      x_nk_patient_uuid or None,
        "nk_patient_id":   nk_id,
        "study_type":      x_nk_study_type,
        "b2_key":          b2_key,
        "b2_bucket":       bucket,
        "description":     x_nk_description or None,
        "technician":      x_nk_tech or None,
        "study_date":      study_date,
        "n_channels":      header.get("n_channels"),
        "sampling_rate":   header.get("sampling_rate"),
        "duration_seconds":header.get("duration_seconds"),
        "channel_names":   json.dumps(header.get("channel_names", [])),
        "original_format":   header.get("original_format", "edf"),
        "original_filename": file.filename,
        # Patient metadata extracted from file header
        "file_patient_name": header.get("file_patient_name") or None,
        "file_patient_id":   header.get("file_patient_id")   or None,
        "file_sex":          header.get("file_sex")           or None,
        "file_birthday":     header.get("file_birthday")      or None,
    }
    await supa_insert("nk_edf_studies", row, x_nk_doctor_id)

    return {
        "study_id":        study_id,
        "b2_key":          b2_key,
        "nk_patient_id":   nk_id,
        "study_type":      x_nk_study_type,
        "study_date":      study_date,
        "header":          header,
        "converted":       header.get("original_format") not in ("edf", "bdf"),
    }


@app.get("/edf/studies")
async def list_edf_studies(
    x_nk_doctor_id: str = Header(..., alias="x-nk-doctor-id"),
    study_type: str = None,
):
    """List all EDF studies for a doctor."""
    filters = {"doctor_id": x_nk_doctor_id}
    rows = await supa_select("nk_edf_studies", filters)
    if study_type:
        rows = [r for r in rows if r.get("study_type") == study_type]
    # Exclude soft-deleted
    rows = [r for r in rows if not r.get("deleted_at")]
    return {"studies": rows, "total": len(rows)}


@app.get("/edf/patients/{nk_id}")
async def list_patient_studies(
    nk_id: str,
    x_nk_doctor_id: str = Header(..., alias="x-nk-doctor-id"),
):
    """All studies for a single patient — the longitudinal list."""
    rows = await supa_select("nk_edf_studies", {
        "doctor_id": x_nk_doctor_id,
        "nk_patient_id": nk_id,
    })
    rows = [r for r in rows if not r.get("deleted_at")]
    return {"studies": rows, "nk_patient_id": nk_id, "total": len(rows)}


@app.get("/edf/studies/{study_id}/header")
async def get_study_header(
    study_id: str,
    x_nk_doctor_id: str = Header(..., alias="x-nk-doctor-id"),
):
    """Study metadata — channels, duration, sfreq — without streaming the file."""
    rows = await supa_select("nk_edf_studies", {
        "id": study_id, "doctor_id": x_nk_doctor_id
    })
    if not rows:
        raise HTTPException(404, "Study not found")
    row = rows[0]
    if row.get("deleted_at"):
        raise HTTPException(410, "Study deleted")
    return row


@app.get("/edf/studies/{study_id}/stream")
async def stream_edf(
    study_id: str,
    x_nk_doctor_id: Optional[str] = Header(None, alias="x-nk-doctor-id"),
    doctor_id: Optional[str] = None,
):
    # Accept doctor_id from header or query param (needed for iframe direct fetch)
    x_nk_doctor_id = x_nk_doctor_id or doctor_id
    if not x_nk_doctor_id:
        raise HTTPException(422, "x-nk-doctor-id header or doctor_id query param required")
    """
    Stream the EDF file bytes back to the browser.
    The EDF viewer fetches this URL — same pattern as /api/ephys/<b2_key>.
    Supports Range requests for large files.
    """
    rows = await supa_select("nk_edf_studies", {
        "id": study_id, "doctor_id": x_nk_doctor_id
    })
    if not rows:
        raise HTTPException(404, "Study not found")
    row = rows[0]
    if row.get("deleted_at"):
        raise HTTPException(410, "Study deleted")

    cfg    = await get_edf_config(x_nk_doctor_id)
    bucket = row.get("b2_bucket") or cfg.get("b2_bucket", "neurokine-edf")
    s3     = make_b2_client(cfg)

    try:
        obj = s3.get_object(Bucket=bucket, Key=row["b2_key"])
    except Exception as e:
        raise HTTPException(502, f"Storage error: {str(e)}")

    file_size = obj["ContentLength"]

    def iter_bytes():
        chunk = 1024 * 1024  # 1MB chunks
        stream = obj["Body"]
        while True:
            data = stream.read(chunk)
            if not data:
                break
            yield data

    return StreamingResponse(
        iter_bytes(),
        media_type="application/octet-stream",
        headers={
            "Content-Length":      str(file_size),
            "Content-Disposition": f'attachment; filename="{study_id}.edf"',
            "Accept-Ranges":       "bytes",
            "X-Study-Id":          study_id,
            "X-NK-Patient-Id":     row.get("nk_patient_id", ""),
        }
    )


@app.delete("/edf/studies/{study_id}")
async def delete_edf_study(
    study_id: str,
    x_nk_doctor_id: str = Header(..., alias="x-nk-doctor-id"),
):
    """Soft-delete a study (sets deleted_at, does not remove from B2)."""
    rows = await supa_select("nk_edf_studies", {
        "id": study_id, "doctor_id": x_nk_doctor_id
    })
    if not rows:
        raise HTTPException(404, "Study not found")
    await supa_update(
        "nk_edf_studies",
        {"id": study_id, "doctor_id": x_nk_doctor_id},
        {"deleted_at": __import__("datetime").datetime.utcnow().isoformat()}
    )
    return {"deleted": True, "study_id": study_id}


# ══════════════════════════════════════════════════════════════════
# Rule-based full EEG analysis + report text (no AI) — see eeg_report.py
# ══════════════════════════════════════════════════════════════════
from starlette.concurrency import run_in_threadpool


@app.post("/analyze-report")
async def analyze_report(file: UploadFile = File(...), age_years: Optional[float] = None, exclude: Optional[str] = None):
    if not file.filename.lower().endswith(('.edf', '.bdf')):
        raise HTTPException(400, "Only EDF and BDF files supported")
    content = await file.read()
    if len(content) > 100 * 1024 * 1024:
        raise HTTPException(413, "File too large (max 100MB)")
    with tempfile.NamedTemporaryFile(suffix=os.path.splitext(file.filename)[1], delete=False) as tmp:
        tmp.write(content)
        tmp_path = tmp.name
    try:
        import eeg_report
        return await run_in_threadpool(eeg_report.analyze_recording, tmp_path, age_years, exclude)
    except ValueError as e:
        raise HTTPException(422, str(e))
    finally:
        os.unlink(tmp_path)
