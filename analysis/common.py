from pathlib import Path
import csv
import hashlib
import json
import os
import subprocess

VERSION = Path(__file__).resolve().parents[1]
RESULT = VERSION / "supplement"
WORK = Path(os.getenv("MRM_WORK", "work/mrm04")).resolve()
DATA = Path(os.getenv("MRM_DATA", "data"))
BRAIN = DATA / "BrainMeta_cis_eqtl_summary"
REFROOT = Path(os.getenv("MRM_TOOLROOT", "tools"))
REF = Path(os.getenv("MRM_REF", str(REFROOT / "ref/1000G_EUR")))
PLINK = Path(os.getenv("MRM_PLINK", str(REFROOT / "tools/plink19/plink.exe")))
SMR = Path(os.getenv("MRM_SMR", str(DATA / "smr_bin/smr-1.3.1-win-x86_64/smr-1.3.1-win.exe")))
PANEL = set("DRD1 DRD2 DRD3 DRD5 HTR1A HTR2A HTR2B HTR2C HTR7 ACHE BCHE MAOA NFKB1 CASP1 ALOX15 HIF1A CYP2D6 PTGS2 OPRM1 ESR1".split())
ENDPOINTS = {"migraine": "g6_migraine.gz", "depression": "f5_depressio.gz", "gonarthrosis": "koa.gz", "rheumatoid_arthritis": "ra.gz"}
WORK.mkdir(exist_ok=True, parents=True)
RESULT.mkdir(exist_ok=True, parents=True)

def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def write_tsv(path, records, fields=None):
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)

def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def run(command, log):
    p = subprocess.run([str(x) for x in command], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    Path(log).write_bytes(p.stdout)
    if p.returncode:
        raise RuntimeError(p.stdout.decode(errors="replace")[-2400:])

def dump(path, data):
    Path(path).write_text(json.dumps(data,indent=2,ensure_ascii=False), encoding="utf-8")
