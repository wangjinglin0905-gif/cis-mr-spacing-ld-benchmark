from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import hashlib
from common import *

def sample():
    probes = []
    for chrom in range(1,23):
        symbols = {}
        for line in (BRAIN / f"BrainMeta_cis_eQTL_chr{chrom}.epi").read_text().splitlines():
            c, probe, _, bp, gene, _ = line.split()
            if gene in {"NA","-","."}:
                continue
            record = dict(chr=c, probe=probe, gene=gene, center=int(bp))
            if gene not in symbols or probe < symbols[gene]["probe"]:
                symbols[gene] = record
        eligible = [r for g,r in symbols.items() if g not in PANEL]
        def priority(row):
            return hashlib.sha256(("YHZT-MRM-v04|" + row["probe"]).encode()).digest(), row["probe"]
        for r in sorted(eligible,key=priority)[:16]:
            probes.append(dict(**r, cohort="new"))
        for g,r in symbols.items():
            if g in PANEL:
                probes.append(dict(**r, cohort="case"))
    write_tsv(RESULT/"probes.tsv",probes)
    return probes

def extract(chrom, probes):
    prefix = WORK / f"chr{chrom}"
    include = prefix.with_suffix(".probes")
    include.write_text("\n".join(r["probe"] for r in probes if r["chr"] == str(chrom))+"\n")
    run([SMR, "--beqtl-summary", BRAIN / f"BrainMeta_cis_eQTL_chr{chrom}", "--extract-probe", include,
         "--query", "5e-8", "--out", prefix], prefix.with_suffix(".stdout"))
    if not prefix.with_suffix(".txt").is_file():
        raise ValueError(f"No SMR output for chromosome {chrom}")

def extract_gwas(job):
    endpoint, filename, variants = job
    records = []
    with gzip.open(DATA/filename, "rb") as f:
        header = f.readline().decode().strip().split("\t")
        assert header[:5] == ["#chrom","pos","ref","alt","rsids"]
        for line in f:
            ids = line.split(b"\t",5)[4]
            selected = [rs for rs in ids.split(b";") if rs in variants] if b";" in ids else ([ids] if ids in variants else [])
            if selected:
                v = line.decode().rstrip().split("\t")
                for rs in selected:
                    records.append(dict(rsid=rs.decode(),chr=v[0],bp38=v[1],ref=v[2],alt=v[3],
                                        beta=v[8],se=v[9],af_alt=v[10]))
    write_tsv(WORK/f"{endpoint}.tsv",records)
    return endpoint,len(records)

if __name__ == "__main__":
    import sys
    probes=sample()
    if sys.argv[1]=="sample":
        dump(WORK/"lock.json",dict(utc=datetime.now(timezone.utc).isoformat(), plan=sha(VERSION/"01_analysis_plan.md"),probes=sha(RESULT/"probes.tsv")))
    elif sys.argv[1]=="exposure":
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(lambda c:extract(c,probes),range(1,23)))
    elif sys.argv[1]=="outcomes":
        variants={r["SNP"].encode() for chrom in range(1,23) for r in read_tsv(WORK/f"chr{chrom}.txt") if r["SNP"].startswith("rs")}
        # Source files can be scanned independently. Threads bound memory usage.
        with ThreadPoolExecutor(max_workers=4) as pool:
            print(list(pool.map(extract_gwas,[(k,v,variants) for k,v in ENDPOINTS.items()])),flush=True)
