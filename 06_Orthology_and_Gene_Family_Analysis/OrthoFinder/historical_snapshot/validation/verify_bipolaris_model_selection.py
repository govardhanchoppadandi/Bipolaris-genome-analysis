#!/usr/bin/env python3
"""Read-only independent evidence audit of the recorded Bipolaris MOOSE/ML run.

Run on the original computer with Python 3.9+ (no third-party modules needed).
The optional report is a new JSON file; analysis files are never modified.
This checks integrity and reported rankings, not biological model adequacy.
"""
import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path("/mnt/d/Bipolaris_genomes/ORTHOFINDER")
EXPECTED = {
    "06_raxml/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa":
        "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd",
    "06_raxml/07_Model_Comparison/00_input/Bipolaris28_Model_Test.nwk":
        "d6381bc6a44f2580e1996f3f041972ff0374145f1d0ee372549c23bbcc8dd60c",
    "06_raxml/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.bestModel":
        "7efb07d6c127fc38861db24b24831409e504a7fd82e57999a8ca5fa2e3805b6e",
    "06_raxml/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.json":
        "d8f367f80d6d8bacf5b5f08e73c911436b9efe371ecfe68c518f161df349e87e",
    "06_raxml/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.rba":
        "a1b611eaf89111c281b77e32531116b3d7193cc9b9e4c634a6307361623e61c3",
    "06_raxml/09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run04.raxml.bestTree":
        "d4ed937ebb0a503b0e0da542a97e39eb07e77a378047c0647cee0659a90c0fba",
    "06_raxml/09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run04.raxml.bestModel":
        "44c54eeeab079e0fbb8574e664bcec6f6a6ab0388f63945ea1f84243a412bcc1",
    "06_raxml/10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk":
        "d4ed937ebb0a503b0e0da542a97e39eb07e77a378047c0647cee0659a90c0fba",
    "06_raxml/10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.model":
        "44c54eeeab079e0fbb8574e664bcec6f6a6ab0388f63945ea1f84243a412bcc1",
}
CANDIDATES = {
    "LG+FC+R2": (-10227833.720427, 20456756.084046),
    "LG+FC+R3": (-10222539.604323, 20446197.274627),
    "LG+FC+R4": (-10220925.222373, 20442997.933516),
    "LG+FC+I+R2": (-10222543.122934, 20446189.600453),
    "LG+FC+I+R3": (-10220511.991559, 20442156.760494),
    "LG+FC+I+R4": (-10220512.023877, 20442186.247918),
    "LG+FC": (-10393161.116318, 20787381.453038),
    "LG+FC+I": (-10253242.003919, 20507557.939635),
    "LG+FC+G4": (-10262841.872257, 20526757.676310),
    "LG+FC+I+G4": (-10239757.001623, 20480602.646438),
    "LG+I+R3": (-10265326.095186, 20531505.451252),
    "WAG+FC+I+R3": (-10178595.638349, 20358324.054072),
    "WAG+I+R3": (-10212066.232369, 20424985.725619),
    "JTT+FC+I+R3": (-10198978.097004, 20399088.971382),
    "JTT+I+R3": (-10216477.566286, 20433808.393453),
}
EXPECTED_LL = {1: -10178540.268613, 2: -10178836.970232,
               3: -10179088.547233, 4: -10178480.327950}
EVAL = re.compile(r"Evaluated model\s*\(\s*(\d+)\s*/\s*(\d+)\s*\)\s+(\S+)\s+LogLH\s*=\s*(-?\d+(?:\.\d+)?)\s+BIC\s*=\s*(-?\d+(?:\.\d+)?)")
PARTITION = re.compile(r"Partition #0:\s*(\S+)\s*\(LogLH\s*=\s*(-?\d+(?:\.\d+)?)\s+BIC\s*=\s*(-?\d+(?:\.\d+)?)\)")
def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def fasta(path):
    records = {}
    current = None
    seq = bytearray()
    with path.open("rb") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if current is not None:
                    records[current] = bytes(seq).upper()
                header = line[1:].split()
                if not header:
                    raise ValueError(f"Empty FASTA header: {path}")
                current = header[0].decode("utf-8")
                if current in records:
                    raise ValueError(f"Duplicate FASTA label: {current}")
                seq = bytearray()
            else:
                if current is None:
                    raise ValueError(f"Sequence before FASTA header: {path}")
                seq.extend(b"".join(line.split()))
        if current is not None:
            records[current] = bytes(seq).upper()
    if not records:
        raise ValueError(f"No FASTA records: {path}")
    return records

def same(a, b):
    return math.isclose(a, b, abs_tol=0.00001, rel_tol=0)

def model_rank(text):
    rows = []
    for m in EVAL.finditer(text):
        i, total, model, ll, bic = m.groups()
        rows.append({"evaluation": int(i), "remaining_denominator": int(total),
                     "model": model, "log_likelihood": float(ll), "BIC": float(bic)})
    rows.sort(key=lambda r: r["BIC"])
    if rows:
        for row in rows:
            row["delta_BIC"] = round(row["BIC"] - rows[0]["BIC"], 6)
    return rows

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=ROOT, help="ORTHOFINDER analysis root")
    ap.add_argument("--report", type=Path, help="optional new JSON report (must not already exist)")
    args = ap.parse_args()
    work = args.base / "Bipolaris29_PHYLOGENOMICS"
    if not work.is_dir():
        ap.error(f"Not found: {work}. Supply --base with the actual project directory.")
    if args.report and args.report.exists():
        ap.error("Report already exists; choose a new filename.")
    results = {"scope": "Recorded model-selection and adaptive-ML evidence only",
               "checks": [], "candidate_ranking": [], "adaptive_ML_ranking": []}

    def check(name, ok, detail=""):
        status = "PASS" if ok else "FAIL"
        results["checks"].append({"check": name, "status": status, "detail": str(detail)})
        print(f"{status}: {name} | {detail}")

    def read(path):
        return path.read_text(encoding="utf-8", errors="strict")

    for rel, expected in EXPECTED.items():
        path = work / rel
        try:
            actual = sha256(path)
            check("SHA256 " + rel, actual == expected, actual)
        except OSError as e:
            check("SHA256 " + rel, False, str(e))

    try:
        original = fasta(work / "04_concatenated_alignment/Full_Dataset/Bipolaris29_Full_Dataset.fa")
        model = fasta(work / "06_raxml/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa")
        check("Full supermatrix taxa and equal sequence length",
              len(original) == 29 and {len(s) for s in original.values()} == {2449502},
              f"{len(original)} labels; lengths {sorted({len(s) for s in original.values()})}")
        check("Model supermatrix taxa and equal sequence length",
              len(model) == 28 and {len(s) for s in model.values()} == {2449500},
              f"{len(model)} labels; lengths {sorted({len(s) for s in model.values()})}")
        a, b = "Bipsor_ND90Pr", "Bipsor_ND90Pr.ref"
        check("Identical ND90Pr concatenated rows", a in original and b in original
              and original[a] == original[b], "Only the analyzed supermatrix is being compared.")
        check("Model-test labels match original minus duplicate reference",
              set(model) == set(original) - {b} and a in model)
        del original, model
    except (OSError, ValueError) as e:
        check("FASTA checks", False, e)

    moose = work / "06_raxml/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE"
    try:
        log = read(Path(str(moose) + ".raxml.log"))
        rows = model_rank(log)
        results["candidate_ranking"] = rows
        check("15 distinct evaluated candidates",
              len(rows) == 15 and len({r["model"] for r in rows}) == 15,
              f"{len(rows)} rows")
        check("Initially advertised candidate count 60",
              any(r["evaluation"] == 1 and r["remaining_denominator"] == 60 for r in rows))
        exact = (set(r["model"] for r in rows) == set(CANDIDATES)
                 and all(same(r["log_likelihood"], CANDIDATES[r["model"]][0])
                         and same(r["BIC"], CANDIDATES[r["model"]][1]) for r in rows))
        check("All candidate likelihoods/BIC match recorded values", exact)
        selected = read(Path(str(moose) + ".raxml.moose.bestModel")).split(",", 1)[0].strip()
        best = PARTITION.findall(log)
        check("Best model matches printed partition result and BIC minimum",
              bool(rows and best) and selected == "WAG+FC+I+R3"
              and rows[0]["model"] == selected and best[-1][0] == selected
              and same(float(best[-1][1]), rows[0]["log_likelihood"])
              and same(float(best[-1][2]), rows[0]["BIC"]), selected)
        with Path(str(moose) + ".raxml.moose.json").open(encoding="utf-8") as f:
            json.load(f)
        check("MOOSE JSON parses", True, "Syntax check, not full schema validation.")
        print("\nMOOSE BIC ranking:")
        for row in rows:
            print(f"{row['model']:<18} {row['log_likelihood']:>18.6f} {row['BIC']:>18.6f} delta={row['delta_BIC']:.6f}")
    except (OSError, ValueError) as e:
        check("MOOSE log/model/JSON audit", False, e)

    for i in range(1, 5):
        p = work / f"06_raxml/09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run{i:02d}.raxml.log"
        try:
            t = read(p)
            ll = re.findall(r"Final LogLikelihood:\s*(-?\d+(?:\.\d+)?)", t)
            bic = re.findall(r"BIC score:\s*(-?\d+(?:\.\d+)?)", t)
            if not ll or not bic:
                raise ValueError("Missing final likelihood or BIC")
            row = {"run": f"{i:02d}", "log_likelihood": float(ll[-1]), "BIC": float(bic[-1])}
            results["adaptive_ML_ranking"].append(row)
            check(f"Adaptive ML Run{i:02d} final likelihood",
                  same(row["log_likelihood"], EXPECTED_LL[i]), row["log_likelihood"])
        except (OSError, ValueError) as e:
            check(f"Adaptive ML Run{i:02d}", False, e)
    ranked = results["adaptive_ML_ranking"]
    ranked.sort(key=lambda r: r["log_likelihood"], reverse=True)
    check("Adaptive ML reference selection",
          len(ranked) == 4 and ranked[0]["run"] == "04",
          ranked[0] if ranked else "No results")
    failures = [c for c in results["checks"] if c["status"] == "FAIL"]
    results["outcome"] = "PASS" if not failures else "REVIEW_REQUIRED"
    print(f"Evidence audit: {results['outcome']} ({len(failures)} failed checks)")
    print("A PASS does not establish convergence, model adequacy, root placement, or biological validity.")
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        with args.report.open("x", encoding="utf-8") as f:
            json.dump(results, f, indent=2)
            f.write("\n")
        print(f"Report written: {args.report}")
    return int(bool(failures))

if __name__ == "__main__":
    sys.exit(main())
