#!/usr/bin/env python3
"""Sequential NetGPI 1.1 SHORT jobs, validated local recovery and resume."""
import argparse
import csv
import fcntl
import hashlib
import os
import re
import time
from pathlib import Path
from urllib.parse import urljoin, urlparse

NETGPI_URL = "https://services.healthtech.dtu.dk/services/NetGPI-1.1/"
MAX_WAIT_SECONDS = int(os.environ.get("NETGPI_MAX_WAIT_SECONDS", "0"))
WAIT_INTERVAL = 10
VALID = set("ACDEFGHIKLMNPQRSTVWYX")
# NetGPI 1.1 published submission limits.
MAX_SEQUENCES = 5000
MAX_LENGTH = 10000

def read_input(path):
    from Bio import SeqIO
    records = SeqIO.to_dict(SeqIO.parse(path, "fasta"))
    if not records or len(records) > MAX_SEQUENCES:
        raise ValueError(f"Empty or over-limit input: {path}")
    for r in records.values():
        if not r.seq or len(r.seq) > MAX_LENGTH or set(str(r.seq).upper()) - VALID:
            raise ValueError(f"Invalid sequence: {path} {r.id}")
    return records

def parse_netgpi_summary(path):
    """Use the actual SHORT output columns: ID, length, class, omega, likelihood, AA."""
    gpi, non_gpi, lengths = set(), set(), {}
    with open(path, encoding="utf-8") as handle:
        for n, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) >= 3 and fields[2].strip() in {"Not GPI-Anchored", "GPI-Anchored"}:
                pid = fields[0].split()[0]
                length = int(fields[1].strip())
                classification = fields[2].strip()
            else:
                match = re.match(r"^(\S+)\s+(\d+)\s+(Not GPI-Anchored|GPI-Anchored)(?:\s|$)", line)
                if not match:
                    raise ValueError(f"Invalid NetGPI summary row {n}: {line[:100]}")
                pid, length, classification = match.groups()
                length = int(length)
            if pid in lengths:
                raise ValueError(f"Duplicate NetGPI prediction: {pid}")
            lengths[pid] = length
            # Negative must be evaluated before positive; exact labels are safest.
            (non_gpi if classification == "Not GPI-Anchored" else gpi).add(pid)
    if not lengths:
        raise ValueError("No recognizable NetGPI predictions")
    return gpi, non_gpi, lengths

def validate_predictions(records, gpi, non_gpi, lengths):
    ids = set(records)
    if gpi & non_gpi or (gpi | non_gpi) != ids:
        raise ValueError(f"Prediction ID mismatch: missing={len(ids-(gpi|non_gpi))}, extra={len((gpi|non_gpi)-ids)}")
    for pid, record in records.items():
        if lengths[pid] != len(record.seq):
            raise ValueError(f"NetGPI sequence length mismatch: {pid}")
    return True

def write_selected_fasta(records, selected, path):
    from Bio import SeqIO
    temp = path.with_name(path.name + ".tmp")
    SeqIO.write([r for pid, r in records.items() if pid in selected], temp, "fasta")
    result = SeqIO.to_dict(SeqIO.parse(temp, "fasta"))
    if set(result) != selected or any(str(result[pid].seq) != str(records[pid].seq) for pid in result):
        raise ValueError(f"FASTA validation failed: {path}")
    temp.replace(path)
    return len(result)

def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def paths(input_fasta):
    folder = input_fasta.parent
    genome = folder.name
    return {
        "summary": folder / f"{genome}_NetGPI_prediction_summary.txt",
        "gpi": folder / f"{genome}_GPI.faa",
        "non_gpi": folder / f"{genome}_nonGPI.faa",
        "pending": folder / "NetGPI_download_pending.txt",
        "url": folder / "NetGPI_job_url.txt",
        "digest": folder / "NetGPI_input.sha256",
    }

def validate_file(path, records):
    gpi, non_gpi, lengths = parse_netgpi_summary(path)
    validate_predictions(records, gpi, non_gpi, lengths)
    return gpi, non_gpi

def verify_digest(input_fasta, p):
    digest = fingerprint(input_fasta)
    if p["digest"].exists() and p["digest"].read_text().strip() != digest:
        raise ValueError("Input FASTA changed since job submission; archive old results and job metadata before resubmitting")
    return digest

def publish(input_fasta, records, p, source):
    gpi, non_gpi = validate_file(source, records)
    digest = verify_digest(input_fasta, p)
    if not p["digest"].exists() and source == p["summary"]:
        print("Legacy summary without input hash: accepted by matching IDs and lengths; ensure original FASTA is unchanged.")
    if source != p["summary"]:
        if p["summary"].exists():
            backup = p["summary"].with_name(p["summary"].stem + "_backup_" + str(time.time_ns()) + ".txt")
            p["summary"].replace(backup)
        source.replace(p["summary"])
    a = write_selected_fasta(records, gpi, p["gpi"])
    b = write_selected_fasta(records, non_gpi, p["non_gpi"])
    if a+b != len(records):
        raise ValueError("GPI and non-GPI count mismatch")
    p["digest"].write_text(digest + "\n")
    return a, b

def write_summary(input_files, output):
    rows = []
    for f in input_files:
        r = read_input(f)
        p = paths(f)
        try:
            verify_digest(f, p)
            gpi, non_gpi = validate_file(p["summary"], r)
            # Count only when the two FASTA outputs also match the predictions.
            from Bio import SeqIO
            for name, ids in (("gpi", gpi), ("non_gpi", non_gpi)):
                selected = SeqIO.to_dict(SeqIO.parse(p[name], "fasta"))
                if set(selected) != ids or any(str(selected[pid].seq) != str(r[pid].seq) for pid in selected):
                    raise ValueError("FASTA output mismatch")
            rows.append([f.parent.name, len(r), len(gpi), len(non_gpi)])
        except Exception:
            rows.append([f.parent.name, len(r), "Pending", "Pending"])
    completed = [row for row in rows if isinstance(row[2], int)]
    tmp = output.with_suffix(".tsv.tmp")
    with tmp.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Genome", "Secretome", "GPI", "NonGPI"])
        writer.writerows(rows)
        writer.writerow(["TOTAL" if len(completed)==len(rows) else "TOTAL_COMPLETED"] +
                        [sum(row[i] for row in completed) for i in (1,2,3)])
    tmp.replace(output)
    print(f"Updated summary: {output} | Validated: {len(completed)}/{len(rows)}")

def official_url(url):
    parsed = urlparse(url)
    if parsed.scheme != "https" or parsed.hostname != "services.healthtech.dtu.dk":
        raise ValueError(f"Unexpected NetGPI URL: {url}")
    return url

def summary_link(page):
    return page.get_by_role("link", name="Prediction summary", exact=True).first

def download_summary(page, path):
    """Observed server link is plain text; HTTP GET, not expect_download()."""
    link = summary_link(page)
    link.wait_for(state="visible", timeout=60000)
    href = link.get_attribute("href")
    if not href:
        raise RuntimeError("Prediction summary HREF missing")
    url = official_url(urljoin(page.url, href))
    print("Download URL:", url)
    response = page.context.request.get(url, timeout=120000)
    print("HTTP status:", response.status)
    if not response.ok or not response.body().startswith(b"# NetGPI"):
        raise RuntimeError("Download did not return a NetGPI summary")
    path.write_bytes(response.body())
    print("Saved summary:", path)

def wait_for_result(page, p):
    start = time.monotonic()
    while MAX_WAIT_SECONDS == 0 or time.monotonic() - start < MAX_WAIT_SECONDS:
        # Save job URL while pending so an interrupted batch can revisit it.
        if "jobid=" in page.url:
            p["url"].write_text(official_url(page.url) + "\n")
        if summary_link(page).count() and summary_link(page).is_visible():
            download_summary(page, p["pending"])
            return
        print(f"Waiting: {int(time.monotonic()-start)} sec")
        page.wait_for_timeout(WAIT_INTERVAL * 1000)
    raise RuntimeError("NetGPI timed out; inspect saved job URL before any resubmission")

def submit_or_resume(page, input_fasta, p):
    if p["url"].exists():
        url = p["url"].read_text().strip()
        if "jobid=" not in url:
            raise RuntimeError("Saved URL is not a job URL; inspect manually")
        print("Revisiting saved NetGPI job (no new submission)")
        page.goto(official_url(url), wait_until="domcontentloaded", timeout=120000)
    else:
        p["digest"].write_text(fingerprint(input_fasta) + "\n")
        page.goto(NETGPI_URL, wait_until="domcontentloaded", timeout=120000)
        page.locator('input[type="file"]').first.set_input_files(str(input_fasta))
        short_radio = page.locator('input[type="radio"][name="format"][value="short"]')
        short_radio.check()
        if not short_radio.is_checked():
            raise RuntimeError("SHORT output not selected")
        long_radio = page.locator('input[type="radio"][name="format"][value="long"]')
        if long_radio.count() and long_radio.is_checked():
            raise RuntimeError("LONG output selected")
        print("Submitting one NetGPI SHORT job:", input_fasta)
        page.locator('input[type="submit"]').first.click(timeout=120000, no_wait_after=True)
    wait_for_result(page, p)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path("/mnt/d/Bipolaris_genomes/NetGPI analysis"))
    parser.add_argument("--local-only", action="store_true", help="Recover and validate local summaries; never launch a browser or submit jobs")
    parser.add_argument("--headless", action="store_true")
    parser.add_argument("--max-files", type=int, default=int(os.environ.get("MAX_FILES", "0")))
    args = parser.parse_args()
    if args.max_files < 0:
        raise SystemExit("MAX_FILES must be non-negative")
    input_files = sorted(args.base.glob("*/NetGPI_input.faa"))
    if len(input_files) != 29 or sum(len(read_input(f)) for f in input_files) != 27769:
        raise SystemExit("Expected 29 inputs containing 27,769 protein entries; audit preparation")
    summary = args.base / "NetGPI_final_summary.tsv"
    with (args.base / ".netgpi_batch.lock").open("a") as lock, (Path.home() / ".bipolaris_netgpi.lock").open("a") as legacy_lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(legacy_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit("ERROR: Another NetGPI batch is running")
        playwright = browser = page = None
        completed = new = recovered = failed = attempted = 0
        try:
            for index, input_fasta in enumerate(input_files, 1):
                genome = input_fasta.parent.name
                p = paths(input_fasta)
                print(f"GENOME {index}/29 | {genome}")
                records = read_input(input_fasta)
                try:
                    verify_digest(input_fasta, p)
                    if p["summary"].is_file():
                        a,b = publish(input_fasta, records, p, p["summary"])
                        completed += 1
                        print(f"ALREADY COMPLETED: {genome} | Secretome={len(records)} GPI={a} NonGPI={b}")
                    elif p["pending"].is_file():
                        a,b = publish(input_fasta, records, p, p["pending"])
                        recovered += 1
                        print(f"RECOVERED: {genome} | Secretome={len(records)} GPI={a} NonGPI={b}")
                    elif args.local_only:
                        print("PENDING (no local summary)")
                        continue
                    else:
                        if args.max_files and attempted >= args.max_files:
                            print("MAX_FILES limit reached")
                            break
                        if page is None:
                            from playwright.sync_api import sync_playwright
                            playwright = sync_playwright().start()
                            browser = playwright.chromium.launch(headless=args.headless)
                            page = browser.new_context(accept_downloads=True).new_page()
                        attempted += 1
                        submit_or_resume(page, input_fasta, p)
                        a,b = publish(input_fasta, records, p, p["pending"])
                        new += 1
                        print(f"COMPLETED: {genome} | Secretome={len(records)} GPI={a} NonGPI={b}")
                        page.wait_for_timeout(10000)
                    write_summary(input_files, summary)
                except Exception as exc:
                    print(f"FAILED: {genome} | {exc}")
                    print("Stopping; existing results preserved. For invalid/expired results, investigate and archive the affected files before retrying.")
                    failed += 1
                    break
        finally:
            if browser is not None:
                browser.close()
            if playwright is not None:
                playwright.stop()
            write_summary(input_files, summary)
        print(f"FINAL SUMMARY | already complete={completed} recovered={recovered} new={new} failed={failed} attempted={attempted}")
        if failed:
            raise SystemExit(1)

if __name__ == "__main__":
    main()
