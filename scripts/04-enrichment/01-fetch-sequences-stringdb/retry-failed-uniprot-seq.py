# ~~~~~ RETRY THE ACCESSIONS THAT FAILED IN fetch-uniprot-prot-seq.py ~~~~~ #
# fetch-uniprot-prot-seq.py gives up on an accession when (1) UniProt does not
# return a FASTA for it after 3 attempts and (2) the fallback to UniParc fails
# as well (mostly "Max polling attempts reached": the ID mapping job of ONE
# accession did not finish in about 60 seconds).
#
# This script does not touch that script. It:
#   1. Reads the failed accessions from the logs of that script
#      (<output>/<group>/logs/log_<file>.log, lines "FAILED TO FETCH <acc> ...")
#      and keeps those that are in the txt file of the group and are not yet
#      in its FASTA file.
#   2. Maps all of them in ONE UniProt ID mapping job (accessions merged into a
#      current entry first, UniProtKB -> UniProtKB; then the rest to UniParc) and
#      waits for the job as long as needed (--max-wait-min). The results are read
#      as documented (idmapping/details -> redirectURL -> results, JSON) and the
#      ids UniProt reports as failedIds are printed.
#      The ids still unresolved are searched in UniParc by cross-reference
#      (query "dbid:<accession>"): UniParc keeps accessions that no longer exist in
#      UniProtKB as cross-references of the entry that has their sequence, and
#      the ID mapping from UniProtKB_AC-ID does not find them. If an accession is
#      in several UniParc entries (sequence versions) the one seen last is used and
#      the number of candidates is saved in the status table.
#   3. Downloads the sequences and appends them to the FASTA file of every
#      group that failed for that accession (the FASTA files are not rewritten,
#      sequences already in a file are never added twice).
#   4. Writes retry-failed-ids-status.csv next to the FASTA folders with what
#      happened to each failed accession (the old accession -> new id table).
#
# It can be run again: ids already resolved are taken from the status table and
# the local cache (retry-cache/), so only the unresolved ones go back to UniProt.
#
# Usage:
#   python retry-failed-uniprot-seq.py --dry-run     list the failed ids only
#   python retry-failed-uniprot-seq.py               retry and append
#   python retry-failed-uniprot-seq.py --max-wait-min 60

import argparse
import csv
import platform
import re
import sys
import time
from pathlib import Path

import requests

API = "https://rest.uniprot.org"
HEADERS = {"User-Agent": "miRNA-fetcher/1.0 (Python Script)"}
FAILED_RE = re.compile(r"FAILED TO FETCH (\S+) AFTER ALL ATTEMPTS")
UPI_RE = re.compile(r"^UPI[0-9A-F]{10}$")


# Same detection of the computer as in fetch-uniprot-prot-seq.py
def choose_base_dir():
    os_name = platform.system()
    print(f"OS detected: {os_name}")
    if os_name == "Darwin":
        return (
            Path.home()
            / "Documents"
            / "01-livs"
            / "14-programming"
            / "git"
            / "miRNAs-mosquitoes"
        )
    elif os_name == "Linux":
        return Path.home() / "livisu" / "git" / "miRNAs-mosquitoes"
    print(f"Unsupported OS: {os_name}")
    sys.exit(1)


def get_database(acc):
    return "uniparc" if UPI_RE.match(acc) else "uniprotkb"


def read_ids(txt_file):
    with open(txt_file) as f:
        return {line.strip() for line in f if line.strip()}


# Accession of a FASTA header: >sp|P12345|NAME ..., >tr|A0A1X2|NAME ... or >UPI000... status=active
def header_accession(header_line):
    token = header_line[1:].split()[0] if len(header_line) > 1 else ""
    return token.split("|")[1] if "|" in token else token


def fasta_accessions(fasta_file):
    if not fasta_file.exists():
        return set()
    with open(fasta_file) as f:
        return {header_accession(line.strip()) for line in f if line.startswith(">")}


# ===== 1. FAILED ACCESSIONS FROM THE LOGS ===== #
# Returns {fasta file: set of accessions that are still missing}
def collect_failures(output_base, input_base):
    # One entry per file of the run: (fasta file, ids of its txt, failed ids of its log)
    files = []
    for log in sorted(output_base.rglob("log_*.log")):
        if log.parent.name != "logs":
            continue
        stem = log.stem[len("log_"):]
        folder = log.parent.parent
        txt_file = input_base / folder.relative_to(output_base) / f"{stem}.txt"
        if not txt_file.is_file():
            continue  # log of an old run, its txt is not an input anymore
        with open(log) as f:
            failed = {m.group(1) for m in map(FAILED_RE.search, f) if m}
        files.append((folder / f"{stem}.fasta", read_ids(txt_file), failed))

    # fetch-uniprot-prot-seq.py fetches every accession once per run and reuses
    # the result (also a failure) for the next files, so the log of a file only
    # has the failures that were NEW in that file. An accession that failed in
    # any log failed in every file that has it
    failed_anywhere = set().union(*(failed for _, _, failed in files)) if files else set()
    failures = {}
    for fasta_file, txt_ids, _ in files:
        pending = (txt_ids & failed_anywhere) - fasta_accessions(fasta_file)
        if pending:
            failures[fasta_file] = pending
    return failures


# ===== 2. UNIPROT ID MAPPING (one job for all the ids) ===== #
# Follows https://www.uniprot.org/help/id_mapping: POST idmapping/run, poll
# idmapping/status/<job>, then idmapping/details/<job> gives the redirectURL of
# the results (JSON, up to 500 per page, next page in the Link header).
def extract_id(to):
    if isinstance(to, str):
        return to
    if isinstance(to, dict):
        for key in ("uniParcId", "primaryAccession", "id"):
            if to.get(key):
                return to[key]
    return None


# from_db is always UniProtKB_AC-ID. to_db: "UniProtKB" (accessions merged into
# a current entry) or "UniParc". Returns ({accession: mapped id}, {failedIds}).
def run_idmapping(ids, to_db, max_wait_s):
    response = requests.post(
        f"{API}/idmapping/run",
        data={"from": "UniProtKB_AC-ID", "to": to_db, "ids": ",".join(sorted(ids))},
        headers=HEADERS,
        timeout=60,
    )
    response.raise_for_status()
    job_id = response.json()["jobId"]
    print(f"  ID mapping job {job_id} ({len(ids)} ids -> {to_db}) submitted")

    waited, delay = 0, 5
    while True:
        if waited > max_wait_s:
            raise TimeoutError(f"job {job_id} not finished after {max_wait_s // 60} min")
        time.sleep(delay)
        waited += delay
        delay = min(delay * 1.5, 30)
        try:
            status = requests.get(
                f"{API}/idmapping/status/{job_id}",
                headers=HEADERS,
                timeout=60,
                allow_redirects=False,
            )
            if status.status_code in (301, 302, 303, 307, 308):
                break  # finished: redirected to the results
            status.raise_for_status()
            job_status = status.json().get("jobStatus")
        except requests.exceptions.RequestException as e:
            print(f"  poll failed ({type(e).__name__}), trying again")
            continue
        if job_status in ("NEW", "RUNNING"):
            continue
        if job_status is None or job_status == "FINISHED":
            break
        raise RuntimeError(f"job {job_id} ended with status {job_status}")

    details = requests.get(f"{API}/idmapping/details/{job_id}", headers=HEADERS, timeout=60)
    details.raise_for_status()
    url = details.json()["redirectURL"]
    url += ("&" if "?" in url else "?") + "format=json&size=500"
    mapping, failed = {}, set()
    while url:
        page = requests.get(url, headers=HEADERS, timeout=120)
        page.raise_for_status()
        data = page.json()
        for item in data.get("results", []):
            mapped = extract_id(item.get("to"))
            if mapped and (to_db != "UniParc" or UPI_RE.match(mapped)):
                mapping.setdefault(item["from"], mapped)
        failed |= set(data.get("failedIds", []))
        link = re.search(r'<([^>]+)>;\s*rel="next"', page.headers.get("Link", ""))
        url = link.group(1) if link else None
    return mapping, failed


# UniParc entries that have the accession as a cross-reference id. UniParc keeps
# accessions that were deleted from UniProtKB (the search field "uniprotkb" is for
# active accessions only, "dbid" is any cross-reference id). Returns
# (UPI of the entry seen last, number of entries found) or (None, 0)
def search_uniparc_by_xref(acc):
    for attempt in range(3):
        try:
            response = requests.get(
                f"{API}/uniparc/search",
                params={"query": f"dbid:{acc}", "fields": "upi,last_seen", "format": "tsv", "size": 25},
                headers=HEADERS,
                timeout=30,
            )
            if response.status_code == 200:
                rows = [line.split("\t") for line in response.text.splitlines()[1:] if line.strip()]
                rows = [r for r in rows if UPI_RE.match(r[0])]
                if not rows:
                    return None, 0
                best = max(rows, key=lambda r: r[1] if len(r) > 1 else "")
                return best[0], len(rows)
            print(f"  {acc}: UniParc search HTTP {response.status_code} (attempt {attempt + 1}/3)")
        except requests.exceptions.RequestException as e:
            print(f"  {acc}: UniParc search {type(e).__name__} (attempt {attempt + 1}/3)")
        time.sleep(3 * (attempt + 1))
    return None, 0


# ===== 3. SEQUENCES ===== #
def fetch_fasta(acc, cache_dir):
    cached = cache_dir / f"{acc}.fasta"
    if cached.exists():
        return cached.read_text()
    url = f"{API}/{get_database(acc)}/{acc}.fasta"
    for attempt in range(3):
        try:
            response = requests.get(url, headers=HEADERS, timeout=30, allow_redirects=True)
            text = response.text.strip()
            if response.status_code == 200 and text.startswith(">") and "\n" in text:
                cache_dir.mkdir(parents=True, exist_ok=True)
                cached.write_text(text)
                return text
            print(f"  {acc}: HTTP {response.status_code} (attempt {attempt + 1}/3)")
        except requests.exceptions.RequestException as e:
            print(f"  {acc}: {type(e).__name__} (attempt {attempt + 1}/3)")
        time.sleep(3 * (attempt + 1))
    return None


STATUS_COLUMNS = ["failed_id", "status", "resolved_id", "n_uniparc_candidates", "n_files", "files"]


def read_status(status_file):
    if not status_file.exists():
        return {}
    with open(status_file, newline="") as f:
        return {row["failed_id"]: row for row in csv.DictReader(f)}


def write_status(status_file, rows):
    with open(status_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=STATUS_COLUMNS)
        writer.writeheader()
        writer.writerows(sorted(rows.values(), key=lambda r: r["failed_id"]))


def main():
    parser = argparse.ArgumentParser(
        description="Retry the accessions that failed in fetch-uniprot-prot-seq.py"
    )
    parser.add_argument("--dry-run", action="store_true", help="only list the failed ids")
    parser.add_argument("--max-wait-min", type=int, default=30,
                        help="minutes to wait for each ID mapping job (default 30)")
    parser.add_argument("--root", type=Path, default=None,
                        help="repository folder (default: detected from the computer)")
    args = parser.parse_args()

    root_dir = args.root if args.root else choose_base_dir()
    input_base = root_dir / "results" / "02-enrichment" / "01-raw-input-output" / "input"
    output_base = root_dir / "sequences" / "04-enrichment" / "00-stringdb-input"
    status_file = output_base / "retry-failed-ids-status.csv"
    cache_dir = output_base / "retry-cache"
    if not output_base.is_dir() or not input_base.is_dir():
        print(f"Input or output folder not found:\n  {input_base}\n  {output_base}")
        sys.exit(1)

    failures = collect_failures(output_base, input_base)
    failed_ids = set().union(*failures.values()) if failures else set()
    print(f"\n{len(failed_ids)} unique failed accession(s) in {len(failures)} FASTA file(s) "
          f"({sum(len(v) for v in failures.values())} file-accession pairs)")
    if not failed_ids:
        print("Nothing to retry.")
        return
    if args.dry_run:
        for fasta_file, ids in sorted(failures.items()):
            print(f"  {fasta_file.relative_to(output_base)}: {len(ids)}")
        return

    # ids resolved by a previous run (id + sequence still in the cache)
    previous = read_status(status_file)
    resolved = {}  # failed id -> (resolved id, fasta text, source)
    for fid in failed_ids:
        row = previous.get(fid)
        if row and row["status"].startswith("resolved") and (cache_dir / f"{row['resolved_id']}.fasta").exists():
            resolved[fid] = (row["resolved_id"], (cache_dir / f"{row['resolved_id']}.fasta").read_text(),
                             row["status"].replace("resolved-", ""))

    todo = failed_ids - set(resolved)
    candidates = {}  # failed id -> number of UniParc entries found by cross-reference
    for to_db, source in (("UniProtKB", "uniprotkb"), ("UniParc", "uniparc")):
        if not todo:
            break
        print(f"\nMapping {len(todo)} accession(s) to {to_db}")
        try:
            mapping, failed = run_idmapping(todo, to_db, args.max_wait_min * 60)
        except Exception as e:
            print(f"  {to_db} mapping failed: {type(e).__name__}: {e}")
            continue
        print(f"  UniProt mapped {len(mapping)} and reports {len(failed & todo)} as failedIds "
              f"(not in the answer: {len(todo - set(mapping) - failed)})")
        for fid, new_id in mapping.items():
            text = fetch_fasta(new_id, cache_dir)
            if text:
                resolved[fid] = (new_id, text, source)
                todo.discard(fid)
        print(f"  sequences obtained: {sum(1 for r in resolved.values() if r[2] == source)}")

    if todo:
        print(f"\nSearching {len(todo)} accession(s) in UniParc as cross-reference (dbid)")
        for fid in sorted(todo):
            upi, n_found = search_uniparc_by_xref(fid)
            if upi:
                text = fetch_fasta(upi, cache_dir)
                if text:
                    resolved[fid] = (upi, text, "uniparc-xref")
                    candidates[fid] = n_found
                    todo.discard(fid)
            time.sleep(0.5)
        print(f"  found: {sum(1 for r in resolved.values() if r[2] == 'uniparc-xref')} "
              f"({sum(1 for n in candidates.values() if n > 1)} with more than one UniParc entry)")

    # ===== 4. APPEND TO THE FASTA FILES ===== #
    print("\nAppending to the FASTA files")
    for fasta_file, ids in sorted(failures.items()):
        present = fasta_accessions(fasta_file)
        new_records, missing = [], []
        for fid in sorted(ids):
            if fid not in resolved:
                missing.append(fid)
                continue
            text = resolved[fid][1]
            acc = header_accession(text.splitlines()[0])
            if acc not in present:  # a sequence is never added twice to a file
                present.add(acc)
                new_records.append(text)
        if new_records:
            existing = fasta_file.read_text() if fasta_file.exists() else ""
            separator = "" if not existing or existing.endswith("\n") else "\n"
            with open(fasta_file, "a") as f:
                f.write(separator + "\n".join(new_records) + "\n")
        print(f"  {fasta_file.relative_to(output_base)}: +{len(new_records)} sequences, "
              f"{len(missing)} still missing")

    # ===== STATUS TABLE ===== #
    files_of = {}
    for fasta_file, ids in failures.items():
        for fid in ids:
            files_of.setdefault(fid, []).append(str(fasta_file.relative_to(output_base)))
    rows = dict(previous)
    for fid in failed_ids:
        new_id, _, source = resolved.get(fid, ("", "", ""))
        rows[fid] = {
            "failed_id": fid,
            "status": f"resolved-{source}" if fid in resolved else "unresolved",
            "resolved_id": new_id,
            "n_uniparc_candidates": candidates.get(fid, ""),
            "n_files": len(files_of[fid]),
            "files": ";".join(sorted(files_of[fid])),
        }
    write_status(status_file, rows)

    # ===== SUMMARY ===== #
    unresolved = sorted(failed_ids - set(resolved))
    print("\n" + "=" * 60)
    print(f"Failed accessions: {len(failed_ids)}")
    print(f"  resolved via UniProtKB (merged entry): {sum(1 for r in resolved.values() if r[2] == 'uniprotkb')}")
    print(f"  resolved via UniParc (ID mapping):     {sum(1 for r in resolved.values() if r[2] == 'uniparc')}")
    print(f"  resolved via UniParc (cross-reference): {sum(1 for r in resolved.values() if r[2] == 'uniparc-xref')}")
    print(f"  still unresolved:                      {len(unresolved)}")
    for acc in unresolved[:20]:
        print(f"    • {acc}")
    if len(unresolved) > 20:
        print(f"    ... and {len(unresolved) - 20} more")
    print(f"Status table: {status_file}")
    print("Run the script again to retry the unresolved ones.")
    print("=" * 60)


if __name__ == "__main__":
    main()
