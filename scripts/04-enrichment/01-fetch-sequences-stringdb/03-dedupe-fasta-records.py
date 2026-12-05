# ~~~~~ REMOVE DUPLICATED RECORDS FROM THE FASTA FILES + CHECK THE COUNTS ~~~~~ #
# fetch-uniprot-prot-seq.py can write the same protein twice in one FASTA file:
# two old accessions of the txt file are recovered as the same current entry
# (same UniProtKB or UniParc id), so the record appears twice.
#
# For every FASTA file in sequences/04-enrichment/00-stringdb-input/ this script:
#   1. Finds records with the same accession. A record is removed ONLY if its
#      sequence is identical to the record that is kept (the first one). Same
#      accession with a different sequence is never removed, it is reported as
#      a conflict.
#   2. Does not touch records with different accessions, even if their
#      sequences are identical (different ids can be different proteins).
#   3. Compares the counts with the previous steps:
#        - ids of the txt file (the targets given to the fetcher)
#        - n_ids of the manifest written by 00-save-uniprot-ids
#        - n_unique_ids of the statistics of 02-add-target-names
#          (<sp>-uniprot-summary-groups.csv and <sp>-uniprot-summary-by-mirna.csv).
#          "all" has no row there: it is up + down - ids shared by both
#          (from <sp>-ids-summary.csv)
#        - accessions that failed completely (in the logs of the fetcher) and
#          are still unresolved after retry-failed-uniprot-seq.py.
#      Each txt id gives one record, except the unresolved ones, so
#          records before = txt ids - unresolved ids
#      and the duplicates removed are the ids that were recovered as the same
#      entry as another id.
#
# By default NOTHING is changed (a report is printed and written). With --apply
# the FASTA files with duplicates are rewritten; the original of each one is
# first copied to dedupe-backup/ (an existing backup is never overwritten).
#
# Files written to sequences/04-enrichment/00-stringdb-input/:
#   dedupe-fasta-report.csv           one row per FASTA file (counts and checks)
#   dedupe-removed-records.csv        every duplicated record (found / removed)
#
# Usage:
#   python dedupe-fasta-records.py            report only
#   python dedupe-fasta-records.py --apply    remove the duplicated records

import argparse
import csv
import platform
import re
import shutil
import sys
from pathlib import Path

FAILED_RE = re.compile(r"FAILED TO FETCH (\S+) AFTER ALL ATTEMPTS")
INPUT_PREFIX = "results/02-enrichment/01-raw-input-output/input/"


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


def read_ids(txt_file):
    with open(txt_file) as f:
        return {line.strip() for line in f if line.strip()}


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


# Accession of a FASTA header: >sp|P12345|NAME, >tr|A0A1X2|NAME or >UPI000... status=active
def header_accession(header_line):
    token = header_line[1:].split()[0] if len(header_line) > 1 else ""
    return token.split("|")[1] if "|" in token else token


# FASTA file -> list of records {header, lines, accession, sequence}
def read_fasta(fasta_file):
    records = []
    with open(fasta_file) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                records.append({"header": line, "lines": [], "accession": header_accession(line)})
            elif records and line.strip():
                records[-1]["lines"].append(line)
    for record in records:
        record["sequence"] = "".join(record["lines"]).replace(" ", "").upper()
    return records


# Splits the records in kept, removed (same accession AND same sequence as a kept
# record) and conflicts (same accession, different sequence, kept)
def dedupe_records(records):
    kept, removed, conflicts = [], [], []
    seen = {}  # accession -> list of kept records
    for record in records:
        same = seen.setdefault(record["accession"], [])
        match = next((k for k in same if k["sequence"] == record["sequence"]), None)
        if match is not None:
            removed.append((match, record))
            continue
        if same:
            conflicts.append(record)
        same.append(record)
        kept.append(record)
    return kept, removed, conflicts


def write_fasta(fasta_file, records):
    text = "\n".join("\n".join([r["header"]] + r["lines"]) for r in records)
    fasta_file.write_text(text + "\n")


# Failed accessions of the logs of fetch-uniprot-prot-seq.py. The fetcher reuses a
# failure for the next files, so an accession that failed in any log failed in
# every file that has it
def failed_anywhere(output_base, input_base):
    failed = set()
    for log in output_base.rglob("log_*.log"):
        if log.parent.name != "logs":
            continue
        folder = log.parent.parent
        stem = log.stem[len("log_"):]
        if not (input_base / folder.relative_to(output_base) / f"{stem}.txt").is_file():
            continue  # log of an old run
        with open(log) as f:
            failed |= {m.group(1) for m in map(FAILED_RE.search, f) if m}
    return failed


# ===== EXPECTED COUNTS OF THE PREVIOUS STEPS ===== #
def load_expected(root_dir, input_base):
    stats_dir = root_dir / "results" / "01-target-prediction" / "02-add-target-names"
    manifest, group_stats, mirna_stats, shared = {}, {}, {}, {}
    for species in ("aae", "aal"):
        for row in read_csv(input_base / f"{species}-ids-manifest.csv"):
            manifest[row["file"].replace(INPUT_PREFIX, "")] = int(row["n_ids"])
        for row in read_csv(input_base / f"{species}-ids-summary.csv"):
            if row["group"] == "shared-up-and-down":
                shared[species] = int(row["n_ids"])
        for row in read_csv(stats_dir / species / f"{species}-uniprot-summary-groups.csv"):
            group_stats[(species, row["group"])] = int(row["n_unique_ids"])
        for row in read_csv(stats_dir / species / f"{species}-uniprot-summary-by-mirna.csv"):
            mirna_stats[(species, row["group"], row["microRNA"])] = int(row["n_unique_ids"])
    return manifest, group_stats, mirna_stats, shared


# Species, group and miRNA of a FASTA file from its path (relative to the output folder)
def describe(rel_path):
    parts = rel_path.parts
    stem = rel_path.stem
    species = re.search(r"(aae|aal)", stem).group(1)
    if parts[0] == "per-mirna":
        # aae-up-per-mirna -> up, aal-common-down-per-mirna -> common-down
        group = "-".join(parts[1].split("-")[1:-2])
        return species, group, stem.split("-uniprot-")[0]
    return species, parts[0], "ALL"


def main():
    parser = argparse.ArgumentParser(description="Remove duplicated records of the FASTA files")
    parser.add_argument("--apply", action="store_true", help="rewrite the FASTA files (default: report only)")
    parser.add_argument("--root", type=Path, default=None,
                        help="repository folder (default: detected from the computer)")
    args = parser.parse_args()

    root_dir = args.root if args.root else choose_base_dir()
    input_base = root_dir / "results" / "02-enrichment" / "01-raw-input-output" / "input"
    output_base = root_dir / "sequences" / "04-enrichment" / "00-stringdb-input"
    backup_dir = output_base / "dedupe-backup"
    if not output_base.is_dir() or not input_base.is_dir():
        print(f"Input or output folder not found:\n  {input_base}\n  {output_base}")
        sys.exit(1)

    manifest, group_stats, mirna_stats, shared = load_expected(root_dir, input_base)

    # Accessions that failed completely and were not recovered by the retry script
    unresolved_ids = failed_anywhere(output_base, input_base)
    status_file = output_base / "retry-failed-ids-status.csv"
    if status_file.exists():
        resolved = {r["failed_id"] for r in read_csv(status_file) if r["status"].startswith("resolved")}
        unresolved_ids -= resolved
    print(f"{len(unresolved_ids)} accession(s) without sequence (failed in the logs, not recovered)\n")

    # Duplicates removed by an earlier --apply (they are no longer in the FASTA file
    # but are still part of the count: records = txt ids - unresolved - removed)
    removed_file = output_base / "dedupe-removed-records.csv"
    earlier_rows = [r for r in read_csv(removed_file) if r["removed"] == "True"] if removed_file.exists() else []
    earlier_count = {}
    for r in earlier_rows:
        earlier_count[r["file"]] = earlier_count.get(r["file"], 0) + 1

    # Ids of a pooled file that are the same entry as another id are collapsed by
    # 04-split-common-fasta-by-regulation.py (the files it builds were never downloaded)
    split_report = output_base / "split-common-fasta-report.csv"
    collapsed_count = {}
    if split_report.exists():
        for r in read_csv(split_report):
            collapsed_count[r["file"]] = int(r["n_ids_collapsed"])

    # One FASTA file per txt file of the manifests (the old folders that the
    # 00-save-uniprot-ids scripts no longer write are not read)
    txt_files = sorted(input_base / rel for rel in manifest)
    report_rows, removed_rows = [], []
    n_changed = 0
    for txt_file in txt_files:
        rel_txt = txt_file.relative_to(input_base)
        rel_fasta = rel_txt.with_suffix(".fasta")
        fasta_file = output_base / rel_fasta
        species, group, mirna = describe(rel_fasta)
        txt_ids = read_ids(txt_file)

        row = {
            "species": species, "group": group, "microRNA": mirna, "file": str(rel_fasta),
            "n_txt_ids": len(txt_ids), "n_manifest_ids": manifest.get(str(rel_txt)),
        }
        # n_unique_ids of the statistics of 02-add-target-names
        if mirna == "ALL" and group == "all":
            parts = [group_stats.get((species, "up")), group_stats.get((species, "down")), shared.get(species)]
            row["n_stats_ids"] = parts[0] + parts[1] - parts[2] if None not in parts else None
        elif mirna == "ALL" and group in ("common-up", "common-down"):
            row["n_stats_ids"] = manifest.get(str(rel_txt))  # no statistics for these groups
        elif mirna == "ALL":
            row["n_stats_ids"] = group_stats.get((species, group))
        else:
            # per-miRNA files of the common miRNAs are in the "common" statistics
            stats_group = group.split("-")[0] if group.startswith("common") else group
            row["n_stats_ids"] = mirna_stats.get((species, stats_group, mirna))
        row["ids_agree"] = (
            row["n_txt_ids"] == row["n_manifest_ids"] and row["n_txt_ids"] == row["n_stats_ids"]
        )

        if not fasta_file.exists():
            row.update(status="FASTA FILE MISSING")
            report_rows.append(row)
            continue

        records = read_fasta(fasta_file)
        kept, removed, conflicts = dedupe_records(records)
        accessions = {r["accession"] for r in kept}
        n_unresolved = len(txt_ids & unresolved_ids)
        n_earlier = earlier_count.get(str(rel_fasta), 0) + collapsed_count.get(str(rel_fasta), 0)
        expected_before = len(txt_ids) - n_unresolved - n_earlier

        # Records with the same sequence under different accessions are kept (info only)
        by_sequence = {}
        for r in kept:
            by_sequence.setdefault(r["sequence"], set()).add(r["accession"])

        row.update(
            n_unresolved_ids=n_unresolved,
            n_removed_earlier=n_earlier,
            n_records_before=len(records),
            n_duplicates_removed=len(removed),
            n_records_after=len(kept),
            n_conflicts_same_accession_other_sequence=len(conflicts),
            n_txt_ids_with_own_record=len(txt_ids & accessions),
            n_records_other_accession=len(accessions - txt_ids),  # UniParc / merged entry
            n_same_sequence_other_accession=sum(len(a) for a in by_sequence.values() if len(a) > 1),
            expected_records_before=expected_before,
        )
        problems = []
        if not row["ids_agree"]:
            problems.append("ids differ between txt, manifest and statistics")
        if len(records) != expected_before:
            problems.append(f"records before ({len(records)}) != txt ids - unresolved - removed earlier ({expected_before})")
        if conflicts:
            problems.append("same accession with different sequences (kept)")
        row["status"] = "OK" if not problems else "CHECK: " + "; ".join(problems)
        report_rows.append(row)

        for kept_record, removed_record in removed:
            removed_rows.append({
                "file": str(rel_fasta), "accession": removed_record["accession"],
                "kept_header": kept_record["header"], "removed_header": removed_record["header"],
                "sequence_length": len(removed_record["sequence"]), "identical_sequence": True,
                "removed": args.apply,
            })

        if removed and args.apply:
            backup = backup_dir / rel_fasta
            if not backup.exists():  # the first backup is the original, never overwrite it
                backup.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(fasta_file, backup)
            write_fasta(fasta_file, kept)
            # Check what was written
            again = read_fasta(fasta_file)
            assert len(again) == len(kept) and len({r["accession"] for r in again}) == len(again), fasta_file
            assert [r["sequence"] for r in again] == [r["sequence"] for r in kept], fasta_file
            n_changed += 1

    # ===== REPORT ===== #
    columns = ["species", "group", "microRNA", "file", "n_txt_ids", "n_manifest_ids", "n_stats_ids", "ids_agree",
               "n_unresolved_ids", "n_removed_earlier", "expected_records_before", "n_records_before", "n_duplicates_removed",
               "n_records_after", "n_txt_ids_with_own_record", "n_records_other_accession",
               "n_conflicts_same_accession_other_sequence", "n_same_sequence_other_accession", "status"]
    with open(output_base / "dedupe-fasta-report.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(report_rows)
    with open(output_base / "dedupe-removed-records.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["file", "accession", "kept_header", "removed_header",
                                               "sequence_length", "identical_sequence", "removed"])
        writer.writeheader()
        writer.writerows(earlier_rows + removed_rows)

    print("=" * 78)
    print(f"{'species':7} {'group':22} {'files':>5} {'txt ids':>8} {'unresolved':>10} {'records':>8} "
          f"{'duplicates':>10} {'after':>7}")

    def print_row(species, label, rows):
        print(f"{species:7} {label:22} {len(rows):>5} {sum(r['n_txt_ids'] for r in rows):>8} "
              f"{sum(r['n_unresolved_ids'] for r in rows):>10} {sum(r['n_records_before'] for r in rows):>8} "
              f"{sum(r['n_duplicates_removed'] for r in rows):>10} {sum(r['n_records_after'] for r in rows):>7}")

    for species in ("aae", "aal"):
        done = [r for r in report_rows if r["species"] == species and "n_records_before" in r]
        for group in ("all", "up", "down", "common", "common-up", "common-down"):
            rows = [r for r in done if r["group"] == group and r["microRNA"] == "ALL"]
            if rows:
                print_row(species, group, rows)
            elif group.startswith("common-"):
                print(f"{species:7} {group:22} {0:>5}   (no file: no common miRNA of this regulation)")
        # per-miRNA files: the sum of files (an id can be in several files)
        for group in ("up", "down", "common-up", "common-down"):
            rows = [r for r in done if r["group"] == group and r["microRNA"] != "ALL"]
            print_row(species, f"per-miRNA {group}", rows) if rows else print(
                f"{species:7} {'per-miRNA ' + group:22} {0:>5}")
    print("=" * 78)

    with_dups = [r for r in report_rows if r.get("n_duplicates_removed")]
    print(f"\nFiles checked: {len(report_rows)}")
    print(f"Files with duplicated records: {len(with_dups)} "
          f"({sum(r['n_duplicates_removed'] for r in with_dups)} records)")
    for r in with_dups:
        print(f"    {r['file']}: {r['n_duplicates_removed']}")
    not_ok = [r for r in report_rows if r["status"] != "OK"]
    print(f"\nFiles whose counts do not reconcile: {len(not_ok)}")
    for r in not_ok:
        print(f"    {r['file']}: {r['status']}")
    if not_ok == [] and report_rows:
        print("    all counts agree: txt = manifest = statistics, and "
              "records = txt ids - unresolved ids")
    if args.apply:
        print(f"\nRewritten: {n_changed} file(s). Originals are in {backup_dir}/")
    else:
        print("\nNothing was changed. Run again with --apply to remove the duplicated records.")
    print(f"Reports: {output_base / 'dedupe-fasta-report.csv'}\n         "
          f"{output_base / 'dedupe-removed-records.csv'}")


if __name__ == "__main__":
    main()
