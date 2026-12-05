# ~~~~~ STATISTICS OF THE FASTA FILES BEFORE AND AFTER REMOVING DUPLICATES ~~~~~ #
# Counts the sequences of every FASTA file of
# sequences/04-enrichment/00-stringdb-input/ (the files that
# 01-fetch-uniprot-prot-seq.py, 02-retry-failed-uniprot-seq.py and
# 03-dedupe-fasta-records.py and 04-split-common-fasta-by-regulation.py produce),
# only the files that the manifests of 00-save-uniprot-ids list, separated by database:
#   UniProtKB: current accessions (header ">sp|P12345|NAME" or ">tr|A0A1X2|NAME")
#   UniParc:   entries recovered for obsolete accessions (header ">UPI0000...
#              status=active|inactive")
#
# "After" is what the FASTA file holds now. "Before" is the file as it was before
# 03-dedupe-fasta-records.py --apply: the records of the file plus the records that
# script removed (dedupe-removed-records.csv has the accession and the length of
# every removed record, so the backup folder is not needed). If dedupe-backup/
# exists, the "before" numbers are checked against the original files. The files
# built by 04-split-common-fasta-by-regulation.py (common-up, common-down and the
# per-miRNA common files) were never downloaded: they are copies of, or built from,
# the per-miRNA files, so their "before" is the same as their "after" plus the
# duplicates their source files had (the pooled files have none).
#
# Files written to sequences/04-enrichment/00-stringdb-input/:
#   fasta-statistics-per-file.csv    one row per FASTA file, before and after
#   fasta-statistics-summary.csv     one row per species and group (the per-miRNA
#                                    files of a group are added up), before and after
#
# Columns of both tables, for "before" and "after" (suffix _before / _after):
#   n_records           records (sequences) in the file(s)
#   n_uniprotkb         records with a UniProtKB accession
#   n_uniparc           records with a UniParc id (UPI...)
#   n_uniparc_active    UniParc records with status=active
#   n_uniparc_inactive  UniParc records with status=inactive
#   n_unique_accessions different accessions (in the summary: different accessions
#                       over all the files of the group, so a protein that is a target
#                       of several miRNAs counts once)
#   n_residues          total amino acids
#   len_min, len_median, len_max, len_mean   sequence length
#
# Usage:
#   python 05-fasta-statistics.py [--root DIR]   (default: repository folder detected from the computer)

import argparse
import csv
import platform
import re
import statistics
import sys
from pathlib import Path

UPI_RE = re.compile(r"^UPI[0-9A-F]{10}$")
STATUS_RE = re.compile(r"\bstatus=(active|inactive)\b")


# Same detection of the computer as in 01-fetch-uniprot-prot-seq.py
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


# Accession of a FASTA header: >sp|P12345|NAME, >tr|A0A1X2|NAME or >UPI000... status=active
def header_accession(header_line):
    token = header_line[1:].split()[0] if len(header_line) > 1 else ""
    return token.split("|")[1] if "|" in token else token


# FASTA file -> list of (accession, status or "", sequence length)
def read_records(fasta_file):
    records = []
    with open(fasta_file) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                acc = header_accession(line)
                status = STATUS_RE.search(line)
                records.append([acc, status.group(1) if status else "", 0])
            elif records and line.strip():
                records[-1][2] += len(line.strip().replace(" ", ""))
    return [tuple(r) for r in records]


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


STAT_COLUMNS = [
    "n_records", "n_uniprotkb", "n_uniparc", "n_uniparc_active", "n_uniparc_inactive",
    "n_unique_accessions", "n_residues", "len_min", "len_median", "len_max", "len_mean",
]


# records: list of (accession, status, length)
def stats(records):
    lengths = [r[2] for r in records]
    uniparc = [r for r in records if UPI_RE.match(r[0])]
    return {
        "n_records": len(records),
        "n_uniprotkb": len(records) - len(uniparc),
        "n_uniparc": len(uniparc),
        "n_uniparc_active": sum(1 for r in uniparc if r[1] == "active"),
        "n_uniparc_inactive": sum(1 for r in uniparc if r[1] == "inactive"),
        "n_unique_accessions": len({r[0] for r in records}),
        "n_residues": sum(lengths),
        "len_min": min(lengths) if lengths else "",
        "len_median": statistics.median(lengths) if lengths else "",
        "len_max": max(lengths) if lengths else "",
        "len_mean": round(statistics.mean(lengths), 1) if lengths else "",
    }


def with_suffix(values, suffix):
    return {f"{k}_{suffix}": v for k, v in values.items()}


def main():
    parser = argparse.ArgumentParser(description="Statistics of the FASTA files")
    parser.add_argument("--root", type=Path, default=None, help="repository folder")
    root_dir = parser.parse_args().root or choose_base_dir()
    output_base = root_dir / "sequences" / "04-enrichment" / "00-stringdb-input"
    backup_dir = output_base / "dedupe-backup"
    removed_file = output_base / "dedupe-removed-records.csv"
    if not output_base.is_dir():
        print(f"Output folder not found: {output_base}")
        sys.exit(1)

    # Records removed by 03-dedupe-fasta-records.py --apply: file -> [(acc, "", length)]
    removed = {}
    if removed_file.exists():
        with open(removed_file, newline="") as f:
            for row in csv.DictReader(f):
                if row["removed"] != "True":
                    continue
                status = STATUS_RE.search(row["removed_header"])
                removed.setdefault(row["file"], []).append(
                    (row["accession"], status.group(1) if status else "", int(row["sequence_length"]))
                )
    else:
        print("dedupe-removed-records.csv not found: 'before' = 'after' (nothing was deduplicated)")

    # One FASTA file per txt file of the manifests (old folders are not counted)
    input_base = root_dir / "results" / "02-enrichment" / "01-raw-input-output" / "input"
    n_txt_ids, fasta_files = {}, []
    for species in ("aae", "aal"):
        manifest_file = input_base / f"{species}-ids-manifest.csv"
        if not manifest_file.exists():
            print(f"Manifest not found: {manifest_file}")
            sys.exit(1)
        with open(manifest_file, newline="") as f:
            for row in csv.DictReader(f):
                rel = Path(row["file"].replace("results/02-enrichment/01-raw-input-output/input/", "")).with_suffix(".fasta")
                n_txt_ids[str(rel)] = int(row["n_ids"])
                fasta_files.append(output_base / rel)
    missing = [p for p in fasta_files if not p.exists()]
    for p in missing:
        print(f"FASTA file missing: {p.relative_to(output_base)}")
    fasta_files = sorted(p for p in fasta_files if p.exists())
    derived = set()
    split_report = output_base / "split-common-fasta-report.csv"
    if split_report.exists():
        with open(split_report, newline="") as f:
            derived = {r["file"] for r in csv.DictReader(f)}
    rows, records_of = [], {}  # records_of: file -> (before records, after records)
    for fasta_file in fasta_files:
        rel = fasta_file.relative_to(output_base)
        species, group, mirna = describe(rel)
        after = read_records(fasta_file)
        before = after + removed.get(str(rel), [])

        # Check "before" against the original file of the backup
        check = "not checked (no backup)"
        backup = backup_dir / rel
        if str(rel) in derived:
            check = "built from the per-miRNA files (not downloaded)"
        elif backup.exists():
            original = read_records(backup)
            same = (
                len(original) == len(before)
                and sorted(r[0] for r in original) == sorted(r[0] for r in before)
                and sorted(r[2] for r in original) == sorted(r[2] for r in before)
            )
            check = "matches the backup" if same else "DIFFERS FROM THE BACKUP"
            if not same:
                print(f"WARNING: {rel}: before ({len(before)}) differs from the backup ({len(original)})")

        records_of[str(rel)] = (before, after)
        rows.append({
            "species": species, "group": group, "microRNA": mirna, "file": str(rel),
            "n_txt_ids": n_txt_ids.get(str(rel)),
            **with_suffix(stats(before), "before"), **with_suffix(stats(after), "after"),
            "n_duplicates_removed": len(before) - len(after),
            "before_check": check,
        })

    stat_columns = [f"{c}_{s}" for s in ("before", "after") for c in STAT_COLUMNS]
    per_file_columns = (["species", "group", "microRNA", "file", "n_txt_ids"] + stat_columns
                        + ["n_duplicates_removed", "before_check"])
    with open(output_base / "fasta-statistics-per-file.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=per_file_columns)
        writer.writeheader()
        writer.writerows(rows)

    # One row per species and group: the files of a group are added up
    summary = []
    order = {"all": 0, "up": 1, "down": 2, "common": 3, "common-up": 4, "common-down": 5}
    keys = sorted({(r["species"], r["group"], r["microRNA"] == "ALL") for r in rows},
                  key=lambda k: (k[0], k[2] is False, order.get(k[1], 9), k[1]))
    for species, group, is_group_file in keys:
        members = [r for r in rows if r["species"] == species and r["group"] == group
                   and (r["microRNA"] == "ALL") == is_group_file]
        before = [rec for r in members for rec in records_of[r["file"]][0]]
        after = [rec for r in members for rec in records_of[r["file"]][1]]
        summary.append({
            "species": species,
            "group": group,
            "level": "group" if is_group_file else "per-miRNA (all files added up)",
            "n_files": len(members),
            **with_suffix(stats(before), "before"), **with_suffix(stats(after), "after"),
            "n_duplicates_removed": len(before) - len(after),
        })
    summary_columns = ["species", "group", "level", "n_files"] + stat_columns + ["n_duplicates_removed"]
    with open(output_base / "fasta-statistics-summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=summary_columns)
        writer.writeheader()
        writer.writerows(summary)

    # ===== PRINT ===== #
    print("\n" + "=" * 112)
    print(f"{'species':7} {'group':22} {'files':>5} | {'records':>16} | {'UniProtKB':>16} | "
          f"{'UniParc':>16} | {'duplicates':>10}")
    print(f"{'':7} {'':22} {'':>5} | {'before':>7} {'after':>8} | {'before':>7} {'after':>8} | "
          f"{'before':>7} {'after':>8} | {'removed':>10}")
    for r in summary:
        name = r["group"] if r["level"] == "group" else f"{r['group']} per-miRNA"
        print(f"{r['species']:7} {name:22} {r['n_files']:>5} | "
              f"{r['n_records_before']:>7} {r['n_records_after']:>8} | "
              f"{r['n_uniprotkb_before']:>7} {r['n_uniprotkb_after']:>8} | "
              f"{r['n_uniparc_before']:>7} {r['n_uniparc_after']:>8} | {r['n_duplicates_removed']:>10}")
    print("=" * 112)
    # Groups with no files (no common miRNA of that regulation) are reported with 0
    for species in ("aae", "aal"):
        for group in ("common-up", "common-down"):
            for level, label in (("group", group), ("per", f"{group} per-miRNA")):
                if not any(r["species"] == species and r["group"] == group
                           and (r["level"] == "group") == (level == "group") for r in summary):
                    print(f"{species:7} {label:22} {0:>5} | (no file: no common miRNA of this regulation)")
    differs = [r["file"] for r in rows if r["before_check"] == "DIFFERS FROM THE BACKUP"]
    print(f"\nFiles: {len(rows)}   duplicates removed in total: {sum(r['n_duplicates_removed'] for r in rows)}")
    print(f"Before-numbers checked against dedupe-backup/: "
          f"{sum(1 for r in rows if r['before_check'] == 'matches the backup')} match, {len(differs)} differ")
    print(f"\nTables: {output_base / 'fasta-statistics-per-file.csv'}\n"
          f"        {output_base / 'fasta-statistics-summary.csv'}")


if __name__ == "__main__":
    main()
