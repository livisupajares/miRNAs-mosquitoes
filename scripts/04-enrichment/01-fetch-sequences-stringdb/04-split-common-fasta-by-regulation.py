# ~~~~~ BUILD THE FASTA FILES OF THE COMMON miRNAs DIVIDED BY REGULATION ~~~~~ #
# The common miRNAs (top 5, identical seed) are up-regulated or down-regulated in
# each species. 00-save-uniprot-ids/ writes their ids divided by regulation:
#   common-up/ and common-down/                 one txt file per species with all the
#                                               targets of the common miRNAs of that
#                                               regulation
#   per-mirna/<species>-common-up-per-mirna/    one txt file per up-regulated common miRNA
#   per-mirna/<species>-common-down-per-mirna/  one txt file per down-regulated common miRNA
#
# The common miRNAs are saved only in these common folders, not repeated in the
# per-miRNA up and down folders. Their sequences were downloaded before that
# change, when every common miRNA was in the up or down per-miRNA folder, with the
# same ids. So this script builds the FASTA files with no download from UniProt:
#   - per-miRNA files: a copy of the FASTA file of the same miRNA in
#     per-mirna/<species>-up-per-mirna/ or per-mirna/<species>-down-per-mirna/ (when
#     the common file already exists and the up/down copy is gone, the common
#     file is used as it is)
#   - --prune: deletes the repeated copies of the common miRNAs from the up and down
#     per-miRNA folders (txt and FASTA), only when they are identical to the common
#     file. Without it the script only reports them
#   - pooled files (common-up, common-down): the records of the per-miRNA files of
#     that regulation. A record that is in several miRNA files (same accession AND
#     identical sequence) is written once. Same accession with a different
#     sequence is kept and reported.
#
# Run it after 01, 02 and 03 (the source FASTA files have no duplicates then) and
# after the 00-save-uniprot-ids scripts. Run 03-dedupe-fasta-records.py again
# (report only) and 05-fasta-statistics.py afterwards.
#
# Checks (printed and saved in the report):
#   - per-miRNA copies: same records as the old per-mirna/<species>-common-per-mirna/
#     file of the miRNA, when that folder still exists
#   - the records of common-up and common-down together are the records of the
#     common FASTA file (common/uniprot-<species>-miranda-common.fasta)
#   - ids of the txt file - records of the FASTA file = ids that were recovered as
#     the same entry as another id (the "duplicates" of 03-dedupe-fasta-records.py),
#     never negative
#
# Files written to sequences/04-enrichment/00-stringdb-input/:
#   common-up/, common-down/, per-mirna/<species>-common-{up,down}-per-mirna/  FASTA files
#   split-common-fasta-report.csv      one row per file built, with the checks
#   dedupe-removed-records.csv         the removed records of a source file are copied
#                                      to the copy of that file (when there are any)
#
# Usage:
#   python 04-split-common-fasta-by-regulation.py             build the files, report repeats
#   python 04-split-common-fasta-by-regulation.py --prune     also delete the repeated copies
#   python 04-split-common-fasta-by-regulation.py --root DIR  repository folder (default: detected)

import argparse
import csv
import platform
import shutil
import sys
from pathlib import Path

INPUT_PREFIX = "results/02-enrichment/01-raw-input-output/input/"
SPECIES = ("aae", "aal")
REMOVED_COLUMNS = ["file", "accession", "kept_header", "removed_header",
                   "sequence_length", "identical_sequence", "removed"]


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


def write_fasta(fasta_file, records):
    fasta_file.parent.mkdir(parents=True, exist_ok=True)
    text = "\n".join("\n".join([r["header"]] + r["lines"]) for r in records)
    fasta_file.write_text(text + "\n")


# Same accession and same sequence is written once. Returns (records, conflicts)
def merge_records(list_of_record_lists):
    merged, conflicts, seen = [], [], {}
    for records in list_of_record_lists:
        for record in records:
            same = seen.setdefault(record["accession"], [])
            if any(k["sequence"] == record["sequence"] for k in same):
                continue
            if same:
                conflicts.append(record["accession"])
            same.append(record)
            merged.append(record)
    return merged, conflicts


def main():
    parser = argparse.ArgumentParser(description="FASTA files of the common miRNAs by regulation")
    parser.add_argument("--prune", action="store_true",
                        help="delete the copies of the common miRNAs in the per-miRNA up/down folders")
    parser.add_argument("--root", type=Path, default=None, help="repository folder")
    args = parser.parse_args()
    root_dir = args.root if args.root else choose_base_dir()
    input_base = root_dir / "results" / "02-enrichment" / "01-raw-input-output" / "input"
    output_base = root_dir / "sequences" / "04-enrichment" / "00-stringdb-input"
    removed_file = output_base / "dedupe-removed-records.csv"
    if not output_base.is_dir() or not input_base.is_dir():
        print(f"Input or output folder not found:\n  {input_base}\n  {output_base}")
        sys.exit(1)

    removed_rows = read_csv(removed_file) if removed_file.exists() else []
    new_removed_rows = []
    report = []
    problems = []
    repeats = []  # (up/down FASTA, common FASTA, common txt) of the repeated miRNAs

    for species in SPECIES:
        manifest = read_csv(input_base / f"{species}-ids-manifest.csv")
        if not any(r["group"].startswith("per-mirna-common-") for r in manifest):
            print(f"{species}: the manifest has no per-mirna-common-up/down files. "
                  f"Run the 00-save-uniprot-ids scripts first")
            sys.exit(1)

        built = {"up": [], "down": []}  # regulation -> records of every per-miRNA file
        # ===== PER-miRNA FILES: copies of the up/down per-miRNA FASTA files ===== #
        for row in sorted((r for r in manifest if r["group"].startswith("per-mirna-common-")),
                          key=lambda r: (r["regulation"], r["microRNA"])):
            regulation, mirna = row["regulation"], row["microRNA"]
            rel_txt = Path(row["file"].replace(INPUT_PREFIX, ""))
            rel_fasta = rel_txt.with_suffix(".fasta")
            source = Path("per-mirna") / f"{species}-{regulation}-per-mirna" / f"{mirna}-uniprot-{species}-miranda.fasta"
            if (output_base / source).exists():
                records = read_fasta(output_base / source)
                (output_base / rel_fasta).parent.mkdir(parents=True, exist_ok=True)
                if (output_base / rel_fasta).exists():
                    same = [r["accession"] for r in read_fasta(output_base / rel_fasta)] == [r["accession"] for r in records]
                    if not same:
                        problems.append(f"{rel_fasta} differs from {source}")
                else:
                    shutil.copyfile(output_base / source, output_base / rel_fasta)
                repeats.append((source, rel_fasta, rel_txt.parent / f"{mirna}-uniprot-{species}-miranda.txt"))
            elif (output_base / rel_fasta).exists():
                records = read_fasta(output_base / rel_fasta)  # already built, no copy in up/down
            else:
                problems.append(f"{source} not found")
                print(f"  {species} {mirna}: source {source} not found")
                continue
            built[regulation].append(records)

            n_txt = len(read_ids(input_base / rel_txt))
            # the same miRNA in the old common folder (when it still exists)
            old = output_base / "per-mirna" / f"{species}-common-per-mirna" / f"{mirna}-uniprot-{species}-miranda.fasta"
            if old.exists():
                same = [r["accession"] for r in read_fasta(old)] == [r["accession"] for r in records]
                check = "same records as the old common-per-mirna file" if same else "DIFFERS FROM THE OLD common-per-mirna FILE"
            else:
                check = "old common-per-mirna file not found"
            if check.startswith("DIFFERS"):
                problems.append(f"{rel_fasta}: {check}")
            # removed records of the source file also belong to its copy
            if not any(r["file"] == str(rel_fasta) for r in removed_rows):
                new_removed_rows += [dict(r, file=str(rel_fasta)) for r in removed_rows
                                     if r["file"] == str(source) and r["removed"] == "True"]
            report.append({
                "species": species, "group": row["group"], "microRNA": mirna,
                "file": str(rel_fasta), "built_from": str(source), "n_source_files": 1,
                "n_txt_ids": n_txt, "n_records": len(records), "n_ids_collapsed": 0,
                "n_conflicts_same_accession_other_sequence": 0, "check": check,
            })

        # ===== POOLED FILES: common-up and common-down ===== #
        pooled = {}
        for regulation in ("up", "down"):
            group = f"common-{regulation}"
            rows = [r for r in manifest if r["group"] == group]
            if not rows:
                print(f"{species}: no {group} group in the manifest (no {regulation}-regulated "
                      f"common miRNA), no FASTA file")
                pooled[regulation] = []
                continue
            rel_txt = Path(rows[0]["file"].replace(INPUT_PREFIX, ""))
            rel_fasta = rel_txt.with_suffix(".fasta")
            records, conflicts = merge_records(built[regulation])
            write_fasta(output_base / rel_fasta, records)
            pooled[regulation] = records
            n_txt = len(read_ids(input_base / rel_txt))
            collapsed = n_txt - len(records)
            if collapsed < 0 or conflicts:
                problems.append(f"{rel_fasta}: {len(records)} records for {n_txt} ids, "
                                f"{len(conflicts)} accession(s) with different sequences")
            report.append({
                "species": species, "group": group, "microRNA": "ALL",
                "file": str(rel_fasta), "built_from": f"{len(built[regulation])} per-miRNA files",
                "n_source_files": len(built[regulation]), "n_txt_ids": n_txt,
                "n_records": len(records), "n_ids_collapsed": max(collapsed, 0),
                "n_conflicts_same_accession_other_sequence": len(conflicts),
                "check": "",
            })

        # ===== CHECK: common-up + common-down = common ===== #
        common_fasta = output_base / "common" / f"uniprot-{species}-miranda-common.fasta"
        if common_fasta.exists():
            expected = {r["accession"] for r in read_fasta(common_fasta)}
            got = {r["accession"] for rs in pooled.values() for r in rs}
            ok = expected == got
            text = (f"common-up + common-down have the {len(got)} records of the common file" if ok else
                    f"DIFFERS FROM THE COMMON FILE: {len(got - expected)} extra, {len(expected - got)} missing")
            print(f"{species}: {text}")
            if not ok:
                problems.append(f"{species}: {text}")
            for r in report:
                if r["species"] == species and r["microRNA"] == "ALL":
                    r["check"] = text

    # ===== REPEATED COPIES IN THE per-miRNA up/down FOLDERS ===== #
    n_pruned = 0
    for source, rel_fasta, common_txt in repeats:
        up_down_txt = input_base / "per-mirna" / Path(source).parent.name / common_txt.name
        identical = (output_base / source).read_bytes() == (output_base / rel_fasta).read_bytes()
        if not identical:
            problems.append(f"{source} is not identical to {rel_fasta}: not deleted")
            continue
        if args.prune:
            (output_base / source).unlink()
            if up_down_txt.exists():
                up_down_txt.unlink()
            n_pruned += 1
    if repeats and not args.prune:
        print(f"\n{len(repeats)} common miRNA file(s) are repeated in the per-miRNA up/down folders "
              f"(run with --prune to delete them)")
    elif repeats:
        print(f"\n{n_pruned} repeated common miRNA file(s) (FASTA and txt) deleted from the per-miRNA up/down folders")

    columns = ["species", "group", "microRNA", "file", "built_from", "n_source_files", "n_txt_ids",
               "n_records", "n_ids_collapsed", "n_conflicts_same_accession_other_sequence", "check"]
    with open(output_base / "split-common-fasta-report.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(report)
    if new_removed_rows:
        with open(removed_file, "a", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=REMOVED_COLUMNS)
            writer.writerows(new_removed_rows)

    # ===== PRINT ===== #
    print("\n" + "=" * 78)
    print(f"{'species':7} {'group':22} {'files':>5} {'txt ids':>8} {'records':>8} {'same entry':>10}")
    for species in SPECIES:
        for group in ("common-up", "common-down", "per-mirna-common-up", "per-mirna-common-down"):
            rows = [r for r in report if r["species"] == species and r["group"] == group]
            if not rows:
                print(f"{species:7} {group:22} {0:>5} {'-':>8} {'-':>8} {'-':>10}")
                continue
            print(f"{species:7} {group:22} {len(rows):>5} {sum(r['n_txt_ids'] for r in rows):>8} "
                  f"{sum(r['n_records'] for r in rows):>8} {sum(r['n_ids_collapsed'] for r in rows):>10}")
    print("=" * 78)
    print("('same entry' = ids of the txt file recovered as the same entry as another id; "
          "for the per-miRNA groups the numbers are the sum of the files)")
    print(f"\nFiles built: {len(report)}   problems: {len(problems)}")
    for p in problems:
        print(f"    {p}")
    print(f"Report: {output_base / 'split-common-fasta-report.csv'}")
    if problems:
        sys.exit(1)


if __name__ == "__main__":
    main()
