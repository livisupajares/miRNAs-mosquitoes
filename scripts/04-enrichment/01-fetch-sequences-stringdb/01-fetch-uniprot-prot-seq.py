# ~~~~~ FETCH UNIPROT PROTEIN SEQUENCES ~~~~~ #
# "miRNA" (miRNA targets) can also be replaced for any .txt file inside a
# directory that contains uniprotkb and/or uniparc ids.
# Check the created logs and the terminal output to see if some accession failed.

# Import dependencies
import csv
import logging
import os  # for manipulation of files
import platform
import sys
import time
from pathlib import Path

import requests
from tqdm import tqdm  # progress bars

# Configuration
root_dir = None


def choose_base_dir():
    global root_dir

    # Detect OS
    os_name = platform.system()
    print(f"OS detected: {os_name}")

    # Load files
    if os_name == "Darwin":
        root_dir = (
            Path.home()
            / "Documents"
            / "01-livs"
            / "14-programming"
            / "git"
            / "miRNAs-mosquitoes"
        )
    elif os_name == "Linux":
        root_dir = Path.home() / "livisu" / "git" / "miRNAs-mosquitoes"
    else:
        print(f"Unsupported OS: {os_name}")
        sys.exit(1)


# Let the program detect whether we are in my personal laptop or work computer
choose_base_dir()

# Input: the .txt files (one UniProtKB/UniParc id per line) written by
# scripts/04-enrichment/00-save-uniprot-ids/. Each group is a folder; every .txt
# file inside it is turned into one FASTA file with the same name.
input_base = root_dir / "results" / "02-enrichment" / "01-raw-input-output" / "input"

# Output: FASTA files to upload to the STRING web server. They are stored with
# the same folder structure as the input
output_base = root_dir / "sequences" / "04-enrichment" / "00-stringdb-input"

# Groups of the analysis (name: folder relative to input_base). The folders of
# the pooled groups (all, up, down, common, common-up, common-down) have one
# file per species (uniprot-aae-miranda-<group>.txt and
# uniprot-aal-miranda-<group>.txt). A species with no file for a group (for
# example no up-regulated common miRNA) has no file in that folder
GROUPS = {
    # i) all targets, whether they come from up- or down-regulated miRNAs
    "all": "all",
    # ii) all targets of up-regulated miRNAs
    "up": "up",
    # iii) all targets of down-regulated miRNAs
    "down": "down",
    # iv) all targets of the common miRNAs (top 5, no mismatches in the seed)
    "common": "common",
    # v) targets of the common miRNAs, divided by regulation
    "common-up": "common-up",
    "common-down": "common-down",
    # vi) per-miRNA targets of the common miRNAs, divided by regulation
    "per-mirna-common-up-aae": "per-mirna/aae-common-up-per-mirna",
    "per-mirna-common-up-aal": "per-mirna/aal-common-up-per-mirna",
    "per-mirna-common-down-aae": "per-mirna/aae-common-down-per-mirna",
    "per-mirna-common-down-aal": "per-mirna/aal-common-down-per-mirna",
    # vii) per-miRNA targets, divided in up- and down-regulated folders (the common
    # miRNAs are only in vi, not repeated here)
    "per-mirna-up-aae": "per-mirna/aae-up-per-mirna",
    "per-mirna-up-aal": "per-mirna/aal-up-per-mirna",
    "per-mirna-down-aae": "per-mirna/aae-down-per-mirna",
    "per-mirna-down-aal": "per-mirna/aal-down-per-mirna",
}

# JOBS: name -> (input directory, output directory)
JOBS = {name: (input_base / rel, output_base / rel) for name, rel in GROUPS.items()}

# Enriched ids that are missing from the eggNOG input. eggNOG-mapper was run
# ahead of time on ALL the targets of each species, so only the enriched ids
# that were not part of that run need their sequences. The ids are written by
# scripts/04-enrichment/03-egg-nog-annotations/03-uniprot-ids-txt.R
# (aae_missing_eggnog.txt, aal_missing_eggnog.txt). One FASTA file per .txt
# file is written, with the same name (missing_eggnog_ids.csv is ignored).
# This group is NOT run when no group is named: ask for it explicitly with
# `python 01-fetch-uniprot-prot-seq.py eggnog-missing`
EGGNOG_MISSING = "eggnog-missing"
JOBS[EGGNOG_MISSING] = (
    root_dir / "results" / "03-enrichment" / "05-eggnog-annotation" / "uniprot_ids_txt",
    root_dir / "sequences" / "04-enrichment" / "01-eggnog-input-missing",
)

# For unmapped KEGG IDs from taxonomic comparison, uncomment:
# JOBS["unmapped-kegg"] = (
#     root_dir / "results" / "03-taxonomic-comparison" / "02-unmapped_kegg_ids",
#     root_dir / "sequences" / "06-ppi",
# )

# Usage:
#   python 01-fetch-uniprot-prot-seq.py                    all the groups (not eggnog-missing)
#   python 01-fetch-uniprot-prot-seq.py eggnog-missing     the *_missing_eggnog.txt ids
#   python 01-fetch-uniprot-prot-seq.py up down            only those groups
#   python 01-fetch-uniprot-prot-seq.py --dry-run          only list the files and ids
#   python 01-fetch-uniprot-prot-seq.py eggnog-missing --retry
#                                                          only the ids that are not in the FASTA
#                                                          files yet (the ones that failed); the
#                                                          new sequences are appended
# Group names: see GROUPS above. A group whose folder does not exist or has no
# .txt files (a species with no common miRNA of a regulation) is skipped when all
# the groups are run, and is an error when it is named on the command line.
# The FASTA files of the common-up, common-down and per-miRNA common groups can
# also be built from the FASTA files already downloaded with
# 04-split-common-fasta-by-regulation.py, with no new download
args = [a for a in sys.argv[1:] if not a.startswith("--")]
dry_run = "--dry-run" in sys.argv[1:]
retry = "--retry" in sys.argv[1:]
unknown = [a for a in args if a not in JOBS]
if unknown:
    print(f"Unknown group(s): {', '.join(unknown)}. Choose from: {', '.join(JOBS)}")
    sys.exit(1)
selected_jobs = args if args else [j for j in JOBS if j != EGGNOG_MISSING]

# Base URL for UniProt REST API
base_url = "https://rest.uniprot.org/{database}/{acc}.fasta"


# Setup logger per miRNA
# This logger writes only ERROR+ to file, but shows INFO+ in console
def setup_logger(name, log_file, level=logging.ERROR):
    logger = logging.getLogger(name)
    logger.setLevel(logging.DEBUG)
    if logger.hasHandlers():
        logger.handlers.clear()

    # File handler: only errors
    fh = logging.FileHandler(log_file)
    fh.setLevel(logging.ERROR)
    fh_formatter = logging.Formatter("%(asctime)s | %(message)s", datefmt="%H:%M:%S")
    fh.setFormatter(fh_formatter)
    logger.addHandler(fh)

    # Console handler: info and above
    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch_formatter = logging.Formatter("%(levelname)s | %(message)s")
    ch.setFormatter(ch_formatter)
    logger.addHandler(ch)

    return logger


# Detect database type using regex
def get_database(acc):
    if acc.startswith("UPI") and len(acc) == 13:
        return "uniparc"
    else:
        return "uniprotkb"


# UniParc ids known from a table. The folder of the eggnog-missing group has
# missing_eggnog_ids.csv (written by 03-uniprot-ids-txt.R) with the UniParc id of
# every deleted accession. Using it avoids the UniProt ID mapping, which is slow,
# can time out and, when an accession has several UniParc entries (one per
# version), returns the first one, which can be an older version of the protein
def load_uniparc_hints(input_dir):
    hints = {}
    csv_file = Path(input_dir) / "missing_eggnog_ids.csv"
    if csv_file.is_file():
        with open(csv_file, newline="") as f:
            for row in csv.DictReader(f):
                if row.get("uniparc_id") not in (None, "", "NA"):
                    hints[row["id"]] = row["uniparc_id"]
    return hints


# Accessions (">tr|ACC|NAME") and UniParc ids (">UPI... status=active") already in a FASTA file
def read_fasta_ids(fasta_file):
    found = set()
    if os.path.isfile(fasta_file):
        with open(fasta_file) as f:
            for line in f:
                if line.startswith(">"):
                    first = line[1:].split()[0]
                    found.add(first.split("|")[1] if "|" in first else first)
    return found


# Load miRNA names and accessions from input files with deduplication
def load_miRNA_accessions(input_dir):
    miRNA_to_accessions = {}
    for filename in os.listdir(input_dir):
        if filename.endswith(".txt"):
            mirna_name = os.path.splitext(filename)[0]  # Remove .txt extension
            file_path = os.path.join(input_dir, filename)
            with open(file_path, "r") as f:
                accessions = list(
                    {line.strip() for line in f if line.strip()}
                )  # deduplicated
            miRNA_to_accessions[mirna_name] = accessions
    return miRNA_to_accessions


# Map UniProtKB ID to UniParc ID using UniProt's ID Mapping Rest API
def map_to_uniparc(uniprot_id, logger, timeout=15, max_polls=30, poll_delay=2):
    # Define headers to ensure proper content negotiation
    headers = {"Accept": "application/json"}

    try:
        # Submit the ID mapping job
        submit_url = "https://rest.uniprot.org/idmapping/run"
        params = {"from": "UniProtKB_AC-ID", "to": "UniParc", "ids": uniprot_id}

        res = requests.post(
            submit_url,
            params=params,
            headers=headers,  # ← Critical: tells server we want JSON
            timeout=timeout,
        )
        res.raise_for_status()  # Raises HTTPError for 4xx/5xx status codes
        job_id = res.json()["jobId"]

    except requests.exceptions.Timeout:
        logger.error(f"Request to start ID mapping timed out for {uniprot_id}")
        return None
    except requests.exceptions.HTTPError as e:
        logger.error(f"Failed to create job for {uniprot_id}: {e}")
        if e.response.status_code == 400:
            logger.error(f"Check if '{uniprot_id}' is a valid UniProt ID.")
        return None
    except requests.exceptions.RequestException as e:
        logger.error(
            f"Request failed when starting ID mapping job for {uniprot_id}: {e}"
        )
        return None
    except Exception as e:
        logger.error(f"Unexpected error mapping {uniprot_id}: {e}")
        return None

    # Poll for results
    result_url = f"https://rest.uniprot.org/idmapping/results/{job_id}"  # Clean URL

    for i in range(max_polls):
        time.sleep(poll_delay)
        try:
            res = requests.get(result_url, headers=headers, timeout=timeout)
            # Handle 404: job not ready yet
            if res.status_code == 404:
                continue  # Try again
            # Raise for other bad statuses (500, etc.)
            res.raise_for_status()
        except requests.exceptions.Timeout:
            logger.error(f"Poll {i+1}/{max_polls} timed out {uniprot_id}")
            continue
        except requests.exceptions.ConnectionError:
            logger.error(
                f"Connection error during poll {i+1}/{max_polls} for {uniprot_id}"
            )
            continue
        except requests.exceptions.RequestException as e:
            logger.error(
                f"Request failed during poll {i+1}/{max_polls} for {uniprot_id}: {e}"
            )
            continue

        # If we get here, we have a valid 200 response
        try:
            data = res.json()
        except requests.exceptions.JSONDecodeError:
            logger.error(
                f"Invalid JSON received in poll {i+1}/{max_polls} for {uniprot_id}"
            )
            continue

        # Check if we have results
        if "results" in data and len(data["results"]) > 0:
            result_item = data["results"][0]
            to_field = result_item["to"]
            if isinstance(to_field, dict):
                uniparc_id = to_field["id"]
            elif isinstance(to_field, str):
                uniparc_id = to_field
            else:
                logger.error(f"Unknown format for 'to' field: {to_field}")
                return None
            return uniparc_id
        else:
            logger.error(f"No UniParc mapping found for {uniprot_id}")
            return None

    # End of polling loop
    logger.error(f"Max polling attempts ({max_polls}) reached for {uniprot_id}")
    return None


# Function to fetch and save a UniProt sequence
def fetch_and_save_sequence(acc, logger, uniparc_id=None):
    database = get_database(acc)
    url = base_url.format(database=database, acc=acc)
    headers = {"User-Agent": "miRNA-fetcher/1.0 (Python Script)"}
    reason = "Unknown error"

    # UniParc id known from the table: fetch that entry directly
    if uniparc_id:
        uniparc_url = base_url.format(database="uniparc", acc=uniparc_id)
        for attempt in range(3):
            try:
                response = requests.get(uniparc_url, headers=headers, timeout=10)
                fasta_content = response.text.strip()
                if response.status_code == 200 and fasta_content.startswith(">") and "\n" in fasta_content:
                    return fasta_content, "Success (UniParc id from table)"
                logger.info(f"Attempt {attempt+1}/3: HTTP {response.status_code} for {acc} ({uniparc_id})")
            except Exception as e:
                logger.error(f"Attempt {attempt+1}/3: {type(e).__name__} for {acc} ({uniparc_id})")
            time.sleep(2)
        logger.info(f"UniParc id {uniparc_id} of {acc} failed, trying the usual route")

    for attempt in range(3):
        try:
            response = requests.get(
                url, headers=headers, timeout=10, allow_redirects=True
            )
            if response.status_code == 200:
                fasta_content = response.text.strip()
                if fasta_content.startswith(">") and "\n" in fasta_content:
                    return fasta_content, "Success"
                else:
                    reason = "Invalid FASTA content"
            elif response.status_code == 404:
                reason = f"HTTP 404 Not Found ({database})"
            elif response.status_code == 429:
                reason = "Rate limit"
            else:
                reason = f"HTTP {response.status_code}"
            logger.info(f"Attempt {attempt+1}/3: {reason} for {acc}")
            time.sleep(2)
        except Exception as e:
            reason = f"{type(e).__name__}"
            logger.error(f"Attempt {attempt+1}/3: {reason} for {acc}")
            time.sleep(2)

    # Only one fallback attempt
    logger.info(f"--- FAILED: {acc} ---")
    logger.info(f"Attempting to map {acc} to UniParc...")
    uniparc_id = map_to_uniparc(acc, logger)

    if uniparc_id:
        logger.info(f"Mapped {acc} → {uniparc_id}")
        url = base_url.format(database="uniparc", acc=uniparc_id)
        try:
            response = requests.get(url, headers=headers, timeout=10)
            if response.status_code == 200:
                fasta_content = response.text.strip()
                if fasta_content.startswith(">") and "\n" in fasta_content:
                    logger.info(f"SUCCESS: Retrieved from UniParc for {uniparc_id}")
                    return fasta_content, "Success (via UniParc)"
        except Exception as e:
            logger.error(f"Failed retrieving from UniParc: {e}")
    else:
        reason = "UniParc mapping failed"

    logger.error(f"FAILED TO FETCH {acc} AFTER ALL ATTEMPTS\n")
    return None, reason


# Fetch every accession only once: the same protein is a target of several
# miRNAs and groups (a result is kept in memory for the next files)
fetch_cache = {}


def fetch_cached(acc, logger, uniparc_id=None):
    if acc in fetch_cache:
        return fetch_cache[acc], True
    fetch_cache[acc] = fetch_and_save_sequence(acc, logger, uniparc_id)
    return fetch_cache[acc], False


# Process the files of one group (folder)
def run_job(job_name, input_dir, output_dir, failed_summary):
    log_directory = os.path.join(output_dir, "logs")
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(log_directory, exist_ok=True)

    miRNA_to_accessions = load_miRNA_accessions(input_dir)
    uniparc_hints = load_uniparc_hints(input_dir)
    print(f"\n##### Group {job_name}: {len(miRNA_to_accessions)} file(s) #####")

    # Process each miRNA group
    for mirna, accessions in miRNA_to_accessions.items():
        fasta_filename = os.path.join(output_dir, f"{mirna}.fasta")

        # --retry: only the ids that are not in the FASTA file yet
        if retry:
            already = read_fasta_ids(fasta_filename)
            accessions = [
                a for a in accessions
                if a not in already and uniparc_hints.get(a) not in already
            ]
            if not accessions:
                print(f"\n{mirna}: every id is already in {fasta_filename}")
                continue
        print(f"\nProcessing {mirna} ({len(accessions)} accessions)")

        log_file = os.path.join(log_directory, f"log_{mirna}.log")
        logger = setup_logger(f"logger_{job_name}_{mirna}", log_file)

        # Collect all FASTA sequences for the current miRNA
        fasta_sequences = []
        failed_for_mirna = []  # Track accessions that completely failed

        for acc in tqdm(accessions, desc=f"Fetching {mirna}", total=len(accessions)):
            (fasta_content, failure_reason), was_cached = fetch_cached(
                acc, logger, uniparc_hints.get(acc)
            )
            if fasta_content:
                fasta_sequences.append(fasta_content)
            else:
                # Only mark as "completely failed" if we tried everything
                failed_for_mirna.append(acc)
            if not was_cached:
                time.sleep(0.25)  # Rate limiting so they don't flag your IP

        # Save all sequences for the current miRNA into one FASTA file
        if fasta_sequences:
            # --retry adds the new sequences to the existing file
            mode = "a" if retry and os.path.isfile(fasta_filename) else "w"
            with open(fasta_filename, mode) as f:
                if mode == "a":
                    f.write("\n")
                f.write(
                    "\n".join(fasta_sequences)
                )  # Combine all sequences into one file
            print(
                f"Saved {len(fasta_sequences)} sequences for {mirna} to {fasta_filename}"
            )
        else:
            print(f"No valid sequences found for {mirna}")

        # Every id must be either in the FASTA file or in the failures
        if len(fasta_sequences) + len(failed_for_mirna) != len(accessions):
            print(
                f"WARNING: {mirna} has {len(accessions)} ids but "
                f"{len(fasta_sequences)} sequences and {len(failed_for_mirna)} failures"
            )

        # Save failures for THIS txt file before moving to next
        if failed_for_mirna:
            failed_summary[f"{job_name}/{mirna}"] = failed_for_mirna


# Main execution
if __name__ == "__main__":
    # Check the input folders before fetching anything
    skipped = []
    for job_name in list(selected_jobs):
        input_dir, output_dir = JOBS[job_name]
        txt_files = (
            sorted(p for p in os.listdir(input_dir) if p.endswith(".txt"))
            if input_dir.is_dir()
            else []
        )
        if not txt_files:
            if args:  # named on the command line: it must exist
                print(f"No .txt files in {input_dir}")
                sys.exit(1)
            skipped.append(job_name)
            selected_jobs.remove(job_name)
            continue
        if dry_run:
            n_ids = sum(
                len({l.strip() for l in open(input_dir / p) if l.strip()})
                for p in txt_files
            )
            print(
                f"{job_name}: {len(txt_files)} file(s), {n_ids} ids\n"
                f"    {input_dir}\n -> {output_dir}"
            )
    if skipped:
        print(f"Skipped (no folder or no .txt files): {', '.join(skipped)}")
    if not selected_jobs:
        print("No group to fetch")
        sys.exit(1)
    if dry_run:
        sys.exit(0)

    # To store final list of completely failed accessions per file
    failed_summary = {}

    for job_name in selected_jobs:
        input_dir, output_dir = JOBS[job_name]
        run_job(job_name, input_dir, output_dir, failed_summary)

    print("\nScript completed successfully.")

    # =================== FINAL SUMMARY ===================
    print("\n" + "=" * 60)
    print("            FINAL FAILURE SUMMARY")
    print("=" * 60)

    if not failed_summary:
        print("All accessions were successfully fetched! No failures.")
    else:
        total_failed = sum(len(acc_list) for acc_list in failed_summary.values())
        print(
            f"{total_failed} accession(s) failed across {len(failed_summary)} file(s):\n"
        )

        for mirna, failed_accs in failed_summary.items():
            print(f"{mirna} ({len(failed_accs)} failure(s)):")
            # Deduplicate and show up to 10, then summarize
            unique_failed = sorted(set(failed_accs))
            for acc in unique_failed[:10]:
                print(f"    • {acc}")
            if len(unique_failed) > 10:
                print(f"    ... and {len(unique_failed) - 10} more")
            print()

        print(
            "Full error details are logged in the logs/ folder of each output directory."
        )
    print("=" * 60)
    print("Script completed successfully.")
