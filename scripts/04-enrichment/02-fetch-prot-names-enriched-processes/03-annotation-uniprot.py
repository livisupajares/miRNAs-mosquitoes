# ~~~~~~ ANNOTATE ENRICHED PROTEINS: UniProtKB + VectorBase ~~~~~~~~~~
# Input (results/03-enrichment/04-enrich-full-anotation/), made by
# 02-prots-enriched-process.R:
#   full-expanded-all-stringdb.csv        immune-expanded-all-stringdb.csv
#   full-expanded-per-mirna-stringdb.csv  immune-expanded-per-mirna-stringdb.csv
#
# `matching_proteins_id_network` holds the UniProt ids that STRING gave. Every
# distinct id is looked up ONCE (the immune tables are subsets of the full
# tables) and the result is copied to every row that has the id.
#
# 1. UniProtKB REST (https://rest.uniprot.org/uniprotkb/<id>) adds:
#      protein_name, gene_primary, cc_function, go_p (GO Biological Process),
#      uniprot_keywords (UniProt field `keyword`, joined with "; "),
#      cc_similarity (UniProt "Sequence similarities", e.g. "Belongs to the ... family"),
#      go_f (GO Molecular Function)
#    Entries that UniProt marks as inactive ("moved to UniParc") are handled
#    here, so no other script is needed:
#      uniprot_status      active | inactive_<reason> (inactive_deleted,
#                          inactive_merged, ...) | not_found
#      uniparc_id          UPI... that UniProt reports for an inactive entry
#      uniprot_id_current  the accession that was annotated: the entry itself,
#                          or the single entry an inactive one was merged into.
#                          If UniProt reports several successors (demerged) they
#                          are listed here but the annotation columns stay NA.
#    Deleted entries only exist in UniParc: see 1b.
#
# 1b. UniParc, only for ids UniProtKB deleted (uniprot_status inactive_*) that
#    UniProtKB could not annotate through a successor. Three requests per id
#    (the ones the UniParc web page makes; see UNIPARC_URL below):
#      prot_name_uniprot   protein name imported from the source database
#      interpro_uniprot    names of all InterPro entries hit by the sequence
#      go_f / go_p         the PREDICTED keywords of category Molecular function /
#                          Biological process (ARBA, PIRNR ... automatic annotation)
#      uniprot_keywords    all predicted keywords
#      cc_similarity       predicted "Belongs to the ... family" (PIRNR/ARBA)
#      annotation_from_uniparc   "yes" when the values above came from UniParc,
#                          so predicted values can be told from UniProtKB's own
#    Cached in cache/uniparc.json. --no-uniparc skips this step.
#
# 2. VectorBase web service (needs your personal API key, see below) searches the
#    id and adds:
#      annotation_vb            "Product Description"
#      gene_name_or_symbol_vb   "Gene Name or Symbol"
#    Same requests as vectorbase.org (copied from your browser): the ids are saved
#    as a list (POST /users/current/datasets -> {"id": N}), then
#    POST .../record-types/transcript/searches/GeneByLocusTag/reports/standard
#    with ds_gene_ids = N. Ids are sent in batches (--vb-batch-size, default 100)
#    and every result row is tied back to the id you sent by its `input_id`.
#    Each batch leaves one small saved list in your VectorBase account.
#    If the search returns more than one different value, the next ones go to
#    annotation_vb_2, annotation_vb_3, ... (same for gene_name_or_symbol_vb_2,
#    ...). The columns _2, _3 only exist if some protein needs them. No value =
#    "NA".
#
# The `annotation` column made by STRING is renamed to `annotation_string`.
#
# Output (same folder as before, output_uniprot_annotation/):
#   <input name>_annotated.csv         the four input tables + new columns
#   protein-annotation-lookup.csv      one row per distinct id with everything
#   cache/                             answers already received (JSON). A run
#                                      that stops can be started again and only
#                                      asks for what is missing. Delete the
#                                      folder to ask everything again.
# Logs: logs_annotation/log_annotation.log (errors only, new file each run).
#
# ~~~~ VectorBase API key ~~~~
# Never write the key in this file. It is read from the environment variable
# VEUPATHDB_API_KEY and sent only as the header "Authorization: Bearer <key>"
# (as in https://vectorbase.org/vectorbase/app/static-content/content/VectorBase/webServices.html).
# VectorBase's documentation gives no numeric rate limit, so the script is
# conservative: one request at a time (2 per batch), --vb-delay seconds (default 1) between
# requests, it waits as long as the server asks (Retry-After) after HTTP 429 or
# 503, it never retries a 401/403 (wrong or missing key) and it stops at the
# first 400/404/422 (wrong request, nothing to gain from repeating it).
#
# Usage (from anywhere):
#   python 03-annotation-uniprot.py --check-vectorbase   check the VectorBase request on
#                                                        two proteins and print what the
#                                                        server says; nothing is written
#   python 03-annotation-uniprot.py --limit 20           try with the first 20 ids
#   python 03-annotation-uniprot.py                      everything
#   python 03-annotation-uniprot.py --no-vectorbase      UniProt only
#   python 03-annotation-uniprot.py --vb-delay 2         slower VectorBase requests

import argparse
import json
import logging
import os
import platform
import sys
import time
from pathlib import Path

import pandas as pd
import requests
from tqdm import tqdm

# ============================ SETTINGS ============================ #
ID_COLUMN = "matching_proteins_id_network"
MISSING = {"", "NA"}  # write_csv() in R writes empty cells as "NA"

INPUT_NAMES = [
    "full-expanded-all-stringdb.csv",
    "full-expanded-per-mirna-stringdb.csv",
    "immune-expanded-all-stringdb.csv",
    "immune-expanded-per-mirna-stringdb.csv",
]

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb"
UNIPROT_DELAY = 0.25  # seconds between UniProt requests (as in the old script)
UNIPROT_COLS = ["protein_name", "gene_primary", "cc_function", "go_p", "go_f", "uniprot_keywords", "cc_similarity"]
UNIPROT_STATUS_COLS = ["uniprot_status", "uniparc_id", "uniprot_id_current"]
# Entries UniProtKB deleted still exist in UniParc. The UniParc page gets its data
# from three requests (copied from the browser's Network tab, Firefox):
UNIPARC_URL = "https://rest.uniprot.org/uniparc"
PRECOMPUTED_URL = "https://rest.uniprot.org/uniprotkb/precomputed"
#   GET {UNIPARC_URL}/<UPI>/databases?id=<accession>&includeSources=true
#        -> results[].proteinName (the "Imported" name), organism.taxonId
#   GET {PRECOMPUTED_URL}/<UPI>/<taxid>      predicted annotation (ARBA, PIRNR ...)
#        -> keywords[].name / .category ("Molecular function", "Biological process", ...)
#   GET {UNIPARC_URL}/<UPI>/light
#        -> sequenceFeatures[].interproGroup.name
UNIPARC_COLS = ["prot_name_uniprot", "interpro_uniprot", "annotation_from_uniparc"]

VB_BASE_URL = "https://vectorbase.org/vectorbase/service"
VB_API_KEY_VARIABLE = "VEUPATHDB_API_KEY"
# The request is the one vectorbase.org builds in "Build a web service URL from
# this search" (POST, Standard JSON report), copied from your own web page:
#   POST {VB_BASE_URL}/record-types/transcript/searches/GeneByLocusTag/reports/standard
VB_RECORD_TYPE = "transcript"  # gene searches use the record type "transcript"
VB_SEARCH = "GeneByLocusTag"
VB_ID_PARAM = "ds_gene_ids"
VB_WDK_WEIGHT = 10
# gene_product = "Product Description", gene_name = "Gene Name or Symbol",
# input_id = "Input ID" (the id that was searched), primary_key = transcript id
VB_ATTRIBUTES = ["primary_key", "organism", "gene_product", "input_id", "dataset_order", "gene_name"]
# GeneByLocusTag does not take ids: it takes the NUMBER of a saved list of ids
# ("Dataset ID"). vectorbase.org makes that list with this request (copied from
# the browser's Network tab) and answers {"id": 223953133}:
VB_DATASET_PATH = "/users/current/datasets"
VB_BATCH_SIZE = 100  # ids per saved list / search
VB_PRODUCT_ATTR = "gene_product"
VB_GENE_ATTR = "gene_name"
# Test proteins, checked by hand on vectorbase.org (GeneByLocusTag with a list of
# these two UniProt ids): J9HFC1 -> gene AAEL019922, Q16G45 -> gene AAEL014526.
VB_TEST = {"J9HFC1": "AAEL019922", "Q16G45": "AAEL014526"}


# ============================ FOLDERS ============================ #
def choose_base_dir():
    os_name = platform.system()
    print(f"OS detected: {os_name}")
    if os_name == "Darwin":
        root = Path.home() / "Documents" / "01-livs" / "14-programming" / "git"
    elif os_name == "Linux":
        root = Path.home() / "livisu" / "git"
    else:
        print(f"Unsupported OS: {os_name}")
        sys.exit(1)
    return root / "miRNAs-mosquitoes" / "results" / "03-enrichment" / "04-enrich-full-anotation"


def setup_logger(name, log_file):
    """INFO+ to console, ERROR+ to file (the file is new each run)."""
    logger = logging.getLogger(name)
    logger.setLevel(logging.DEBUG)
    if logger.hasHandlers():
        logger.handlers.clear()

    fh = logging.FileHandler(log_file, mode="w")
    fh.setLevel(logging.ERROR)
    fh.setFormatter(logging.Formatter("%(asctime)s | %(message)s", datefmt="%H:%M:%S"))
    logger.addHandler(fh)

    # tqdm.write prints above the progress bar instead of breaking it
    class TqdmHandler(logging.StreamHandler):
        def emit(self, record):
            try:
                tqdm.write(self.format(record), file=sys.stderr)
            except Exception:
                self.handleError(record)

    ch = TqdmHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter("%(levelname)s | %(message)s"))
    logger.addHandler(ch)
    return logger


# ============================ CACHE ============================ #
def load_cache(path):
    if path.exists():
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    return {}


def save_cache(cache, path):
    tmp = path.with_suffix(".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(cache, f, ensure_ascii=False)
    tmp.replace(path)  # a stop in the middle never leaves a broken cache


def uniprot_record_is_stale(record):
    """Cached before cc_similarity existed. Only entries that have annotation can
    have a value; deleted ones simply get NA."""
    return "cc_similarity" not in record and (
        record.get("uniprot_status") == "active" or not is_missing(record.get("protein_name", "NA"))
    )


def is_missing(value):
    return value is None or str(value).strip() in MISSING


# ============================ UNIPROT ============================ #
def similarity_text(comments):
    """"Belongs to the ... family" comments (commentType SIMILARITY), same layout in
    UniProtKB entries and in UniParc's predicted annotation."""
    values = [t.get("value") for c in comments if c.get("commentType") == "SIMILARITY"
              for t in c.get("texts", []) if t.get("value")]
    return "; ".join(dict.fromkeys(values)) if values else "NA"


def parse_uniprot_response(data: dict) -> dict:
    result = {col: "NA" for col in UNIPROT_COLS}

    # === protein_name ===
    try:
        pdesc = data.get("proteinDescription", {})
        rec_name = pdesc.get("recommendedName", {})
        full_name = rec_name.get("fullName", {}).get("value")
        if not full_name:
            alt_names = pdesc.get("alternativeNames", [])
            if alt_names:
                full_name = alt_names[0].get("fullName", {}).get("value")
        result["protein_name"] = full_name if full_name else "NA"
    except Exception:
        pass

    # === gene_primary ===
    try:
        genes = data.get("genes", [])
        if genes and "geneName" in genes[0]:
            gene_val = genes[0]["geneName"].get("value")
            result["gene_primary"] = gene_val if gene_val else "NA"
    except Exception:
        pass

    # === cc_function ===
    try:
        comments = data.get("comments", [])
        func_comment = next(
            (c for c in comments if c.get("commentType") == "FUNCTION"), None
        )
        if func_comment and "texts" in func_comment and func_comment["texts"]:
            func_text = func_comment["texts"][0].get("value")
            result["cc_function"] = func_text if func_text else "NA"
    except Exception:
        pass

    # === GO terms (P and F) ===
    try:
        xrefs = data.get("uniProtKBCrossReferences", [])
        go_refs = [x for x in xrefs if x.get("database") == "GO"]
        p_terms = []
        f_terms = []
        for ref in go_refs:
            for prop in ref.get("properties", []):
                if prop.get("key") == "GoTerm":
                    term = prop.get("value", "")
                    if term.startswith("P:"):
                        p_terms.append(term[2:])
                    elif term.startswith("F:"):
                        f_terms.append(term[2:])
        result["go_p"] = "; ".join(p_terms) if p_terms else "NA"
        result["go_f"] = "; ".join(f_terms) if f_terms else "NA"
    except Exception:
        pass

    # === uniprot_keywords (UniProt field "keyword", column "Keywords") ===
    try:
        names = [k.get("name") for k in data.get("keywords", []) if k.get("name")]
        result["uniprot_keywords"] = "; ".join(names) if names else "NA"
    except Exception:
        pass

    # === cc_similarity (UniProt field "Sequence similarities") ===
    result["cc_similarity"] = similarity_text(data.get("comments", []))

    return result


UNIPROT_PACE = {"delay": UNIPROT_DELAY}  # grows after a 429, shrinks again while all goes well


def rest_get(session, url, params, label, logger, max_429=6, max_5xx=3):
    """Returns ("ok", json) | ("not_found", None) | ("error", None).
    "error" = a problem that may go away (not cached, tried again next run).
    429: waits for the Retry-After the server sends (else 5, 10, 20 ... s, at most 120)
    and slows the whole run down. 5xx: 3 tries, 5, 10, 20 s apart."""
    n_429 = n_5xx = 0
    while True:
        try:
            response = session.get(url, params=params, timeout=60)
            code = response.status_code
            if code == 200:
                return "ok", response.json()
            if code == 404:
                return "not_found", None
            if code == 429 or code >= 500:
                if code == 429:
                    n_429 += 1
                    if n_429 > max_429:
                        logger.error(f"HTTP 429 for {label}: giving up on it for now")
                        return "error", None
                    UNIPROT_PACE["delay"] = min(UNIPROT_PACE["delay"] * 2, 4.0)
                    attempt = n_429
                else:
                    n_5xx += 1
                    if n_5xx > max_5xx:
                        logger.error(f"HTTP {code} for {label}")
                        return "error", None
                    attempt = n_5xx
                try:
                    wait = float(response.headers.get("Retry-After"))
                except (TypeError, ValueError):
                    wait = min(5 * 2 ** (attempt - 1), 120)
                logger.info(f"HTTP {code} for {label}, waiting {wait:.0f}s (request pace now {UNIPROT_PACE['delay']:.2f}s)")
                time.sleep(wait)
                continue
            logger.error(f"HTTP {code} for {label}")
            return "error", None
        except Exception as e:
            n_5xx += 1
            logger.error(f"Error fetching {label} (attempt {n_5xx}): {e}")
            if n_5xx > max_5xx:
                return "error", None
            time.sleep(5 * n_5xx)


def uniprot_get(session, uniprot_id, logger):
    return rest_get(session, f"{UNIPROT_URL}/{uniprot_id}",
                    {"fields": "protein_name,gene_primary,cc_function,go_p,go_f,keyword,cc_similarity"}, uniprot_id, logger)


def fetch_uniprot_record(session, uniprot_id, logger, depth=0):
    """Annotation + status of one id. None if UniProt could not be asked."""
    kind, data = uniprot_get(session, uniprot_id, logger)
    if kind == "error":
        return None

    record = {col: "NA" for col in UNIPROT_COLS}
    record.update(uniprot_status="not_found", uniparc_id="NA", uniprot_id_current="NA")
    if kind == "not_found":
        return record

    if data.get("entryType") == "Inactive":
        reason = data.get("inactiveReason") or {}
        reason_type = (reason.get("inactiveReasonType") or "unknown").lower()
        successors = reason.get("mergeDemergeTo") or []
        record["uniprot_status"] = f"inactive_{reason_type}"
        record["uniparc_id"] = (data.get("extraAttributes") or {}).get("uniParcId") or "NA"
        if successors:
            record["uniprot_id_current"] = ";".join(successors)
            # Only one successor is unambiguous; several = demerged: leave NA.
            if len(successors) == 1 and depth < 2:
                time.sleep(UNIPROT_PACE["delay"])
                successor = fetch_uniprot_record(session, successors[0], logger, depth + 1)
                if successor is None:
                    return None
                if successor["uniprot_status"] == "active":
                    for col in UNIPROT_COLS:
                        record[col] = successor[col]
        return record

    if "primaryAccession" in data:
        record.update(parse_uniprot_response(data))
        record["uniprot_status"] = "active"
        record["uniprot_id_current"] = data["primaryAccession"]
        return record

    logger.error(f"No primaryAccession in response for {uniprot_id}")
    return None


def run_uniprot(ids, cache, cache_path, logger):
    session = requests.Session()
    session.headers.update(
        {"accept": "application/json", "User-Agent": "miRNA-annotation-fetcher/1.0 (Python Script)"}
    )
    todo = [i for i in ids if i not in cache or uniprot_record_is_stale(cache[i])]
    logger.info(f"UniProt: {len(ids)} ids, {len(ids) - len(todo)} already in cache, {len(todo)} to ask")
    # the bar counts ALL ids, so a resumed run starts where it stopped
    bar = tqdm(total=len(ids), initial=len(ids) - len(todo), desc="UniProt    ",
               unit="id", dynamic_ncols=True, file=sys.stderr)
    try:
        failures_in_a_row = 0
        for n, uid in enumerate(todo, start=1):
            bar.set_postfix_str(uid, refresh=False)
            record = fetch_uniprot_record(session, uid, logger)
            if record is not None:
                cache[uid] = record
                failures_in_a_row = 0
                # all well: go back towards the normal pace, slowly
                UNIPROT_PACE["delay"] = max(UNIPROT_DELAY, UNIPROT_PACE["delay"] * 0.98)
            else:
                failures_in_a_row += 1
            bar.update(1)
            if failures_in_a_row >= 5:
                # UniProt is not answering (the HTTP 500 block in your log): stop
                # instead of hammering it; everything so far is saved.
                logger.error("UniProt: 5 ids in a row without an answer. Stopping this part; "
                             "run the script again later and it continues where it stopped.")
                break
            time.sleep(UNIPROT_PACE["delay"])
            if n % 100 == 0:
                save_cache(cache, cache_path)
    finally:
        bar.close()
        save_cache(cache, cache_path)
    unresolved = [i for i in ids if i not in cache or uniprot_record_is_stale(cache[i])]
    if unresolved:
        logger.error(f"UniProt: no answer for {len(unresolved)} ids (run again to retry): {unresolved[:20]}")
    return unresolved


# ============================ UNIPARC ============================ #
def needs_uniparc(record):
    """Deleted/moved entries that UniProtKB itself could not annotate (not even
    through a single successor) and that have a UniParc id."""
    return (
        record.get("uniprot_status", "").startswith("inactive")
        and not is_missing(record.get("uniparc_id", "NA"))
        and all(is_missing(record.get(c, "NA")) for c in ("protein_name", "go_p", "go_f", "uniprot_keywords", "cc_similarity"))
    )


def join_unique(values):
    seen = []
    for v in values:
        if v and v not in seen:
            seen.append(v)
    return "; ".join(seen) if seen else "NA"


def fetch_uniparc_record(session, uniprot_id, upi, logger):
    """Annotation of one deleted entry from UniParc. None if UniProt could not be asked
    (nothing is cached then). A 404 means "nothing there" and is cached as NA."""
    result = {c: "NA" for c in ("prot_name_uniprot", "interpro_uniprot", "kw_mf", "kw_bp", "kw_all", "similarity")}

    # 1. the imported protein name, and the taxon of this entry
    kind, data = rest_get(session, f"{UNIPARC_URL}/{upi}/databases",
                          {"id": uniprot_id, "includeSources": "true"}, f"{uniprot_id} (databases)", logger)
    if kind == "error":
        return None
    taxid = None
    if kind == "ok":
        for r in data.get("results", []):
            if r.get("id") == uniprot_id:
                if r.get("proteinName"):
                    result["prot_name_uniprot"] = r["proteinName"]
                taxid = (r.get("organism") or {}).get("taxonId")
                break
    time.sleep(UNIPROT_PACE["delay"])

    # 2. InterPro names of the sequence's domain/family hits
    kind, light = rest_get(session, f"{UNIPARC_URL}/{upi}/light", None, f"{upi} (light)", logger)
    if kind == "error":
        return None
    if kind == "ok":
        result["interpro_uniprot"] = join_unique(
            (f.get("interproGroup") or {}).get("name") for f in light.get("sequenceFeatures", [])
        )
        if taxid is None:  # only when there is no doubt about the taxon
            taxons = {t.get("commonTaxonId") for t in light.get("commonTaxons", [])}
            if len(taxons) == 1:
                taxid = taxons.pop()
    time.sleep(UNIPROT_PACE["delay"])

    # 3. predicted keywords
    if taxid is not None:
        kind, pre = rest_get(session, f"{PRECOMPUTED_URL}/{upi}/{taxid}", None, f"{upi}/{taxid} (predicted)", logger)
        if kind == "error":
            return None
        if kind == "ok":
            kws = pre.get("keywords", [])
            result["kw_mf"] = join_unique(k.get("name") for k in kws if k.get("category") == "Molecular function")
            result["kw_bp"] = join_unique(k.get("name") for k in kws if k.get("category") == "Biological process")
            result["kw_all"] = join_unique(k.get("name") for k in kws)
            result["similarity"] = similarity_text(pre.get("comments", []))
        time.sleep(UNIPROT_PACE["delay"])
    return result


def run_uniparc(ids, uniprot_cache, cache, cache_path, logger):
    wanted = [i for i in ids if i in uniprot_cache and needs_uniparc(uniprot_cache[i])]
    todo = [i for i in wanted if i not in cache]
    logger.info(f"UniParc: {len(wanted)} deleted ids to annotate, {len(wanted) - len(todo)} already in cache, {len(todo)} to ask")
    if not todo:
        return []
    session = requests.Session()
    session.headers.update(
        {"accept": "application/json", "User-Agent": "miRNA-annotation-fetcher/1.0 (Python Script)"}
    )
    bar = tqdm(total=len(wanted), initial=len(wanted) - len(todo), desc="UniParc    ",
               unit="id", dynamic_ncols=True, file=sys.stderr)
    try:
        failures_in_a_row = 0
        for n, uid in enumerate(todo, start=1):
            bar.set_postfix_str(uid, refresh=False)
            record = fetch_uniparc_record(session, uid, uniprot_cache[uid]["uniparc_id"], logger)
            if record is not None:
                cache[uid] = record
                failures_in_a_row = 0
                UNIPROT_PACE["delay"] = max(UNIPROT_DELAY, UNIPROT_PACE["delay"] * 0.98)
            else:
                failures_in_a_row += 1
            bar.update(1)
            if failures_in_a_row >= 5:
                logger.error("UniParc: 5 ids in a row without an answer. Stopping this part; "
                             "run the script again later and it continues where it stopped.")
                break
            if n % 50 == 0:
                save_cache(cache, cache_path)
    finally:
        bar.close()
        save_cache(cache, cache_path)
    unresolved = [i for i in wanted if i not in cache]
    if unresolved:
        logger.error(f"UniParc: no answer for {len(unresolved)} ids (run again to retry): {unresolved[:20]}")
    return unresolved


# ============================ VECTORBASE ============================ #
class VectorBaseConfigError(Exception):
    """The request itself is wrong (or the key): repeating it does not help."""


class VectorBase:
    def __init__(self, api_key, base_url, delay, logger):
        self.base_url = base_url.rstrip("/")
        self.delay = delay
        self.logger = logger
        self._last_request = 0.0
        self.session = requests.Session()
        # The key only lives in this header; it is never printed or logged.
        self.session.headers.update(
            {
                "Authorization": f"Bearer {api_key}",
                "Accept": "application/json",
                "User-Agent": "miRNA-annotation-fetcher/1.0 (Python Script)",
            }
        )

    def _post(self, path, body, max_retries=3):
        """POST (JSON body) with pacing. Returns the response, or None after the retries."""
        url = f"{self.base_url}{path}"
        for attempt in range(max_retries):
            wait = self.delay - (time.monotonic() - self._last_request)
            if wait > 0:
                time.sleep(wait)
            try:
                response = self.session.post(url, json=body, timeout=60)
            except requests.exceptions.RequestException as e:
                self._last_request = time.monotonic()
                self.logger.error(f"VectorBase network error ({type(e).__name__}) for {path}")
                time.sleep(5 * (attempt + 1))
                continue
            self._last_request = time.monotonic()
            code = response.status_code
            if code == 200:
                return response
            if code in (401, 403):
                raise VectorBaseConfigError(
                    f"HTTP {code}: VectorBase refused the request. Check that {VB_API_KEY_VARIABLE} "
                    "is set in THIS terminal, has no quotes/spaces around it, and is the key shown in "
                    "Profile > Web Service Access. Server said: " + response.text[:300].strip()
                )
            if code in (400, 404, 422):
                raise VectorBaseConfigError(
                    f"HTTP {code} for {path}: the request is not valid. Server said: "
                    + response.text[:500].strip()
                )
            if code in (429, 502, 503, 504):
                retry_after = response.headers.get("Retry-After", "")
                wait = int(retry_after) if retry_after.isdigit() else 10 * 2 ** attempt
                self.logger.info(f"VectorBase HTTP {code}, waiting {wait}s")
                time.sleep(wait)
                continue
            self.logger.error(f"VectorBase HTTP {code} for {path}")
            return None
        return None

    def lookup_batch(self, uniprot_ids):
        """Searches many ids with ONE saved list and ONE search.
        Returns {id: {"annotation": [...], "gene_name": [...], "gene_ids": [...]}}
        with the DISTINCT values in the order VectorBase gave them (empty lists =
        nothing found), or None if VectorBase did not answer."""
        ids = list(uniprot_ids)
        # 1. save the list of ids -> {"id": <dataset number>}
        response = self._post(
            VB_DATASET_PATH, {"sourceType": "idList", "sourceContent": {"ids": ids}}
        )
        if response is None:
            return None
        try:
            dataset_id = response.json()["id"]
        except (ValueError, KeyError, TypeError):
            raise VectorBaseConfigError(f"Unexpected answer to the dataset request: {response.text[:200]!r}")

        # 2. search with that number, as vectorbase.org does
        body = {
            "searchConfig": {"parameters": {VB_ID_PARAM: str(dataset_id)}, "wdkWeight": VB_WDK_WEIGHT},
            "reportConfig": {"attributes": VB_ATTRIBUTES, "tables": [], "attributeFormat": "text"},
        }
        response = self._post(
            f"/record-types/{VB_RECORD_TYPE}/searches/{VB_SEARCH}/reports/standard", body
        )
        if response is None:
            return None
        try:
            data = response.json()
            records = data.get("records", [])
        except ValueError:
            self.logger.error("VectorBase: the answer to a search is not JSON")
            return None
        meta = data.get("meta") or {}
        if meta.get("totalCount") is not None and meta.get("responseCount") != meta.get("totalCount"):
            raise VectorBaseConfigError(
                f"VectorBase returned {meta.get('responseCount')} of {meta.get('totalCount')} records: "
                "the answer is cut. Use a smaller --vb-batch-size."
            )

        found = {i: {"annotation": [], "gene_name": [], "gene_ids": []} for i in ids}
        unmatched = []
        for record in records:
            attributes = record.get("attributes", {})
            # When one gene matches several of the ids sent, VectorBase lists them
            # all in input_id, comma separated ("A0A182G9Z6, A0A182G6D5"): the row
            # belongs to EACH of them. Every part must be an id we sent.
            sent_ids = [p.strip() for p in str(attributes.get("input_id") or "").split(",") if p.strip()]
            if not sent_ids or any(p not in found for p in sent_ids):
                unmatched.append(str(attributes.get("input_id")))
                continue
            for sent in sent_ids:
                for key, attr in (("annotation", VB_PRODUCT_ATTR), ("gene_name", VB_GENE_ATTR), ("gene_ids", "primary_key")):
                    value = attributes.get(attr)
                    if value is None:
                        continue
                    value = str(value).strip()
                    if value and value not in MISSING and value not in found[sent][key]:
                        found[sent][key].append(value)
        if unmatched:
            # rows that cannot be tied to ids we sent: never guess
            raise VectorBaseConfigError(
                f"{len(unmatched)} result row(s) have an input_id that is not made of ids that were sent, "
                f"e.g. {unmatched[:3]}. Results cannot be matched to proteins."
            )
        return found


def check_vectorbase(vb):
    """Tests the whole request (saved list + search) on two proteins."""
    result = vb.lookup_batch(list(VB_TEST))
    if result is None:
        raise VectorBaseConfigError("VectorBase did not answer the test request.")
    for uid, expected in VB_TEST.items():
        got = result[uid]
        print(f"  {uid} -> {got}")
        if not any(expected in g for g in got["gene_ids"]):
            raise VectorBaseConfigError(
                f"Expected gene {expected} for {uid} (as seen on vectorbase.org) but got {got['gene_ids']}."
            )
    print("  OK: both test proteins were found and matched to the right ids.")


def run_vectorbase(vb, ids, uniprot_cache, cache, cache_path, logger, batch_size):
    todo = [i for i in ids if i not in cache]
    logger.info(f"VectorBase: {len(ids)} ids, {len(ids) - len(todo)} already in cache, {len(todo)} to ask "
                f"({-(-len(todo) // batch_size)} batches of up to {batch_size})")
    bar = tqdm(total=len(ids), initial=len(ids) - len(todo), desc="VectorBase ",
               unit="id", dynamic_ncols=True, file=sys.stderr)
    try:
        for start in range(0, len(todo), batch_size):
            batch = todo[start:start + batch_size]
            bar.set_postfix_str(f"{batch[0]}...", refresh=False)
            results = vb.lookup_batch(batch)
            if results is None:
                bar.update(len(batch))
                continue  # no answer: not cached, asked again next run

            # Ids that UniProt merged into another entry and that found nothing:
            # ask again with the new accession (one extra search for the batch).
            retry = {}
            for uid in batch:
                r = results[uid]
                current = (uniprot_cache.get(uid) or {}).get("uniprot_id_current", "NA")
                if not r["annotation"] and not r["gene_name"] and not is_missing(current) \
                        and ";" not in current and current != uid:
                    retry[uid] = current
            if retry:
                second = vb.lookup_batch(sorted(set(retry.values())))
                if second is None:
                    for uid in retry:  # do not cache a half answer
                        del results[uid]
                else:
                    for uid, current in retry.items():
                        results[uid] = second[current]

            cache.update(results)
            save_cache(cache, cache_path)
            bar.update(len(batch))
    finally:
        bar.close()
        save_cache(cache, cache_path)
    return [i for i in ids if i not in cache]


# ============================ TABLES ============================ #
def build_lookup_table(ids, uniprot_cache, vb_cache, use_vectorbase, uniparc_cache=None):
    """One row per id, indexed by id, all values as text ("NA" = nothing)."""
    n_values = 1
    if use_vectorbase:
        n_values = max([1] + [max(len(v["annotation"]), len(v["gene_name"])) for v in vb_cache.values()])
    vb_cols = []
    for k in range(1, n_values + 1):
        suffix = "" if k == 1 else f"_{k}"
        vb_cols += [f"annotation_vb{suffix}", f"gene_name_or_symbol_vb{suffix}"]

    rows = []
    for uid in ids:
        row = {"id": uid}
        row.update({c: "NA" for c in UNIPROT_COLS})
        row.update(uniprot_cache.get(uid, {c: "NA" for c in UNIPROT_COLS + UNIPROT_STATUS_COLS}))
        row.update({c: "NA" for c in UNIPARC_COLS})
        up = (uniparc_cache or {}).get(uid)
        if up and needs_uniparc(row):
            row["prot_name_uniprot"] = up["prot_name_uniprot"]
            row["interpro_uniprot"] = up["interpro_uniprot"]
            # predicted keywords go where UniProtKB's own go to
            row["go_f"] = up["kw_mf"]
            row["go_p"] = up["kw_bp"]
            row["uniprot_keywords"] = up["kw_all"]
            row["cc_similarity"] = up.get("similarity", "NA")
            if any(not is_missing(up.get(k, "NA")) for k in ("interpro_uniprot", "kw_mf", "kw_bp", "kw_all", "similarity")):
                row["annotation_from_uniparc"] = "yes"
        if use_vectorbase:
            vb = vb_cache.get(uid)
            for k in range(n_values):
                row["annotation_vb" if k == 0 else f"annotation_vb_{k + 1}"] = (
                    vb["annotation"][k] if vb and k < len(vb["annotation"]) else "NA"
                )
            for k in range(n_values):
                row["gene_name_or_symbol_vb" if k == 0 else f"gene_name_or_symbol_vb_{k + 1}"] = (
                    vb["gene_name"][k] if vb and k < len(vb["gene_name"]) else "NA"
                )
            row["vectorbase_gene_ids"] = "; ".join(vb["gene_ids"]) if vb and vb["gene_ids"] else "NA"
        rows.append(row)
    lookup = pd.DataFrame(rows).set_index("id")
    new_cols = UNIPROT_COLS + UNIPARC_COLS + UNIPROT_STATUS_COLS + (vb_cols if use_vectorbase else [])
    return lookup, new_cols


def annotate_dataframe(df, lookup, new_cols):
    n_rows = len(df)
    if "annotation" in df.columns:
        df = df.rename(columns={"annotation": "annotation_string"})
    out = df.join(lookup[new_cols], on=ID_COLUMN)  # left join: order and rows kept
    assert len(out) == n_rows, "the join changed the number of rows"
    out[new_cols] = out[new_cols].fillna("NA")
    return out


# ============================ MAIN ============================ #
def main():
    parser = argparse.ArgumentParser(
        description="Annotate the enriched proteins with UniProtKB and VectorBase"
    )
    parser.add_argument("--check-vectorbase", action="store_true", help="test the VectorBase requests on two proteins and stop")
    parser.add_argument("--no-vectorbase", action="store_true", help="skip VectorBase")
    parser.add_argument("--no-uniparc", action="store_true", help="skip the UniParc step for deleted entries")
    parser.add_argument("--limit", type=int, help="only the first N distinct ids (for a test)")
    parser.add_argument("--vb-delay", type=float, default=1.0, help="seconds between VectorBase requests (default 1)")
    parser.add_argument("--vb-batch-size", type=int, default=VB_BATCH_SIZE, help=f"ids per VectorBase search (default {VB_BATCH_SIZE})")
    parser.add_argument("--base-dir", type=Path, help="folder with the four input csv (default: by computer)")
    parser.add_argument("--vb-base-url", default=VB_BASE_URL, help=argparse.SUPPRESS)
    args = parser.parse_args()

    base_dir = args.base_dir or choose_base_dir()
    log_dir = base_dir / "logs_annotation"
    out_dir = base_dir / "output_uniprot_annotation"
    cache_dir = out_dir / "cache"
    for d in (log_dir, out_dir, cache_dir):
        d.mkdir(parents=True, exist_ok=True)
    logger = setup_logger("annotation", log_dir / "log_annotation.log")

    # --- VectorBase first: a wrong key or request should stop us BEFORE the
    # --- long UniProt run, not after it.
    use_vectorbase = not args.no_vectorbase
    vb = None
    if use_vectorbase:
        api_key = os.environ.get(VB_API_KEY_VARIABLE, "").strip()
        if not api_key:
            sys.exit(
                f"{VB_API_KEY_VARIABLE} is not set in this terminal. Run:\n"
                f'  export {VB_API_KEY_VARIABLE}="your_api_key"\n'
                "(or use --no-vectorbase)."
            )
        vb = VectorBase(api_key, args.vb_base_url, args.vb_delay, logger)
        print("Checking the VectorBase request ...")
        try:
            check_vectorbase(vb)
        except VectorBaseConfigError as e:
            sys.exit(f"VectorBase check failed: {e}")
        if args.check_vectorbase:
            return
    elif args.check_vectorbase:
        sys.exit("--check-vectorbase and --no-vectorbase cannot be used together")

    # --- read the input tables
    tables = {}
    for name in INPUT_NAMES:
        path = base_dir / name
        if not path.exists():
            print(f"Skipping missing file: {name}")
            continue
        df = pd.read_csv(path, dtype=str, keep_default_na=False)
        if ID_COLUMN not in df.columns:
            sys.exit(f"{name} has no column '{ID_COLUMN}'")
        tables[name] = df
    if not tables:
        sys.exit(f"No input files found in {base_dir}")

    ids = sorted({v.strip() for df in tables.values() for v in df[ID_COLUMN] if not is_missing(v)})
    if args.limit:
        ids = ids[: args.limit]
    print(f"{len(ids)} distinct ids in {len(tables)} file(s)")

    # --- annotate
    uniprot_cache_path = cache_dir / "uniprot.json"
    vb_cache_path = cache_dir / "vectorbase.json"
    uniparc_cache_path = cache_dir / "uniparc.json"
    uniparc_cache = load_cache(uniparc_cache_path)
    uniprot_cache = load_cache(uniprot_cache_path)
    vb_cache = load_cache(vb_cache_path)

    uniprot_unresolved = run_uniprot(ids, uniprot_cache, uniprot_cache_path, logger)
    uniparc_unresolved = []
    if not args.no_uniparc:
        uniparc_unresolved = run_uniparc(ids, uniprot_cache, uniparc_cache, uniparc_cache_path, logger)
    vb_unresolved = []
    if use_vectorbase:
        try:
            vb_unresolved = run_vectorbase(vb, ids, uniprot_cache, vb_cache, vb_cache_path, logger, args.vb_batch_size)
        except VectorBaseConfigError as e:
            save_cache(vb_cache, vb_cache_path)
            sys.exit(f"VectorBase stopped: {e}\nWhat was received is saved; run again to continue.")

    # --- write
    lookup, new_cols = build_lookup_table(ids, uniprot_cache, vb_cache, use_vectorbase, uniparc_cache)
    lookup.to_csv(out_dir / "protein-annotation-lookup.csv", index_label="id")
    for name, df in tables.items():
        annotated = annotate_dataframe(df, lookup, new_cols)
        output_path = out_dir / f"{Path(name).stem}_annotated.csv"
        annotated.to_csv(output_path, index=False)
        logger.info(f"Saved {output_path} ({len(annotated)} rows)")

    # --- summary (errors go to the log file, so it is complete on every run)
    not_active = lookup[lookup["uniprot_status"] != "active"]
    for uid, row in not_active.iterrows():
        logger.error(f"{uid}: {row['uniprot_status']} uniparc={row['uniparc_id']} current={row['uniprot_id_current']}")
    print("\n" + "=" * 60)
    print("            SUMMARY")
    print("=" * 60)
    print("UniProt status of the ids:")
    print(lookup["uniprot_status"].value_counts(dropna=False).to_string())
    annotated_names = (lookup["protein_name"] != "NA").sum()
    print(f"ids with a UniProt protein name: {annotated_names} of {len(lookup)}")
    from_uniparc = (lookup["annotation_from_uniparc"] == "yes").sum()
    print(f"deleted ids annotated from UniParc (keywords/InterPro): {from_uniparc}; "
          f"with a UniParc protein name: {(lookup['prot_name_uniprot'] != 'NA').sum()}")
    if use_vectorbase:
        found = (lookup["annotation_vb"] != "NA").sum()
        print(f"ids with a VectorBase product description: {found} of {len(lookup)}")
    if uniprot_unresolved or uniparc_unresolved or vb_unresolved:
        print(f"No answer (run again to retry): UniProt {len(uniprot_unresolved)}, "
              f"UniParc {len(uniparc_unresolved)}, VectorBase {len(vb_unresolved)}")
    print(f"Logs: {log_dir}/")
    print("=" * 60)
    print("Annotation complete.")


if __name__ == "__main__":
    main()
