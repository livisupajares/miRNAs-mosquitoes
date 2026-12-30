#!/usr/bin/env python3
"""Scrape the miRBase metadata of all hairpin (pre-miRNA) entries of one organism.

Converted from the Google Colab notebook "scrapping-mirbase-es-aae-this-one5".

Steps
1. Open the miRBase browse page of the organism (e.g. aae = Aedes aegypti)
   and collect the link of every hairpin entry.
2. Open every hairpin page and extract: pre-miRNA name, species, genomic
   context, length, annotation confidence, sequence details (reads, RPM),
   pre-miRNA sequence, literature links, links to other databases, the data of
   up to two mature miRNAs (accession, name, sequence, evidence) and up to
   seven reference links.
3. Drop the columns in which every miRNA has 'NA' and save the table as CSV.

Usage (from the repository root)
    python scripts/00-mirbase-scrapping/01-mirbase-scrapping.py aae
    python scripts/00-mirbase-scrapping/01-mirbase-scrapping.py aae --output databases/00-mirbase-scrapping/aae.csv

Requirements: requests, beautifulsoup4, lxml, pandas.
"""

import argparse
import re
from pathlib import Path

import pandas as pd
import requests
from bs4 import BeautifulSoup

ROOT = "https://www.mirbase.org"
NA = "NA"
REQUEST_TIMEOUT = 60  # seconds

# Column order of the output table
COLUMNS = [
    "pre_mirna_name", "species", "product_name", "pre_gc_mirb", "pre_length",
    "conf", "comment_conf", "db_link1", "db_link2", "db_link3", "seq_details",
    "seq_details_link", "pre_seq", "literature_search", "link_literature_search",
    "acc_mirb", "link_to_mirbase", "rpm",
    "mat_acc_mirb1", "mat_acc_mirb1_link", "mat_name_1", "mat_seq_1", "evidence1",
    "mat1_db_link", "mat1_pred_target_link",
    "mat_acc_mirb2", "mat_acc_mirb2_link", "mat_name_2", "mat_seq_2", "evidence2",
    "mat2_db_link", "mat2_pred_target_link",
    "ref1_link", "ref2_link", "ref3_link", "ref4_link", "ref5_link", "ref6_link", "ref7_link",
]


def get_soup(url):
    """Download a page and return it as a BeautifulSoup object."""
    result = requests.get(url, timeout=REQUEST_TIMEOUT)
    result.raise_for_status()
    return BeautifulSoup(result.text, "lxml")


def text_of(tag):
    """Text of an html element without tags, words separated by one space."""
    return tag.get_text(strip=True, separator=" ")


def get_hairpin_links(organism):
    """Links (relative urls) of all hairpin entries of an organism."""
    soup = get_soup(f"{ROOT}/browse/results/?organism={organism}")
    # Main table that has the links
    box = soup.find("table", class_="tablef table-striped width")
    return [link["href"] for link in box.find_all("a", href=True)]


def parse_mature(mature):
    """Data of one mature miRNA block: accession, link, name, sequence,
    evidence, link to other database and link to predicted targets."""
    cells = mature.find_all("td", class_="row-data")
    acc = text_of(cells[0])
    acc_link = ROOT + mature.find("a", href=True)["href"]
    name = text_of(mature.find("strong", class_="mature-name"))
    seq = text_of(cells[2])
    evidence = text_of(cells[3])
    db_link, pred_target_link = NA, NA
    if len(cells) >= 5:
        db_link = cells[4].find("a", href=True)["href"]
        if len(cells) == 6:
            pred_target_link = cells[5].find("a", href=True)["href"]
    return acc, acc_link, name, seq, evidence, db_link, pred_target_link


def parse_hairpin(link):
    """Scrape one hairpin page and return its data as a dictionary."""
    soup = get_soup(f"{ROOT}/{link}")
    # Main content of the page
    box = soup.find("div", class_="container-fluid content")
    row = {}

    # miRBase accession and link
    row["acc_mirb"] = text_of(box.find("div", class_="col row-data d-inline-block"))
    row["link_to_mirbase"] = f"{ROOT}{link}"

    # Product name, e.g. "Aedes aegypti aae-mir-184 precursor miRNA"
    div_elements = soup.find_all("div", class_="row my-4")
    product_name = text_of(div_elements[1].find("div", class_="col row-data d-inline-block"))
    row["product_name"] = product_name
    row["pre_mirna_name"] = product_name.split()[2]
    row["species"] = product_name.split()[0] + " " + product_name.split()[1]

    # The position of the divs changes when the page has 7 rows
    n_div = len(div_elements)

    # Genomic context of the pre-miRNA
    fourth_div = div_elements[4] if n_div == 7 else div_elements[3]
    pre_gc = fourth_div.find("div", class_="col row-data d-inline-block")
    if pre_gc is None:
        pre_gc = box.find_all("div", class_="col row-data d-inline-block")[3]
    row["pre_gc_mirb"] = text_of(pre_gc)

    # Literature search and its link
    third_div = div_elements[3] if n_div == 7 else div_elements[2]
    literature = third_div.find("div", class_="col row-data")
    row["literature_search"] = NA if literature is None else text_of(literature)
    literature_link = third_div.find("a", href=True)
    row["link_literature_search"] = NA if literature_link is None else ROOT + literature_link["href"]

    # pre-miRNA sequence and length
    pre_seq = text_of(box.find("span", class_="text-monospace"))
    row["pre_seq"] = pre_seq
    row["pre_length"] = len(pre_seq)

    # Annotation confidence (warning badge, otherwise success badge)
    conf = box.find("span", class_="badge badge-pill badge-warning")
    if conf is None:
        conf = box.find("span", class_="badge badge-pill badge-success")
    row["conf"] = text_of(conf)

    # Comment of the annotation confidence
    div2_elements = soup.find_all("div", class_="col row-data d-inline-block")
    comment_conf = text_of(div2_elements[4] if len(div2_elements) == 7 else div2_elements[3])
    row["comment_conf"] = NA if comment_conf == "" or comment_conf == row["pre_gc_mirb"] else comment_conf

    # Links to other miRNA databases (up to three)
    db_links = [a["href"] for a in box.find("div", class_="row my-3").find_all("a", href=True)]
    for i in range(3):
        row[f"db_link{i + 1}"] = db_links[i] if i < len(db_links) else NA

    # Sequencing details: reads, reads per million and experiments
    seq_details_div = box.find("div", {"id": "hairpinSequenceAndReads"})
    seq_details = text_of(seq_details_div)
    rpm = NA
    if "reads" in seq_details:
        match = re.search(r"(\d+ reads, \d+ reads per million, \d+ experiments)", seq_details)
        if match:
            seq_details = match.group(1)
        # RPM: number after 'reads,'
        match = re.search(r"reads, (\d+)", seq_details)
        if match:
            rpm = match.group(1)
        seq_details_link = ROOT + seq_details_div.find("a", href=True)["href"]
    else:
        seq_details = NA
        seq_details_link = NA
    row["seq_details"] = seq_details
    row["seq_details_link"] = seq_details_link
    row["rpm"] = rpm

    # Mature miRNAs (one or two)
    mature = box.find_all("div", class_="col-lg-6")
    mature_fields = ["mat_acc_mirb{n}", "mat_acc_mirb{n}_link", "mat_name_{n}", "mat_seq_{n}",
                     "evidence{n}", "mat{n}_db_link", "mat{n}_pred_target_link"]
    for n in (1, 2):
        values = parse_mature(mature[n - 1]) if len(mature) >= n else (NA,) * 7
        for field, value in zip(mature_fields, values):
            row[field.format(n=n)] = value

    # References (up to seven): the second link of every list item
    refs = box.find_all("li")
    for i in range(7):
        if i < len(refs):
            row[f"ref{i + 1}_link"] = ROOT + refs[i].find_all("a", href=True)[1]["href"]
        else:
            row[f"ref{i + 1}_link"] = NA

    return {column: row[column] for column in COLUMNS}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("organism", help="miRBase organism code, e.g. aae (Aedes aegypti)")
    parser.add_argument("--output", type=Path, default=None,
                        help="output CSV (default: databases/00-mirbase-scrapping/<organism>.csv)")
    args = parser.parse_args()
    output = args.output or Path("databases") / "00-mirbase-scrapping" / f"{args.organism}.csv"

    links = get_hairpin_links(args.organism)
    print(f"{len(links)} hairpin links found for {args.organism}")

    mirnas = []
    for counter, link in enumerate(links, start=1):
        mirnas.append(parse_hairpin(link))
        print(f"Scraping miRNA {counter}/{len(links)}...")

    table = pd.DataFrame(mirnas, columns=COLUMNS)

    # Remove the columns in which all miRNAs have NA
    all_na = [column for column in table.columns if (table[column] == NA).all()]
    table = table.drop(columns=all_na)
    print("Columns removed because all values are NA:", all_na)
    print(f"New table size: {table.shape[1]} columns")

    output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(output, index=False)
    print(f"Saved: {output}")


if __name__ == "__main__":
    main()
