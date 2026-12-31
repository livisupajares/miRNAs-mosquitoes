# 00 - miRBase scrapping

Script that scrapes the metadata of every hairpin (pre-miRNA) entry of one organism from [miRBase](https://www.mirbase.org) and saves it as one table. It is the first step of the project: it was done before any other analysis of this repository.

The scraping was first done in a Google Colab notebook, and it was later converted into a proper Python script, `01-mirbase-scrapping.py`, so that it can be re-run from the repository without the notebook. The script follows the logic of the notebook (see [Differences from the notebook](#differences-from-the-notebook)).

## Scripts

| Script | Purpose |
| --- | --- |
| `01-mirbase-scrapping.py` | Collects the links of all hairpin entries of an organism and scrapes the metadata of each one (pre-miRNA, up to two mature miRNAs, links and references). |

## Inputs

No local input. The script reads the public pages of miRBase:

- `https://www.mirbase.org/browse/results/?organism=<code>`: list of the hairpin entries of the organism.
- `https://www.mirbase.org/hairpin/<accession>`: page of each hairpin entry.

The organism code is the miRBase code, `aae` for *Aedes aegypti*. There are no *Aedes albopictus* miRNAs in miRBase.

## Workflow

1. Open the browse page of the organism and collect the link of every hairpin entry (157 entries for `aae`).
2. Open every hairpin page and extract:
   - **Pre-miRNA:** name, species, product name, genomic context, length, sequence, annotation confidence, sequencing details (reads, reads per million, experiments, RPM), literature search and its link, and links to other miRNA databases.
   - **Mature miRNAs (up to two):** accession and link, name, sequence, evidence, link to other databases and link to predicted targets.
   - **References:** links of up to seven references.
3. Replace the missing values with `NA`.
4. Drop the columns where every miRNA has `NA`.
5. Save the table as a `.csv` file.

## Usage

Run it from the repository root, because the default output path is relative:

```bash
python scripts/00-mirbase-scrapping/01-mirbase-scrapping.py aae
```

The output file can be changed with `--output`:

```bash
python scripts/00-mirbase-scrapping/01-mirbase-scrapping.py aae --output scripts/00-mirbase-scrapping/aae-test.csv
```

Requirements: `requests`, `beautifulsoup4`, `lxml` and `pandas`.

## Outputs

| Location | File |
| --- | --- |
| `databases/00-mirbase-scrapping/` | `aae-v23.csv`: table of the notebook version, 157 hairpins and 28 columns. |
| `databases/00-mirbase-scrapping/` | `<organism>.csv`: default output name of the script (for example `aae.csv`). It does not overwrite `aae-v23.csv`. |

The 11 columns removed in the `aae` table because every value was `NA` are `comment_conf`, `db_link3`, `mat1_db_link`, `mat1_pred_target_link`, `mat2_db_link`, `mat2_pred_target_link` and `ref3_link` to `ref7_link`.

## Differences from the notebook

- The organism is an argument of the script. In the notebook it was changed by hand in the address of the browse page.
- The repeated blocks for the references and the mature miRNAs are loops. The scraping logic is the same.
- If a hairpin has no second mature miRNA, the links of the second mature miRNA are `NA`. In the notebook they could keep the value of the previous hairpin.
- If the RPM is not found in the sequencing details, the RPM is `NA`.
- The request has a time limit and stops on an HTTP error.

## Notes

- **Page structure:** the script finds the data by the html classes of the miRBase pages. If miRBase changes its pages, the script has to be updated.
- **Re-running:** the tables reflect miRBase at the day of the scraping. A new run can differ from `aae-v23.csv` if miRBase was updated.

## Software versions

Python 3.13.2. Package versions are those of `environment.yml` at the root of the repository.

| Python package | Version |
| --- | --- |
| beautifulsoup4 (imported as `bs4`) | 4.13.3 |
| lxml | 5.3.1 |
| pandas | 2.2.3 |
| requests | 2.32.3 |
