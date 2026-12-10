"""
blast_tools.py - sends one protein to NCBI BLASTp and reads the answer.

No Streamlit here, so it can be tested without opening the app.
"""

import json
import re

from Bio.Blast import NCBIWWW, NCBIXML

DATABASES = {"Swiss-Prot (reviewed proteins, faster)": "swissprot",
             "nr (all proteins, slower)": "nr"}
BLAST_COLUMNS = ["BLAST protein", "BLAST organism", "BLAST accession", "BLAST identity (%)",
                 "BLAST coverage (%)", "BLAST E-value", "BLAST database"]
NO_HIT = "No significant hit"


def split_title(title):
    """'RecName: Full=Hemoglobin subunit beta; AltName: ... [Homo sapiens]' -> (protein, organism)"""
    first = title.split(" >")[0]
    found = re.search(r"\[([^\[\]]+)\]\s*$", first)
    organism = found.group(1) if found else ""
    name = first[:found.start()] if found else first
    name = re.sub(r"^RecName: Full=", "", name).split(";")[0].strip()
    return name, organism


def read_hits(handle, database):
    """Read BLAST XML into a list of hits, best first. An empty list means nothing similar was found."""
    record = NCBIXML.read(handle)
    hits = []
    for alignment in record.alignments:
        hsp = alignment.hsps[0]                       # the best matching region of this hit
        name, organism = split_title(alignment.hit_def)
        covered = hsp.query_end - hsp.query_start + 1
        hits.append({
            "BLAST protein": name,
            "BLAST organism": organism,
            "BLAST accession": alignment.accession,
            "BLAST identity (%)": round(hsp.identities / hsp.align_length * 100, 1),
            "BLAST coverage (%)": round(covered / record.query_length * 100, 1),
            "BLAST E-value": f"{hsp.expect:.1e}",
            "BLAST database": database,
        })
    return hits


def run_blastp(protein, database="swissprot"):
    """Send one protein to NCBI and wait for the answer."""
    handle = NCBIWWW.qblast("blastp", database, protein.rstrip("*"), expect=1e-5, hitlist_size=5)
    return read_hits(handle, database)


def save_results(results):
    """Turn the results into text (JSON), so that they can be downloaded."""
    return json.dumps(results, indent=1)


def load_results(file_bytes):
    """Read results saved earlier. Raises ValueError when the file is not a FastaLens BLAST file."""
    problem = "this is not a FastaLens BLAST results file."
    try:
        data = json.loads(file_bytes)
    except ValueError:
        raise ValueError(problem)
    if not isinstance(data, dict):
        raise ValueError(problem)
    results = {}
    for sequence, hits in data.items():
        if not isinstance(hits, list) or not all(isinstance(hit, dict) and "BLAST protein" in hit for hit in hits):
            raise ValueError(problem)
        results[sequence] = [{column: hit.get(column) for column in BLAST_COLUMNS} for hit in hits]
    return results


def add_to_table(table, results):
    """Write the best hit of each searched sequence into the table. results = {sequence: list of hits}"""
    for sequence, hits in results.items():
        rows = table["Sequence"] == sequence
        best = hits[0] if hits else {"BLAST protein": NO_HIT}
        for column in BLAST_COLUMNS:
            if column not in table.columns:
                table[column] = None
            table.loc[rows, column] = best.get(column)
    return table
