from io import StringIO

import pandas as pd
import pytest

from blast_tools import NO_HIT, add_to_table, load_results, read_hits, save_results, split_title

HIT = """<Hit><Hit_num>1</Hit_num><Hit_id>sp|P68871.2|</Hit_id>
<Hit_def>RecName: Full=Hemoglobin subunit beta; AltName: Full=Beta-globin [Homo sapiens]</Hit_def>
<Hit_accession>P68871</Hit_accession><Hit_len>147</Hit_len><Hit_hsps><Hsp><Hsp_num>1</Hsp_num>
<Hsp_bit-score>300</Hsp_bit-score><Hsp_score>700</Hsp_score><Hsp_evalue>1e-99</Hsp_evalue>
<Hsp_query-from>11</Hsp_query-from><Hsp_query-to>100</Hsp_query-to><Hsp_hit-from>1</Hsp_hit-from>
<Hsp_hit-to>90</Hsp_hit-to><Hsp_identity>81</Hsp_identity><Hsp_positive>85</Hsp_positive>
<Hsp_gaps>0</Hsp_gaps><Hsp_align-len>90</Hsp_align-len><Hsp_qseq>MV</Hsp_qseq><Hsp_hseq>MV</Hsp_hseq>
<Hsp_midline>MV</Hsp_midline></Hsp></Hit_hsps></Hit>"""


def blast_xml(hit):
    return StringIO("""<?xml version="1.0"?><BlastOutput><BlastOutput_program>blastp</BlastOutput_program>
<BlastOutput_query-ID>q</BlastOutput_query-ID><BlastOutput_query-def>q</BlastOutput_query-def>
<BlastOutput_query-len>100</BlastOutput_query-len><BlastOutput_param><Parameters>
<Parameters_matrix>BLOSUM62</Parameters_matrix><Parameters_expect>1e-05</Parameters_expect>
<Parameters_gap-open>11</Parameters_gap-open><Parameters_gap-extend>1</Parameters_gap-extend>
</Parameters></BlastOutput_param><BlastOutput_iterations><Iteration>
<Iteration_iter-num>1</Iteration_iter-num><Iteration_query-len>100</Iteration_query-len>
<Iteration_hits>""" + hit + """</Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>""")


def test_hit_is_read():
    hit = read_hits(blast_xml(HIT), "swissprot")[0]
    assert hit["BLAST protein"] == "Hemoglobin subunit beta"
    assert hit["BLAST organism"] == "Homo sapiens"
    assert hit["BLAST accession"] == "P68871"
    assert hit["BLAST identity (%)"] == 90.0
    assert hit["BLAST coverage (%)"] == 90.0


def test_no_hits():
    assert read_hits(blast_xml(""), "swissprot") == []


def test_title_without_organism():
    assert split_title("some protein") == ("some protein", "")


def test_table_only_changes_matching_rows():
    table = pd.DataFrame({"ID": ["a", "b", "c"], "Sequence": ["ATG", "CCC", "GGG"]})
    hits = read_hits(blast_xml(HIT), "swissprot")
    table = add_to_table(table, {"ATG": hits, "CCC": []})
    assert table["BLAST protein"].tolist()[:2] == ["Hemoglobin subunit beta", NO_HIT]
    assert table["BLAST protein"].isna().tolist() == [False, False, True]


def test_saved_results_can_be_reloaded():
    results = {"ATG": read_hits(blast_xml(HIT), "swissprot"), "CCC": []}
    assert load_results(save_results(results).encode()) == results


def test_wrong_file_is_rejected():
    for wrong in [b"hello", b"[1, 2]", b'{"a": 5}', b"\xff\xfe\x00"]:
        with pytest.raises(ValueError):
            load_results(wrong)
