import pytest

from header_parser import parse_header


def test_trinity_header():
    info = parse_header(">TRINITY_DN1000_c115_g5_i1 len=247 path=[0:0-246]")
    assert info["Format"] == "Trinity"
    assert info["Gene"] == "TRINITY_DN1000_c115_g5"
    assert info["Isoform"] == "i1"
    assert info["len"] == "247"


def test_uniprot_header():
    info = parse_header(">sp|P68871|HBB_HUMAN Hemoglobin subunit beta OS=Homo sapiens OX=9606 GN=HBB PE=1 SV=2")
    assert info["Format"] == "UniProt"
    assert info["Accession"] == "P68871"
    assert info["Organism"] == "Homo sapiens"
    assert info["Gene"] == "HBB"
    assert info["Description"] == "Hemoglobin subunit beta"


def test_ncbi_mrna_header():
    info = parse_header(">NM_000518.5 Homo sapiens hemoglobin subunit beta (HBB), mRNA")
    assert info["Molecule"] == "mRNA"
    assert info["Gene"] == "HBB"
    assert info["Organism"] == "Homo sapiens"


def test_ncbi_protein_header_organism_in_brackets():
    # this was a real bug we found on Day 1
    info = parse_header(">NP_000509.1 hemoglobin subunit beta [Homo sapiens]")
    assert info["Molecule"] == "protein"
    assert info["Organism"] == "Homo sapiens"


def test_generic_header():
    info = parse_header(">my_sequence_1")
    assert info == {"ID": "my_sequence_1", "Format": "Generic"}


@pytest.mark.parametrize("seq_id, cluster, gene, isoform", [
    ("TRINITY_DN10_c0_g1_i2", "DN10", "TRINITY_DN10_c0_g1", "i2"),
    ("TRINITY_GG_10_c0_g1_i2", "GG_10", "TRINITY_GG_10_c0_g1", "i2"),
    ("TR10|c0_g1_i2", "TR10", "TR10|c0_g1", "i2"),
    ("c10_g1_i2", "c10", "c10_g1", "i2"),
    ("comp10_c0_seq2", "comp10", "comp10_c0", "seq2"),
    ("TRINITY_DN10_c0_g1_i2.p1", "DN10", "TRINITY_DN10_c0_g1", "i2"),
])
def test_all_trinity_styles(seq_id, cluster, gene, isoform):
    info = parse_header(seq_id + " len=300")
    assert info["Format"] == "Trinity"
    assert (info["Cluster"], info["Gene"], info["Isoform"]) == (cluster, gene, isoform)


def test_names_that_only_look_like_trinity():
    for seq_id in ["TRINITY_sample", "comp10", "c10_g1", "comp1_c0_seq1_extra"]:
        assert parse_header(seq_id)["Format"] == "Generic"
