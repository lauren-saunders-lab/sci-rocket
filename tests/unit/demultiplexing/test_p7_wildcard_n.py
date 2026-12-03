from frozendict import frozendict

from workflow.scripts.demultiplexing.sciClasses import sciRecord

P7 = frozendict({"TCCGGCTTAT": "B01", "ACCAGGCGCA": "B02"})


def test_wildcard_n_resolves_unique_match():
    assert sciRecord.match_with_wildcard_n("TCCNNCTTAT", P7) == ("TCCGGCTTAT", "B01")
    assert sciRecord.match_with_wildcard_n("ACCNNGCGCA", P7) == ("ACCAGGCGCA", "B02")


def test_wildcard_n_requires_called_bases_to_match():
    # One N plus a real mismatch is not rescued by the wildcard rule.
    assert sciRecord.match_with_wildcard_n("TCCNGCTTAA", P7) == (None, None)


def test_wildcard_n_rejects_too_many_n_and_ambiguity():
    assert sciRecord.match_with_wildcard_n("TCCNNCNNAT", P7) == (None, None)
    ambiguous = frozendict({"AAAAAAAAAA": "X", "AAAAAAAAAC": "Y"})
    assert sciRecord.match_with_wildcard_n("AAAAAAAAAN", ambiguous) == (None, None)


def test_wildcard_n_ignores_sequences_without_n():
    assert sciRecord.match_with_wildcard_n("TCCGGCTTAT", P7) == (None, None)
    assert sciRecord.match_with_wildcard_n(None, P7) == (None, None)
