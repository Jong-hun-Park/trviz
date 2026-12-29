import pytest

from trviz.decomposer import Decomposer


@pytest.fixture(scope="session")
def tr_decomposer_dp():
    return Decomposer(mode="DP")


SCORE_KEYS = ["match_score", "mismatch_score", "insertion_score", "deletion_score"]


@pytest.mark.parametrize("mode", ["DP", "DP_CY"])
@pytest.mark.parametrize("key", SCORE_KEYS)
@pytest.mark.parametrize("value", [-0.5, 1.0, "1", True, 1001, -1001])
def test_decompose_rejects_invalid_scores(mode, key, value):
    if mode == "DP_CY":
        pytest.importorskip("trviz.cy.decompose")
    with pytest.raises(ValueError, match=key):
        Decomposer(mode=mode).decompose("ACGTACGT", ["ACGT"], **{key: value})


@pytest.mark.parametrize("mode", ["DP", "DP_CY"])
def test_decompose_accepts_scores_at_limit(mode):
    if mode == "DP_CY":
        pytest.importorskip("trviz.cy.decompose")
    scores = {"match_score": 1000, "mismatch_score": -1000, "insertion_score": -1000, "deletion_score": -1000}
    assert Decomposer(mode=mode).decompose("ACGTACGT", ["ACGT"], **scores) == ["ACGT", "ACGT"]


@pytest.mark.parametrize(
    "sequence, motifs, expected",
    [
        ("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "AAAAAA", ["AAAAAA", "AAAAAA", "AAAAAA", "AAAAAA", "AAAAAA"]),
        ("ACTGACTGACTG", "ACTG", ["ACTG", "ACTG", "ACTG"]),
        ("AACCTTTTCTAACCTTTTCT", "AACCTTTTCT", ["AACCTTTTCT", "AACCTTTTCT"]),
        (
            "CGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGG",
            "CGG",
            [
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
            ],
        ),
    ],
)
def test_decompose_dp_perfect_repeats_single_motif(tr_decomposer_dp, sequence, motifs, expected):
    decomposed_tr = tr_decomposer_dp.decompose(sequence, motifs)
    assert decomposed_tr == expected


@pytest.mark.parametrize(
    "sequence, motifs, expected",
    [
        ("AAAAACAAAAAAAAAAATAAAAAATTAAAA", ["AAAAAA"], ["AAAAAC", "AAAAAA", "AAAAAT", "AAAAAA", "TTAAAA"]),
        ("ACTGACTTACTG", ["ACTG"], ["ACTG", "ACTT", "ACTG"]),
        ("AACCTTTTCTAACCTTGTCT", ["AACCTTTTCT"], ["AACCTTTTCT", "AACCTTGTCT"]),
        (
            "CGCCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGT",
            ["CGG"],
            [
                "CGC",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGT",
            ],
            # ["CG", "CCGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG",
            #  "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGT"]
        ),
        ("AAATAAAATTAAATAAAAATA", ["AAATA"], ["AAATA", "AAATT", "AAATAA", "AAATA"]),
    ],
)
def test_decompose_dp_imperfect_repeats_single_motif(tr_decomposer_dp, sequence, motifs, expected):
    decomposed_tr = tr_decomposer_dp.decompose(sequence, motifs)
    assert decomposed_tr == expected


@pytest.mark.parametrize(
    "sequence, motifs, expected",
    [
        ("AAAAACAAAAAAAAAAATAAAAAATTAAAA", ["AAAAAA", "TTAAAA"], ["AAAAAC", "AAAAAA", "AAAAAT", "AAAAAA", "TTAAAA"]),
        ("ACTGACTTACTG", ["ACTG", "ACTT"], ["ACTG", "ACTT", "ACTG"]),
        ("AACCTTTTCTAACCTTGTCTAACCTTGTCT", ["AACCTTTTCT", "AACCTTGTCT"], ["AACCTTTTCT", "AACCTTGTCT", "AACCTTGTCT"]),
        (
            "CGCCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGT",
            ["CGG", "CGC", "CGT"],
            [
                "CGC",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGG",
                "CGT",
            ],
            # Compare with the prev test
            # ["CG", "CCGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG",
            #  "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGG", "CGT"]
        ),
        (
            "AAATAAAATTAAATAAAAATA",
            ["AAATA", "AAATAA"],
            # ['AAATA', 'AAATT', 'AAATA', 'AAAATA']  # Compare with the prev test
            ["AAATA", "AAATT", "AAATAA", "AAATA"],
        ),
        (
            "ACCCAACCCACCCAACCCA",
            ["ACCCA"],
            ["ACCCA", "ACCC", "ACCCA", "ACCCA"],
        ),
        (
            "ACTACTACCACT",
            ["ACT"],
            ["ACT", "ACT", "ACC", "ACT"],
        ),
        (
            "ACTACTACCGACT",
            ["ACT"],
            ["ACT", "ACT", "ACCG", "ACT"],
        ),
        (
            "ACTACTACCGACT",
            ["ACT", "AC", "CG"],
            ["ACT", "ACT", "AC", "CG", "ACT"],
        ),
        (
            "AATAAAATAAAAATAA",
            ["AATAA"],
            ["AATAA", "AATAAA", "AATAA"],
        ),
    ],
)
def test_decompose_dp_imperfect_repeats_multiple_motif(tr_decomposer_dp, sequence, motifs, expected):
    decomposed_tr = tr_decomposer_dp.decompose(sequence, motifs)
    assert decomposed_tr == expected


@pytest.mark.parametrize(
    "sequence, motifs, kwargs, expected",
    [
        (
            "ACGTTTACGTTTACGTTTACGTTT",
            ["ACGTTT"],
            {"match_score": 5, "mismatch_score": -2, "insertion_score": -3, "deletion_score": -3},
            ["ACGTTT", "ACGTTT", "ACGTTT", "ACGTTT"],
        ),
        (
            "ACGTTTACGTTTACGTTTACGTTT",
            "ACGTTT",
            {"match_score": "5", "mismatch_score": "3", "insertion_score": "1", "deletion_score": "1"},
            ValueError,
        ),
        (
            "ACGTTTACGTTTACGTTTACGTTT",
            "ACGTTT",
            {"mismatch": 3},  # Invalid. mismatch_score is the correct key
            KeyError,
        ),
        (
            "ACGTTTACGTTTACGTTTACGTTT",
            "ACGTTT",
            {"verbose": True},
            ["ACGTTT", "ACGTTT", "ACGTTT", "ACGTTT"],
        ),
        (
            "ACGTTTACGTTTACGTTTACGTTT",
            "ACGTTT",
            {"verbose": "T"},
            ValueError,
        ),
    ],
)
def test_decompose_dp_arguments(tr_decomposer_dp, sequence, motifs, kwargs, expected):
    if isinstance(expected, type) and issubclass(expected, Exception):
        with pytest.raises(expected):
            tr_decomposer_dp.decompose(sequence, motifs, **kwargs)
    else:
        decomposed_tr = tr_decomposer_dp.decompose(sequence, motifs, **kwargs)
        assert decomposed_tr == expected


def test_decompose_dp_invalid_sequence(tr_decomposer_dp):
    with pytest.raises(ValueError):
        tr_decomposer_dp.decompose("NNNNNN", "ACTG")


def test_decompose_rejects_non_string_sequence(tr_decomposer_dp):
    with pytest.raises(TypeError, match="Sequence must be a string"):
        tr_decomposer_dp.decompose(123, ["ACTG"])


def test_decompose_rejects_non_list_motifs(tr_decomposer_dp):
    with pytest.raises(TypeError, match="Motifs must be a list of strings"):
        tr_decomposer_dp.decompose("ACTGACTG", {"not": "a list"})


@pytest.mark.parametrize(
    "sequence, motifs, kwargs, expected",
    [
        (  # insertion tie-break
            "ACGTACGTTACGTAACGT",
            ["ACGT"],
            {"match_score": 2, "mismatch_score": -1, "insertion_score": -1, "deletion_score": -1, "verbose": True},
            ["ACGT", "ACGTT", "ACGTA", "ACGT"],
        ),
        (  # insertion tie-break
            "ACGTACGTTACGTAACGT",
            ["ACGT"],
            {"match_score": 2, "mismatch_score": -1, "insertion_score": -2, "deletion_score": -2, "verbose": True},
            ["ACGT", "ACGTT", "ACGTA", "ACGT"],
        ),
        (
            "ACCCAACCCACCCAACCCA",
            ["ACCCA"],
            {"match_score": 2, "mismatch_score": -1, "insertion_score": -1, "deletion_score": -1, "verbose": True},
            ["ACCCA", "ACCC", "ACCCA", "ACCCA"],
        ),
    ],
)
def test_decompose_dp_tie_break(tr_decomposer_dp, sequence, motifs, kwargs, expected):
    if isinstance(expected, type) and issubclass(expected, Exception):
        with pytest.raises(expected):
            tr_decomposer_dp.decompose(sequence, motifs, **kwargs)
    else:
        decomposed_tr = tr_decomposer_dp.decompose(sequence, motifs, **kwargs)
        assert decomposed_tr == expected
