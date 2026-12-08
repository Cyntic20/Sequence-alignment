from Bio.Align import PairwiseAligner, substitution_matrices
from align import load_matrix, needleman_wunsch, smith_waterman

B = load_matrix("data/BLOSUM62")

def test_hand_example():
    score, top, bottom, _ = needleman_wunsch("HEAGA", "HEGA", B, gap=-8)
    assert (score, top, bottom) == (15, "HEAGA", "HE-GA")

def test_matches_biopython():
    al = PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = al.extend_gap_score = -8
    a, b = "MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKQRQGHFSRQ"
    al.mode = "global"; assert needleman_wunsch(a, b, B)[0] == al.score(a, b)
    al.mode = "local";  assert smith_waterman(a, b, B)[0] == al.score(a, b)
