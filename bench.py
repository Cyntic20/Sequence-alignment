import random, time
from Bio.Align import PairwiseAligner, substitution_matrices
from align import load_matrix, needleman_wunsch

B = load_matrix("data/BLOSUM62")
aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = aligner.extend_gap_score = -8
aligner.mode = "global"

AA = "ACDEFGHIKLMNPQRSTVWY"
random.seed(0)
print("length | ours (s) | BioPython (s) | scores match")
for L in [50, 100, 200, 400, 800]:
    a = "".join(random.choice(AA) for _ in range(L))
    b = "".join(random.choice(AA) for _ in range(L))
    t0 = time.perf_counter(); ours = needleman_wunsch(a, b, B, gap=-8)[0]; t1 = time.perf_counter()
    theirs = aligner.score(a, b); t2 = time.perf_counter()
    print(f"{L:6d} | {t1-t0:8.4f} | {t2-t1:13.5f} | {ours == theirs}")

