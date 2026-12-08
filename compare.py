from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from align import load_matrix, needleman_wunsch, smith_waterman

B = load_matrix("data/BLOSUM62")

def read(path):
    return str(next(SeqIO.parse(path, "fasta")).seq)

alpha = read("data/P69905.fasta")
beta = read("data/P68871.fasta")
myo = read("data/P02144.fasta")
gfp = read("data/P42212.fasta")

aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = aligner.extend_gap_score = -8

pairs = [("alpha vs beta", alpha, beta),
         ("alpha vs myoglobin", alpha, myo),
         ("alpha vs GFP", alpha, gfp)]

print("pair               | global | local | BioPython global | BioPython local")
for name, x, y in pairs:
    g = needleman_wunsch(x, y, B)[0]
    l = smith_waterman(x, y, B)[0]
    aligner.mode = "global"; bg = aligner.score(x, y)
    aligner.mode = "local"; bl = aligner.score(x, y)
    print(f"{name:18s} | {g:6d} | {l:5d} | {bg:16.0f} | {bl:15.0f}")
