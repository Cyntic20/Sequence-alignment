def load_matrix(path):
    """Parse an NCBI-style matrix file (e.g BLOSUM62)into {(a,b): score}."""
    rows = [ln.split() for ln in open(path) if ln.strip() and not ln.startswith("#")]
    cols = rows[0]
    matrix = {}
    for row in rows[1:]:
        a, scores = row[0], row[1:]
        for b, s in zip(cols, scores):
            matrix[(a, b)] =int(s)
    return matrix
def needleman_wunsch(a, b, sub, gap=-8):
    """Global alignment, linear gap. gap is negative, added per gap position."""
    n, m  = len(a), len(b)
    F = [[0] * (m+1) for _ in range(n + 1)]
    ptr = [[None] * (m + 1) for _ in range (n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * gap; ptr[i][0] = "U"
    for j in range(1, m + 1):
        F[0][j] = j * gap; ptr[0][j] = "L"
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [ 
                (F[i - 1][j-1] + sub[(a[i -1 ], b[j - 1])], "D"),
                (F[i - 1][j] + gap, "U"),
                (F[i][j - 1] + gap, "L"),
            ]
            F[i][j], ptr[i][j] = max(options, key=lambda t: t[0])
    top, bottom = traceback(ptr, a, b, n, m)
    return F[n][m], top, bottom, F
def traceback(ptr, a, b, i, j, stop_at_zero=None):
    """Walk the pointer table back from (i, j).Returns the two aligned strings."""
    top, bottom = [], []
    while i > 0 or j > 0: 
        if stop_at_zero is not None and stop_at_zero[i][j] == 0:
           break 
        move = ptr[i][j]
        if move == "D":
            top.append(a[i - 1]); bottom.append(b[j - 1]); i -= 1; j -= 1
        elif move == "U":
            top.append(a[i - 1]); bottom.append("-"); i -= 1
        else:
            top.append("-"); bottom.append(b[j - 1]); j -= 1
    return "".join(reversed(top)), "".join(reversed(bottom))

def smith_waterman(a, b, sub, gap=-8):
    """Local alignment, linear gap. Returns (score, top, bottom)."""
    n, m = len(a), len(b)
    H = [[0] * (m + 1) for _ in range(n + 1)]
    ptr = [[None] * (m + 1) for _ in range(n + 1)]
    best, best_pos = 0, (0, 0)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [
                (0, None),
                (H[i - 1][j - 1] + sub[(a[i - 1], b[j - 1])], "D"),
                (H[i - 1][j] + gap, "U"),
                (H[i][j - 1] + gap, "L"),
            ]
            H[i][j], ptr[i][j] = max(options, key=lambda t: t[0])
            if H[i][j] > best:
                best, best_pos = H[i][j], (i, j)
    top, bottom = traceback(ptr, a, b, *best_pos, stop_at_zero=H)
    return best, top, bottom



NEG_INF = float("-inf")


def gotoh_global_alignment(a, b, sub, gap_open=-11, gap_extend=-1):
    """Global alignment with affine gaps. Returns (score, top, bottom).
    M: ends with a[i] paired to b[j]; X: a[i] against a gap; Y: gap against b[j]."""
    n, m = len(a), len(b)
    M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    X = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = gap_open + (i - 1) * gap_extend
    for j in range(1, m + 1):
        Y[0][j] = gap_open + (j - 1) * gap_extend
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i][j] = max(M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1]) + sub[(a[i-1], b[j-1])]
            X[i][j] = max(M[i-1][j] + gap_open, X[i-1][j] + gap_extend, Y[i-1][j] + gap_open)
            Y[i][j] = max(M[i][j-1] + gap_open, Y[i][j-1] + gap_extend, X[i][j-1] + gap_open)

    T = {"M": M, "X": X, "Y": Y}
    state = max("MXY", key=lambda k: T[k][n][m])
    score = T[state][n][m]
    i, j, top, bottom = n, m, [], []
    while i > 0 or j > 0:
        if state == "M":
            prev = max("MXY", key=lambda k: T[k][i-1][j-1])
            top.append(a[i-1]); bottom.append(b[j-1]); i -= 1; j -= 1
        elif state == "X":
            cands = {"M": M[i-1][j] + gap_open, "X": X[i-1][j] + gap_extend, "Y": Y[i-1][j] + gap_open}
            prev = max(cands, key=cands.get) if i > 1 else "X"
            top.append(a[i-1]); bottom.append("-"); i -= 1
            if i == 0: prev = "Y"
        else:
            cands = {"M": M[i][j-1] + gap_open, "Y": Y[i][j-1] + gap_extend, "X": X[i][j-1] + gap_open}
            prev = max(cands, key=cands.get) if j > 1 else "Y"
            top.append("-"); bottom.append(b[j-1]); j -= 1
            if j == 0: prev = "X"
        state = prev
    return score, "".join(reversed(top)), "".join(reversed(bottom))


def gotoh_local_score(a, b, sub, gap_open=-11, gap_extend=-1):
    n, m = len(a), len(b)
    M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    X = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    best = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i][j] = max(M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1], 0) + sub[(a[i-1], b[j-1])]
            X[i][j] = max(M[i-1][j] + gap_open, X[i-1][j] + gap_extend, Y[i-1][j] + gap_open)
            Y[i][j] = max(M[i][j-1] + gap_open, Y[i][j-1] + gap_extend, X[i][j-1] + gap_open)
            best = max(best, M[i][j])
    return best

def gotoh_local_score(a, b, sub, gap_open=-11, gap_extend=-1):
    n, m = len(a), len(b)
    M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    X = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    best = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i][j] = max(M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1], 0) + sub[(a[i-1], b[j-1])]
            X[i][j] = max(M[i-1][j] + gap_open, X[i-1][j] + gap_extend, Y[i-1][j] + gap_open)
            Y[i][j] = max(M[i][j-1] + gap_open, Y[i][j-1] + gap_extend, X[i][j-1] + gap_open)
            best = max(best, M[i][j])
    return best
