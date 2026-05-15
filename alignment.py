"""
Pairwise Sequence Alignment — Needleman-Wunsch Algorithm

Implements global pairwise alignment using dynamic programming with
numpy. No external alignment libraries used.
"""

import numpy as np
from typing import Tuple


def needleman_wunsch(
    seq1: str,
    seq2: str,
    match: int = 1,
    mismatch: int = -1,
    gap: int = -2,
) -> Tuple[str, str, int]:
    """
    Perform global pairwise alignment using the Needleman-Wunsch algorithm.

    Parameters
    ----------
    seq1 : str
        First DNA/protein sequence.
    seq2 : str
        Second DNA/protein sequence.
    match : int
        Score for a matching pair (default 1).
    mismatch : int
        Penalty for a mismatching pair (default -1).
    gap : int
        Penalty for introducing a gap (default -2).

    Returns
    -------
    aligned_seq1 : str
        First sequence with gaps inserted.
    aligned_seq2 : str
        Second sequence with gaps inserted.
    score : int
        Optimal alignment score.

    Algorithm
    ---------
    1. Build an (m+1) x (n+1) scoring matrix F where F[i][j] holds the
       best score aligning seq1[:i] with seq2[:j].
    2. Fill the matrix using the recurrence:
         F[i][j] = max(
             F[i-1][j-1] + s(seq1[i-1], seq2[j-1]),   # diagonal
             F[i-1][j]   + gap,                         # up (gap in seq2)
             F[i][j-1]   + gap,                         # left (gap in seq1)
         )
       where s() returns `match` if the characters are equal, else `mismatch`.
    3. Traceback from F[m][n] to F[0][0] to recover the alignment.
    """
    seq1 = seq1.upper()
    seq2 = seq2.upper()
    m, n = len(seq1), len(seq2)

    # --- Step 1: Initialize scoring matrix and traceback matrix ---
    # Scores
    F = np.zeros((m + 1, n + 1), dtype=int)

    # Traceback pointers: 0 = diagonal, 1 = up, 2 = left
    traceback = np.zeros((m + 1, n + 1), dtype=int)

    # First column: gaps in seq2
    for i in range(1, m + 1):
        F[i][0] = F[i - 1][0] + gap
        traceback[i][0] = 1  # came from up

    # First row: gaps in seq1
    for j in range(1, n + 1):
        F[0][j] = F[0][j - 1] + gap
        traceback[0][j] = 2  # came from left

    # --- Step 2: Fill the matrix ---
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag_score = F[i - 1][j - 1] + match
            else:
                diag_score = F[i - 1][j - 1] + mismatch

            up_score = F[i - 1][j] + gap
            left_score = F[i][j - 1] + gap

            best = max(diag_score, up_score, left_score)
            F[i][j] = best

            if best == diag_score:
                traceback[i][j] = 0
            elif best == up_score:
                traceback[i][j] = 1
            else:
                traceback[i][j] = 2

    # --- Step 3: Traceback ---
    aligned1: list[str] = []
    aligned2: list[str] = []
    i, j = m, n

    while i > 0 or j > 0:
        if i > 0 and j > 0 and traceback[i][j] == 0:
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and traceback[i][j] == 1:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    aligned_seq1 = "".join(reversed(aligned1))
    aligned_seq2 = "".join(reversed(aligned2))

    return aligned_seq1, aligned_seq2, int(F[m][n])


def compute_identity(aligned_seq1: str, aligned_seq2: str) -> float:
    """
    Compute percent identity between two aligned sequences.

    Identity = (number of matching positions / alignment length) * 100
    Gaps are not counted as matches.
    """
    if len(aligned_seq1) != len(aligned_seq2):
        raise ValueError("Aligned sequences must be the same length.")

    length = len(aligned_seq1)
    if length == 0:
        return 0.0

    matches = sum(
        1
        for a, b in zip(aligned_seq1, aligned_seq2)
        if a == b and a != "-"
    )
    return (matches / length) * 100


def format_alignment(aligned_seq1: str, aligned_seq2: str, width: int = 60) -> str:
    """
    Format an alignment for display.

    Produces a three-line block per row:
      seq1 line
      match line (| for match, . for mismatch, space for gap)
      seq2 line
    """
    mid: list[str] = []
    for a, b in zip(aligned_seq1, aligned_seq2):
        if a == b and a != "-":
            mid.append("|")
        elif a == "-" or b == "-":
            mid.append(" ")
        else:
            mid.append(".")
    midline = "".join(mid)

    lines: list[str] = []
    for start in range(0, len(aligned_seq1), width):
        end = start + width
        lines.append(f"Seq1  {aligned_seq1[start:end]}")
        lines.append(f"      {midline[start:end]}")
        lines.append(f"Seq2  {aligned_seq2[start:end]}")
        lines.append("")

    return "\n".join(lines)
