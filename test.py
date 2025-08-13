def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-2):
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]

    # Initialize first row and column
    for i in range(m + 1):
        dp[i][0] = i * gap
    for j in range(n + 1):
        dp[0][j] = j * gap

    # Fill DP matrix
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            score = match if seq1[i - 1] == seq2[j - 1] else mismatch
            dp[i][j] = max(
                dp[i - 1][j - 1] + score,
                dp[i - 1][j] + gap,
                dp[i][j - 1] + gap
            )

    # Traceback
    align1, align2 = "", ""
    i, j = m, n
    while i > 0 and j > 0:
        score = match if seq1[i - 1] == seq2[j - 1] else mismatch
        if dp[i][j] == dp[i - 1][j - 1] + score:
            align1 = seq1[i - 1] + align1
            align2 = seq2[j - 1] + align2
            i -= 1
            j -= 1
        elif dp[i][j] == dp[i - 1][j] + gap:
            align1 = seq1[i - 1] + align1
            align2 = "-" + align2
            i -= 1
        else:
            align1 = "-" + align1
            align2 = seq2[j - 1] + align2
            j -= 1

    # Add remaining gaps
    while i > 0:
        align1 = seq1[i - 1] + align1
        align2 = "-" + align2
        i -= 1
    while j > 0:
        align1 = "-" + align1
        align2 = seq2[j - 1] + align2
        j -= 1

    return align1, align2, dp[m][n]

def smith_waterman(seq1, seq2, match=1, mismatch=-1, gap=-2):
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    max_score, max_pos = 0, (0, 0)

    # Fill DP matrix
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            score = match if seq1[i - 1] == seq2[j - 1] else mismatch
            dp[i][j] = max(
                0,
                dp[i - 1][j - 1] + score,
                dp[i - 1][j] + gap,
                dp[i][j - 1] + gap
            )
            if dp[i][j] > max_score:
                max_score = dp[i][j]
                max_pos = (i, j)

    # Traceback
    i, j = max_pos
    align1, align2 = "", ""
    while i > 0 and j > 0 and dp[i][j] != 0:
        score = match if seq1[i - 1] == seq2[j - 1] else mismatch
        if dp[i][j] == dp[i - 1][j - 1] + score:
            align1 = seq1[i - 1] + align1
            align2 = seq2[j - 1] + align2
            i -= 1
            j -= 1
        elif dp[i][j] == dp[i - 1][j] + gap:
            align1 = seq1[i - 1] + align1
            align2 = "-" + align2
            i -= 1
        else:
            align1 = "-" + align1
            align2 = seq2[j - 1] + align2
            j -= 1

    return align1, align2, max_score

def test_alignment_algorithms():
    print("=== Global Alignment: Needleman-Wunsch ===")
    test_cases = [
    ("AGTA", "ATA", "basic match/mismatch/gap"),
    ("", "", "empty strings"),
    ("A", "", "one empty sequence"),
    ("AAAA", "TTTT", "all mismatches"),
    ("ACGTACGT", "ACGCGT", "insertion/deletion test"),
    ("GATTACA", "GCATGCU", "biological example"),
    ("A"*50, "A"*50, "long identical sequences"),
    ("ACTG", "ACTG", "perfect match"),
    ("ACGTCGTA", "GTCGTACG", "scrambled"),
    ]


    for s1, s2, desc in test_cases:
        print(f"\n[{desc}]")
        a1, a2, score = needleman_wunsch(s1, s2, match=1, mismatch=-1, gap=-2)
        print(f"Input:   {s1} vs {s2}")
        print(f"Align 1: {a1}")
        print(f"Align 2: {a2}")
        print(f"Score:   {score}")

    print("\n=== Local Alignment: Smith-Waterman ===")
    for s1, s2, desc in test_cases:
        print(f"\n[{desc}]")
        a1, a2, score = smith_waterman(s1, s2, match=1, mismatch=-1, gap=-2)
        print(f"Input:   {s1} vs {s2}")
        print(f"Align 1: {a1}")
        print(f"Align 2: {a2}")
        print(f"Score:   {score}")
if __name__ == "__main__":
    test_alignment_algorithms() 