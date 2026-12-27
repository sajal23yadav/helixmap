package helixmap;

/**
 * Sorts all suffixes of a sequence by prefix doubling: O(n log n) with radix sort.
 *
 * If suffixes are already ranked by their first k letters, then the pair (rank[i], rank[i+k]) ranks them by
 * their first 2k letters. So k = 1, 2, 4, 8 ... until every rank is unique. Comparing suffixes letter by
 * letter instead would be hopeless on repetitive DNA.
 */
final class SuffixArray {
  private SuffixArray() {}

  /**
   * Returns the order of the n+1 suffixes of text + terminator; the empty suffix comes first. Codes must be
   * 0..3.
   */
  static int[] build(byte[] text) {
    int n = text.length + 1;
    int[] sa = new int[n], rank = new int[n], tmp = new int[n], next = new int[n];
    for (int i = 0; i < n - 1; i++) rank[i] = text[i] + 1; // terminator keeps rank 0, below every base
    int classes = 5;
    int[] count = new int[Math.max(n, classes) + 1];
    for (int r : rank) count[r]++;
    for (int c = 1; c < classes; c++) count[c] += count[c - 1];
    for (int i = n - 1; i >= 0; i--) sa[--count[rank[i]]] = i;

    for (int k = 1;; k <<= 1) {
      // Order by second key: suffixes with nothing after k letters go first, the rest follow the current
      // order.
      int p = 0;
      for (int i = n - k; i < n; i++)
        if (i >= 0) tmp[p++] = i;
      for (int i = 0; i < n; i++)
        if (sa[i] >= k) tmp[p++] = sa[i] - k;
      // Stable counting sort by first key keeps that order within equal first keys.
      java.util.Arrays.fill(count, 0, classes + 1, 0);
      for (int r : rank) count[r]++;
      for (int c = 1; c < classes; c++) count[c] += count[c - 1];
      for (int i = n - 1; i >= 0; i--) sa[--count[rank[tmp[i]]]] = tmp[i];
      // New ranks: equal only if both halves are equal.
      int r = 0;
      next[sa[0]] = 0;
      for (int i = 1; i < n; i++) {
        int a = sa[i - 1], b = sa[i];
        boolean same = rank[a] == rank[b] && (a + k < n ? rank[a + k] : -1) == (b + k < n ? rank[b + k] : -1);
        next[b] = same ? r : ++r;
      }
      int[] t = rank;
      rank = next;
      next = t;
      classes = r + 1;
      if (classes == n) return sa;
    }
  }
}
