package helixmap;

import java.io.*;
import java.nio.file.*;

/**
 * FM-index: a compressed full-text index built from the Burrows-Wheeler transform (the idea behind BWA and
 * Bowtie). It counts the occurrences of any pattern of length m in O(m) steps, no matter how long the genome
 * is.
 *
 * Memory layout: 64 rows of the BWT per block of 4 longs (32 bytes, half a cache line):
 *   [0] running count of A | C << 32    [1] running count of G | T << 32    [2] low bit of each base    [3]
 * high bit so one rank query touches one block: read a counter, mask two bit-planes, popcount.
 */
final class FmIndex {
  static final int SAMPLE = 16; // keep every 16th suffix-array value; walk to recover the rest
  final Genome genome;
  private final int rows, dollar;
  private final int[] c = new int[5];
  private final long[] blocks, marks;
  private final int[] markRank, samples;

  FmIndex(Genome g) {
    genome = g;
    byte[] text = g.seq.clone();
    java.util.Random rnd = new java.util.Random(1);
    for (int i = 0; i < text.length; i++)
      if (text[i] > 3)
        text[i] = (byte) rnd.nextInt(4); // N in the reference: index something random, still scored as N
    int[] sa = SuffixArray.build(text);
    rows = sa.length;
    blocks = new long[(rows / 64 + 1) * 4];
    marks = new long[rows / 64 + 1];
    markRank = new int[rows / 64 + 1];
    samples = new int[text.length / SAMPLE + 1];
    int[] seen = new int[4];
    int dol = -1, ns = 0;
    for (int i = 0; i < rows; i++) {
      int b = (i >>> 6) * 4;
      if ((i & 63) == 0) {
        blocks[b] = seen[0] | (long) seen[1] << 32;
        blocks[b + 1] = seen[2] | (long) seen[3] << 32;
        markRank[i >>> 6] = ns;
      }
      if (sa[i] % SAMPLE == 0) {
        marks[i >>> 6] |= 1L << i;
        samples[ns++] = sa[i];
      }
      if (sa[i] == 0) {
        dol = i;
        continue;
      }
      int x = text[sa[i] - 1];
      seen[x]++;
      blocks[b + 2] |= (long) (x & 1) << i;
      blocks[b + 3] |= (long) (x >> 1) << i;
    }
    if ((rows & 63) == 0) {
      int b = (rows >>> 6) * 4;
      blocks[b] = seen[0] | (long) seen[1] << 32;
      blocks[b + 1] = seen[2] | (long) seen[3] << 32;
    }
    dollar = dol;
    c[0] = 1;
    for (int i = 0; i < 4; i++) c[i + 1] = c[i] + seen[i];
  }

  /** How often base b occurs in the first `row` rows of the BWT. */
  private int occ(int b, int row) {
    int k = (row >>> 6) * 4;
    long lo = blocks[k + 2], hi = blocks[k + 3];
    long bits = ((b & 1) == 0 ? ~lo : lo) & ((b & 2) == 0 ? ~hi : hi)
        & ((1L << row) - 1); // Java shifts by row mod 64
    int n = (int) (blocks[k + (b >> 1)] >>> ((b & 1) << 5)) + Long.bitCount(bits);
    return b == 0 && (row & ~63) <= dollar && dollar < row
        ? n - 1
        : n; // the terminator is stored as an A; do not count it
  }

  /**
   * One step of backward search. If rows [lo, hi) are the suffixes starting with P, returns the rows starting
   * with bP, packed as lo | hi << 32. Empty when lo >= hi.
   */
  long extend(long range, int b) {
    return (long) (c[b] + occ(b, (int) range)) | (long) (c[b] + occ(b, (int) (range >>> 32))) << 32;
  }
  long all() { return (long) rows << 32; }
  static int size(long range) { return (int) (range >>> 32) - (int) range; }

  /**
   * Genome position of a row: step backwards through the text until a sampled row, at most SAMPLE-1 steps.
   */
  int locate(int row) {
    int steps = 0;
    while ((marks[row >>> 6] >>> row & 1) == 0) {
      int k = (row >>> 6) * 4, b = (int) (blocks[k + 2] >>> row & 1) | (int) (blocks[k + 3] >>> row & 1) << 1;
      row = c[b] + occ(b, row);
      steps++;
    }
    return samples[markRank[row >>> 6] + Long.bitCount(marks[row >>> 6] & ((1L << row) - 1))] + steps;
  }

  /** Exact occurrences of a pattern; the plain textbook use of the index. */
  int count(byte[] p) {
    long r = all();
    for (int i = p.length - 1; i >= 0; i--) {
      if (p[i] > 3) return 0;
      r = extend(r, p[i]);
      if (size(r) <= 0) return 0;
    }
    return size(r);
  }

  long bytes() { return blocks.length * 8L + marks.length * 8L + markRank.length * 4L + samples.length * 4L; }
}
