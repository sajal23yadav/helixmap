package helixmap;

import java.util.*;

/**
 * Finds where one read comes from: seed, group, extend.
 *  1. SEED    exact matches of at least MIN_SEED bases, found with the FM-index. Cheap, and removes 99.99% of
 * the genome.
 *  2. GROUP   hits on nearly the same diagonal (genome position - read position) support the same placement.
 *  3. EXTEND  score the best groups properly with banded Smith-Waterman, which allows mismatches, gaps and
 * clipping. Not thread-safe: each worker owns one Aligner. The FM-index underneath is shared and immutable.
 */
final class Aligner {
  static final int MATCH = 1, MISMATCH = 4, GAP_OPEN = 6, GAP_EXTEND = 1,
                   END_BONUS = 5; // same scoring as BWA-MEM's defaults
  static final int MIN_SCORE = 30, MIN_RESCUE_SCORE = 20, MIN_SEED = 15, SEED_STEP = 4, BAND = 12,
                   MAX_EXTEND = 12;

  /**
   * A placement. [refStart, refEnd) in genome coordinates. rank = score plus bonuses for reaching the read's
   * ends.
   */
  record Hit(boolean reverse, int refStart, int refEnd, int score, int rank, int edits, String cigar) {}

  private final FmIndex fm;
  private final byte[] ref;
  private final Genome g;
  private final int maxOcc;
  private long[] seeds = new long[4096];
  private int nSeeds;
  private int[] stamp = new int[512];
  private int stampId;
  private int[] h = new int[256], f = new int[256];
  private byte[] trace = new byte[1 << 16];
  long cells; // DP cells computed: the main cost, used in the benchmark

  Aligner(FmIndex fm) { this(fm, 64); }
  Aligner(FmIndex fm, int maxOcc) {
    this.fm = fm;
    this.g = fm.genome;
    this.ref = g.seq;
    this.maxOcc = maxOcc;
  }

  /** All good placements of a read, best first. */
  List<Hit> align(byte[] read, byte[] rc) {
    List<long[]> groups = new ArrayList<>(); // {coverage, min diagonal, max diagonal, strand}
    if (stamp.length < read.length) stamp = new int[read.length * 2];
    collect(read, 0, groups);
    collect(rc, 1, groups);
    groups.sort((a, b)
                    -> a[0] != b[0] ? Long.compare(b[0], a[0])
            : a[1] != b[1]          ? Long.compare(a[1], b[1])
                                    : Long.compare(a[3], b[3]));
    List<Hit> hits = new ArrayList<>();
    for (int i = 0; i < groups.size() && i < (maxOcc > 64 ? maxOcc : MAX_EXTEND); i++) {
      long[] x = groups.get(i);
      if (x[0] * 2 < groups.get(0)[0]) break; // supported by less than half the bases of the best group
      Hit hit = extend(x[3] == 0 ? read : rc, (int) x[1], (int) x[2], x[3] == 1);
      if (hit != null) add(hits, hit);
    }
    hits.sort(ORDER);
    return hits;
  }
  static final Comparator<Hit> ORDER = (a, b)
      -> a.rank != b.rank        ? b.rank - a.rank
      : a.refStart != b.refStart ? Integer.compare(a.refStart, b.refStart)
                                 : Boolean.compare(a.reverse, b.reverse);

  /** Two groups can converge on one placement; keep the better copy. */
  static void add(List<Hit> hits, Hit n) {
    for (int i = 0; i < hits.size(); i++) {
      Hit o = hits.get(i);
      if (o.reverse == n.reverse && (o.refStart == n.refStart || o.refEnd == n.refEnd)) {
        if (n.rank > o.rank) hits.set(i, n);
        return;
      }
    }
    hits.add(n);
  }

  /**
   * Searches backwards from several end points, each time extending to the left as far as the genome agrees.
   */
  private void collect(byte[] r, int strand, List<long[]> groups) {
    nSeeds = 0;
    int prevStart = Integer.MAX_VALUE;
    for (int end = r.length; end >= MIN_SEED; end -= SEED_STEP) {
      long range = fm.all();
      int i = end;
      while (i > 0 && r[i - 1] < 4) {
        long nx = fm.extend(range, r[i - 1]);
        if (FmIndex.size(nx) <= 0) break;
        range = nx;
        i--;
      }
      if (end - i < MIN_SEED || i == prevStart)
        continue; // same start as the previous, longer seed: nothing new
      prevStart = i;
      int size = FmIndex.size(range),
          step = Math.max(1, size / maxOcc); // repeats: sample evenly instead of locating thousands
      for (int k = 0, row = (int) range; k < maxOcc && row < (int) (range >>> 32); k++, row += step) {
        if (nSeeds == seeds.length) seeds = Arrays.copyOf(seeds, nSeeds * 2);
        // diagonal can be slightly negative at the start of the genome, so shift it before packing
        seeds[nSeeds++] = (long) (fm.locate(row) - i + (1 << 20)) << 32 | (long) i << 16 | end;
      }
    }
    Arrays.sort(seeds, 0, nSeeds);
    for (int a = 0; a < nSeeds;) {
      int first = diag(a), last = first, covered = 0, b = a;
      stampId++;
      for (; b < nSeeds && diag(b) - last <= BAND && diag(b) - first <= 60; b++) {
        last = diag(b);
        for (int p = (int) (seeds[b] >> 16 & 0xffff); p < (seeds[b] & 0xffff); p++)
          if (stamp[p] != stampId) {
            stamp[p] = stampId;
            covered++;
          }
      }
      groups.add(new long[] {covered, first, last, strand});
      a = b;
    }
  }
  private int diag(int i) { return (int) (seeds[i] >> 32) - (1 << 20); }

  private Hit extend(byte[] r, int minDiag, int maxDiag, boolean reverse) {
    int mid = Math.max(0, Math.min(ref.length - 1, minDiag + r.length / 2)), contig = g.contigOf(mid),
        from = g.start[contig], to = g.start[contig + 1];
    if (minDiag == maxDiag && minDiag >= from && minDiag + r.length <= to) {
      // Fast path. With at most one mismatch the straight alignment is provably optimal: it loses at most 5
      // points, while any gap costs at least 7 and any clipping loses a base plus the 5-point end bonus.
      int bad = 0;
      for (int i = 0; i < r.length && bad < 2; i++) {
        int a = r[i], b = ref[minDiag + i];
        if (a > 3 || b > 3)
          bad = 2;
        else if (a != b)
          bad++;
      }
      if (bad < 2) {
        int s = r.length - bad * (MATCH + MISMATCH);
        return s < MIN_SCORE
            ? null
            : new Hit(reverse, minDiag, minDiag + r.length, s, s + 2 * END_BONUS, bad, r.length + "M");
      }
    }
    return smithWaterman(r, minDiag - BAND, maxDiag + BAND, from, to, reverse, MIN_SCORE);
  }

  /**
   * Banded local alignment with affine gaps (Gotoh). Rows are read positions, columns are diagonals lo..hi,
   * so moving straight down a column is a match/mismatch. Cost is read length x band width instead of read
   * length x genome.
   *
   * trace bits: 0-1 how H was reached (0 start, 1 diagonal, 2 deletion, 3 insertion), 2 deletion extends, 3
   * insertion extends.
   */
  Hit smithWaterman(byte[] r, int lo, int hi, int from, int to, boolean reverse, int minScore) {
    int w = hi - lo + 1, n = r.length;
    final int none = -1_000_000;
    if (h.length < w + 2) {
      h = new int[w * 2];
      f = new int[w * 2];
    }
    if (trace.length < n * w) trace = new byte[n * w * 2];
    // h[d] holds the previous row's score on diagonal d. Before the first base every start is allowed, with
    // the end bonus.
    for (int d = 0; d <= w; d++) {
      h[d] = d < w ? END_BONUS : none;
      f[d] = none;
    }
    int best = 0, bi = -1, bd = -1;
    cells += (long) n * w;
    for (int i = 0; i < n; i++) {
      int e = none, base = i * w, left = none, q = r[i];
      for (int d = 0; d < w; d++) {
        int j = lo + d + i;
        byte t = 0;
        int score;
        if (j < from || j >= to) {
          score = none;
          e = none;
          f[d] = none;
        } else {
          // insertion: read base without a genome base. Comes from the row above, one diagonal to the right.
          int open = h[d + 1] - GAP_OPEN - GAP_EXTEND, ext = f[d + 1] - GAP_EXTEND, ins;
          if (d + 1 >= w)
            ins = none;
          else if (ext > open) {
            ins = ext;
            t |= 8;
          } else
            ins = open;
          f[d] = ins;
          // deletion: genome base without a read base. Comes from this row, one diagonal to the left.
          open = left - GAP_OPEN - GAP_EXTEND;
          ext = e - GAP_EXTEND;
          if (ext > open) {
            e = ext;
            t |= 4;
          } else
            e = open;
          int b = ref[j], s = q > 3 || b > 3 ? -1 : q == b ? MATCH : -MISMATCH, diag = Math.max(h[d], 0) + s;
          boolean fresh = h[d] <= 0; // a local alignment may start here
          score = diag;
          t |= 1;
          if (fresh) t |= 16;
          if (e > score) {
            score = e;
            t = (byte) (t & ~3 | 2);
          }
          if (ins > score) {
            score = ins;
            t |= 3;
          }
          int total = score + (i == n - 1 ? END_BONUS : 0);
          if (total > best) {
            best = total;
            bi = i;
            bd = d;
          }
        }
        trace[base + d] = t;
        h[d] = score;
        left = score;
      }
    }
    if (bi < 0) return null;

    // Walk back from the best cell to recover the edits.
    StringBuilder rev = new StringBuilder();
    int i = bi, d = bd, state = 0, edits = 0, score = best - (bi == n - 1 ? END_BONUS : 0),
        refEnd = lo + bd + bi + 1;
    int matched = 0;
    while (i >= 0) {
      byte t = trace[i * w + d];
      if (state == 0) state = t & 3;
      if (state == 1) {
        int b = ref[lo + d + i];
        if (r[i] != b || b > 3)
          edits++;
        else
          matched++;
        rev.append('M');
        i--;
        state = 0;
        if ((t & 16) != 0) break;
      } else if (state == 2) {
        rev.append('D');
        edits++;
        d--;
        if ((t & 4) == 0) state = 0;
      } else {
        rev.append('I');
        edits++;
        if ((t & 8) == 0) state = 0;
        i--;
        d++;
      }
    }
    int clipStart = i + 1;
    if (clipStart == 0 && rev.charAt(rev.length() - 1) == 'M') score -= END_BONUS;
    if (score < minScore || matched == 0) return null;
    return new Hit(reverse, lo + d + i + 1, refEnd, score, best, edits, cigar(rev, clipStart, n - 1 - bi));
  }

  private static String cigar(StringBuilder rev, int clipStart, int clipEnd) {
    StringBuilder o = new StringBuilder();
    if (clipStart > 0) o.append(clipStart).append('S');
    for (int i = rev.length() - 1; i >= 0;) {
      char c = rev.charAt(i);
      int k = i;
      while (k >= 0 && rev.charAt(k) == c) k--;
      o.append(i - k).append(c);
      i = k;
    }
    if (clipEnd > 0) o.append(clipEnd).append('S');
    return o.toString();
  }
}
