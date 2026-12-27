package helixmap;

import java.util.*;

/**
 * Uses the fact that reads come in pairs: both ends of one DNA fragment, facing each other, a few hundred
 * bases apart. That resolves repeats (one end lands in unique sequence) and lets a well-placed read rescue
 * its damaged mate.
 */
final class PairedAligner {
  record Insert(int lo, int hi, int median) {}
  static final int UNPAIRED = 17; // score cost of declaring that a pair is not a proper pair
  private final Aligner al;
  private final Insert ins;
  private final Genome g;
  long rescued;
  PairedAligner(Aligner al, Genome g, Insert ins) {
    this.al = al;
    this.g = g;
    this.ins = ins;
  }

  record Placed(Aligner.Hit hit, int mapq) {}
  record Result(Placed a, Placed b, boolean proper) {}

  Result align(byte[] r1, byte[] r2) {
    byte[] c1 = Dna.reverseComplement(r1), c2 = Dna.reverseComplement(r2);
    List<Aligner.Hit> h1 = al.align(r1, c1), h2 = al.align(r2, c2);
    long best = bestPair(h1, h2);
    if (best < 0) { // no sensible pair: look for each mate next to the other
      boolean x = rescue(h1, h2, r2, c2), y = rescue(h2, h1, r1, c1);
      if (x || y) best = bestPair(h1, h2);
    }
    int s1 = h1.isEmpty() ? 0 : h1.get(0).rank(), s2 = h2.isEmpty() ? 0 : h2.get(0).rank();
    if (best >= 0) {
      int i = (int) (best >> 16 & 0xffff), j = (int) (best & 0xffff),
          score = h1.get(i).rank() + h2.get(j).rank();
      if (score >= s1 + s2 - UNPAIRED)
        return new Result(new Placed(h1.get(i), pairQuality(h1, h2, i, j, r1.length, true)),
            new Placed(h2.get(j), pairQuality(h1, h2, i, j, r2.length, false)), true);
    }
    return new Result(single(h1, r1.length), single(h2, r2.length), false);
  }

  static Placed single(List<Aligner.Hit> h, int len) {
    return h.isEmpty()
        ? null
        : new Placed(
              h.get(0), quality(h.get(0).rank(), h.size() > 1 ? h.get(1).rank() : 0, h.get(0).score(), len));
  }

  /** MAPQ, 0-60: how sure we are of the position. Driven by the lead over the runner-up; a tie means 0. */
  static int quality(int best, int second, int score, int len) {
    double lead = Math.min(1, (best - second) / 12.0), solid = Math.min(1, score / (0.6 * len));
    return (int) Math.round(60 * lead * solid);
  }

  /**
   * With a pair, ambiguity is judged on the pair's total, but never credited more than 40 beyond the read's
   * own evidence.
   */
  private int pairQuality(List<Aligner.Hit> h1, List<Aligner.Hit> h2, int i, int j, int len, boolean first) {
    Aligner.Hit me = first ? h1.get(i) : h2.get(j);
    int chosen = h1.get(i).rank() + h2.get(j).rank(), second = 0, own = 0;
    for (int a = 0; a < h1.size(); a++)
      for (int b = 0; b < h2.size(); b++) {
        if (first ? a == i : b == j) continue; // same placement of this read: not a rival
        if (insert(h1.get(a), h2.get(b)) >= 0) second = Math.max(second, h1.get(a).rank() + h2.get(b).rank());
      }
    List<Aligner.Hit> mine = first ? h1 : h2;
    for (int k = 0; k < mine.size(); k++)
      if (k != (first ? i : j)) own = Math.max(own, mine.get(k).rank());
    int viaPair = quality(chosen, second, me.score(), len), alone = quality(me.rank(), own, me.score(), len);
    return Math.min(viaPair, Math.max(0, alone) + 40);
  }

  /**
   * Fragment length if the two hits face each other on one sequence within the expected distance, else -1.
   */
  int insert(Aligner.Hit a, Aligner.Hit b) {
    if (a.reverse() == b.reverse()) return -1;
    Aligner.Hit f = a.reverse() ? b : a, r = a.reverse() ? a : b;
    int len = r.refEnd() - f.refStart();
    return len >= ins.lo && len <= ins.hi && f.refStart() <= r.refStart() + 20
            && g.contigOf(f.refStart()) == g.contigOf(r.refStart())
        ? len
        : -1;
  }

  private long bestPair(List<Aligner.Hit> h1, List<Aligner.Hit> h2) {
    long best = -1;
    int top = -1, dist = 0;
    for (int i = 0; i < h1.size(); i++)
      for (int j = 0; j < h2.size(); j++) {
        int len = insert(h1.get(i), h2.get(j));
        if (len < 0) continue;
        int s = h1.get(i).rank() + h2.get(j).rank(), d = Math.abs(len - ins.median);
        if (s > top || s == top && d < dist) {
          top = s;
          dist = d;
          best = (long) i << 16 | j;
        }
      }
    return best;
  }

  /**
   * Smith-Waterman for the mate, restricted to where the fragment length says it must be.
   *  A weaker score is enough here: a chance match somewhere in 3 million bases is likely, one in this small
   * window is not.
   */
  private boolean rescue(List<Aligner.Hit> anchors, List<Aligner.Hit> mates, byte[] m, byte[] mrc) {
    if (anchors.isEmpty() || ins.hi <= 0) return false;
    Aligner.Hit a = anchors.get(0);
    if (anchors.size() > 1 && anchors.get(1).rank() == a.rank()) return false;
    int c = g.contigOf(a.refStart()), lo, hi;
    if (!a.reverse()) {
      lo = a.refStart() + ins.lo - m.length;
      hi = a.refStart() + ins.hi - m.length;
    } else {
      lo = a.refEnd() - ins.hi;
      hi = a.refEnd() - ins.lo;
    }
    lo = Math.max(lo, g.start[c] - 10);
    hi = Math.min(hi, g.start[c + 1] - m.length + 10);
    if (hi < lo) return false;
    Aligner.Hit h = al.smithWaterman(
        a.reverse() ? m : mrc, lo, hi, g.start[c], g.start[c + 1], !a.reverse(), Aligner.MIN_RESCUE_SCORE);
    if (h == null) return false;
    Aligner.add(mates, h);
    mates.sort(Aligner.ORDER);
    rescued++;
    return true;
  }

  /**
   * Learns the fragment length from confidently placed pairs: quartiles plus three times their spread, as
   * BWA does.
   */
  static Insert estimate(Aligner al, Genome g, List<Fastq.Read[]> sample) {
    int[] v = new int[sample.size()];
    int n = 0;
    PairedAligner any = new PairedAligner(al, g, new Insert(30, 5000, 0));
    for (Fastq.Read[] p : sample) {
      byte[] a = Dna.encode(p[0].bases()), b = Dna.encode(p[1].bases());
      Placed x = single(al.align(a, Dna.reverseComplement(a)), a.length),
             y = single(al.align(b, Dna.reverseComplement(b)), b.length);
      if (x == null || y == null || x.mapq < 50 || y.mapq < 50) continue;
      int len = any.insert(x.hit, y.hit);
      if (len > 0) v[n++] = len;
    }
    if (n < 25) return new Insert(30, 1000, 300);
    Arrays.sort(v, 0, n);
    int q1 = v[n / 4], q3 = v[n * 3 / 4], iqr = q3 - q1;
    return new Insert(Math.max(30, q1 - 3 * iqr), q3 + 3 * iqr, v[n / 2]);
  }
}
