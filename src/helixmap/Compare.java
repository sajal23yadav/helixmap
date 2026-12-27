package helixmap;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Measures results against an answer key (simulation) or against another program's output (real data). */
final class Compare {
  private static void each(Path sam, java.util.function.Consumer<Sam.Rec> f) throws IOException {
    try (BufferedReader in = Files.newBufferedReader(sam, java.nio.charset.StandardCharsets.ISO_8859_1)) {
      for (String l; (l = in.readLine()) != null;)
        if (!l.startsWith("@")) {
          Sam.Rec r = Sam.parse(l);
          if (r.primary()) f.accept(r);
        }
    }
  }

  /**
   * Reads named s<i>_<pos1>_<pos2> by the simulator. Within 20 bases counts as correct, since clipping can
   * shift the ends.
   */
  static void truth(Path sam) throws IOException {
    long[] t = new long[6];
    long[][] byQ = new long[7][2];
    each(sam, r -> {
      t[0]++;
      if (!r.mapped()) return;
      t[1]++;
      String[] p = r.name().split("_");
      boolean ok = Math.abs(r.unclippedStart() - Integer.parseInt(p[r.mate()])) <= 20;
      if (ok) t[2]++;
      if (r.mapq() >= 20) {
        t[3]++;
        if (!ok) t[4]++;
      }
      byQ[Math.min(6, r.mapq() / 10)][ok ? 0 : 1]++;
    });
    System.out.printf(
        "%,d reads: %.3f%% mapped, %.3f%% at the right place; MAPQ>=20: %.3f%% of reads, %d wrong (%.5f%%)%n",
        t[0], 100.0 * t[1] / t[0], 100.0 * t[2] / t[0], 100.0 * t[3] / t[0], t[4],
        100.0 * t[4] / Math.max(1, t[3]));
    for (int q = 0; q < 7; q++)
      System.out.printf("   MAPQ %2d+: %,9d right %,7d wrong%n", q * 10, byQ[q][0], byQ[q][1]);
  }

  /** Agreement of two aligners on the same real reads. */
  static void sams(Path ours, Path theirs) throws IOException {
    Map<String, int[]> other = new HashMap<>();
    each(theirs,
        r
        -> other.put(r.name() + "/" + r.mate(), new int[] {r.mapped() ? r.unclippedStart() : -1, r.mapq()}));
    long[] n = new long[7];
    each(ours, r -> {
      int[] o = other.get(r.name() + "/" + r.mate());
      if (o == null) return;
      n[0]++;
      if (r.mapped()) n[1]++;
      if (o[0] >= 0) n[2]++;
      boolean same = r.mapped() && o[0] >= 0 && Math.abs(o[0] - r.unclippedStart()) <= 20;
      if (o[1] >= 20) {
        n[3]++;
        if (same)
          n[4]++;
        else if (!r.mapped())
          n[5]++;
      }
      if (o[1] >= 20 && r.mapped() && r.mapq() >= 20) {
        n[6]++;
      }
    });
    long bothConfidentSame = both(ours, other);
    System.out.printf(
        "%,d reads. mapped: ours %.2f%%, other %.2f%%%n", n[0], 100.0 * n[1] / n[0], 100.0 * n[2] / n[0]);
    System.out.printf(
        "of %,d reads the other places confidently (MAPQ>=20): same place %.3f%%, unmapped by us %.3f%%%n",
        n[3], 100.0 * n[4] / n[3], 100.0 * n[5] / n[3]);
    System.out.printf(
        "both confident: %,d reads, same place %.4f%%%n", n[6], 100.0 * bothConfidentSame / n[6]);
  }
  private static long both(Path ours, Map<String, int[]> other) throws IOException {
    long[] n = {0};
    each(ours, r -> {
      int[] o = other.get(r.name() + "/" + r.mate());
      if (o != null && o[1] >= 20 && r.mapped() && r.mapq() >= 20
          && Math.abs(o[0] - r.unclippedStart()) <= 20)
        n[0]++;
    });
    return n[0];
  }

  /** Precision and recall of variant calls. Each file is a VCF, or the simulator's truth.tsv. */
  static void variants(Path ours, Path theirs, double minQual) throws IOException {
    for (boolean snp : new boolean[] {true, false}) {
      Set<String> a = load(ours, snp, 0), b = load(theirs, snp, minQual), both = new HashSet<>(a);
      both.retainAll(b);
      double p = (double) both.size() / Math.max(1, a.size()),
             r = (double) both.size() / Math.max(1, b.size());
      System.out.printf("%-6s ours %,6d  reference %,6d  shared %,6d  precision %.4f  recall %.4f  F1 %.4f%n",
          snp ? "SNPs" : "indels", a.size(), b.size(), both.size(), p, r, 2 * p * r / Math.max(1e-9, p + r));
    }
  }
  static Set<String> load(Path f, boolean snp, double minQual) throws IOException {
    Set<String> s = new HashSet<>();
    boolean vcf = !f.toString().endsWith(".tsv");
    for (String l : Files.readAllLines(f)) {
      if (l.startsWith("#")) continue;
      String[] x = l.split("\t");
      int pos = vcf ? Integer.parseInt(x[1]) - 1 : Integer.parseInt(x[0]);
      String ref = vcf ? x[3] : x[1], alt = vcf ? x[4] : x[2];
      if (vcf && !x[5].equals(".") && Double.parseDouble(x[5]) < minQual) continue;
      if (alt.contains(",")) alt = alt.substring(0, alt.indexOf(','));
      // Same variant, shortest notation: "CAA>CA" and "CA>C" are one event.
      while (ref.length() > 1 && alt.length() > 1
          && ref.charAt(ref.length() - 1) == alt.charAt(alt.length() - 1)) {
        ref = ref.substring(0, ref.length() - 1);
        alt = alt.substring(0, alt.length() - 1);
      }
      if ((ref.length() == 1 && alt.length() == 1) == snp) s.add(pos + ref + ">" + alt);
    }
    return s;
  }
}
