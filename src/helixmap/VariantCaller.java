package helixmap;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/**
 * Finds where the sample differs from the reference, for organisms with one copy of each gene (bacteria).
 *
 * Model: a base with Phred quality q is wrong with probability e = 10^(-q/10). Compare two explanations of
 * one column: "the sample has the reference base" and "the sample has base x". Each read showing b multiplies
 * the likelihood of b by (1-e) instead of e/3, so everything reduces to one number per base: D[b] = sum of
 * log((1-e) / (e/3)). The evidence for x over the reference is then D[x] - D[ref].
 */
final class VariantCaller {
  record Variant(String contig, int pos, String ref, String alt, double qual, int depth, int altDepth) {
    String key() { return contig + ":" + pos + ":" + ref + ">" + alt; }
    boolean snp() { return ref.length() == 1 && alt.length() == 1; }
  }
  static final int MIN_MAPQ = 20, MIN_BASEQ = 13, MIN_DEPTH = 5;
  static final double MIN_QUAL = 30, MIN_SNP_FRACTION = 0.8, MIN_INDEL_FRACTION = 0.6;
  private final Genome g;
  private final float[][] d;
  private final int[][] fwd, rev;
  private final int[] depth;
  private final Map<String, Integer> contig = new HashMap<>();
  private final Map<Long, Map<String, int[]>> indels = new HashMap<>();

  VariantCaller(Genome g) {
    this.g = g;
    int n = g.seq.length;
    d = new float[4][n];
    fwd = new int[4][n];
    rev = new int[4][n];
    depth = new int[n];
    for (int i = 0; i < g.names.length; i++) contig.put(g.names[i], i);
  }

  static List<Variant> call(Genome g, Path sam) throws IOException {
    VariantCaller v = new VariantCaller(g);
    try (BufferedReader in = Files.newBufferedReader(sam, java.nio.charset.StandardCharsets.ISO_8859_1)) {
      for (String l; (l = in.readLine()) != null;)
        if (!l.startsWith("@")) v.add(Sam.parse(l));
    }
    return v.finish();
  }

  void add(Sam.Rec r) {
    if (!r.mapped() || !r.primary() || r.mapq() < MIN_MAPQ) return;
    int c = contig.get(r.contig()), ref = g.start[c] + r.pos(), q = 0;
    String cg = r.cigar();
    for (int i = 0; i < cg.length();) {
      int n = 0;
      while (Character.isDigit(cg.charAt(i))) n = n * 10 + cg.charAt(i++) - '0';
      switch (cg.charAt(i++)) {
        case 'M', '=', 'X' -> {
          for (int k = 0; k < n; k++)
            base(ref + k, Dna.CODE[r.seq().charAt(q + k)], r.qual().charAt(q + k) - 33, r.reverse());
          ref += n;
          q += n;
        }
        case 'I' -> {
          indel(ref, "", r.seq().substring(q, q + n), g.start[c], r.reverse());
          q += n;
        }
        case 'D' -> {
          indel(ref, Dna.decode(g.seq, ref, ref + n), "", g.start[c], r.reverse());
          for (int k = 0; k < n; k++) depth[ref + k]++;
          ref += n;
        }
        case 'S' -> q += n;
        default -> {
        }
      }
    }
  }
  private void base(int p, int b, int qual, boolean reverse) {
    depth[p]++;
    if (b > 3 || qual < MIN_BASEQ) return;
    double e = Math.pow(10, -Math.min(qual, 40) / 10.0);
    d[b][p] += (float) Math.log((1 - e) * 3 / e);
    (reverse ? rev : fwd)[b][p]++;
  }

  /**
   * In "AAAA" a missing A can be written four ways. Shift every indel fully left so identical events get
   * one name.
   */
  private void indel(int at, String del, String ins, int from, boolean reverse) {
    String s = del.isEmpty() ? ins : del;
    while (at > from && Dna.CHAR[g.seq[at - 1]] == s.charAt(s.length() - 1)) {
      s = s.charAt(s.length() - 1) + s.substring(0, s.length() - 1);
      at--;
    }
    int[] n = indels.computeIfAbsent((long) at, x -> new HashMap<>())
                  .computeIfAbsent((del.isEmpty() ? "+" : "-") + s, x -> new int[2]);
    n[reverse ? 1 : 0]++;
  }

  List<Variant> finish() {
    List<Variant> out = new ArrayList<>();
    for (int c = 0; c < g.names.length; c++)
      for (int p = g.start[c]; p < g.start[c + 1]; p++) {
        Map<String, int[]> in = indels.get((long) p);
        if (in != null && p > g.start[c]) {
          var top =
              in.entrySet()
                  .stream()
                  .max(Comparator
                          .<Map.Entry<String, int[]>>comparingInt(e -> e.getValue()[0] + e.getValue()[1])
                          .thenComparing(Map.Entry::getKey))
                  .get();
          int n = top.getValue()[0] + top.getValue()[1], dp = Math.max(n, depth[p - 1]);
          String s = top.getKey().substring(1), anchor = "" + (char) Dna.CHAR[g.seq[p - 1]];
          if (dp >= MIN_DEPTH && n >= MIN_INDEL_FRACTION * dp && top.getValue()[0] > 0
              && top.getValue()[1] > 0)
            out.add(top.getKey().charAt(0) == '+' ? new Variant(g.names[c], p - 1 - g.start[c], anchor,
                                                        anchor + s, Math.min(999, 10.0 * n), dp, n)
                                                  : new Variant(g.names[c], p - 1 - g.start[c], anchor + s,
                                                        anchor, Math.min(999, 10.0 * n), dp, n));
        }
        int r = g.seq[p];
        if (r > 3) continue;
        int x = -1;
        for (int b = 0; b < 4; b++)
          if (b != r && d[b][p] > 0 && (x < 0 || d[b][p] > d[x][p])) x = b;
        if (x < 0) continue;
        int good = 0, alt = fwd[x][p] + rev[x][p];
        for (int b = 0; b < 4; b++) good += fwd[b][p] + rev[b][p];
        double qual = (d[x][p] - d[r][p]) * 10 / Math.log(10);
        // Errors in library preparation often show on one strand only, so ask for the change on both.
        if (good >= MIN_DEPTH && qual >= MIN_QUAL && alt >= MIN_SNP_FRACTION * good && fwd[x][p] > 0
            && rev[x][p] > 0)
          out.add(new Variant(g.names[c], p - g.start[c], "" + (char) Dna.CHAR[r], "" + (char) Dna.CHAR[x],
              Math.min(999, qual), good, alt));
      }
    out.sort(Comparator.comparing((Variant v) -> contig.get(v.contig))
            .thenComparingInt(Variant::pos)
            .thenComparing(Variant::alt));
    return out;
  }

  static void writeVcf(Genome g, List<Variant> vs, Path p, Annotator ann) throws IOException {
    try (PrintWriter w = new PrintWriter(Files.newBufferedWriter(p))) {
      w.println("##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Usable "
          + "reads\">\n##INFO=<ID=AD,Number=1,Type=Integer,Description=\"Reads with the "
          + "change\">\n##INFO=<ID=EFF,Number=1,Type=String,Description=\"Gene and effect on the "
          + "protein\">");
      for (int i = 0; i < g.names.length; i++)
        w.println("##contig=<ID=" + g.names[i] + ",length=" + (g.start[i + 1] - g.start[i]) + ">");
      w.println("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
      for (Variant v : vs)
        w.printf(Locale.ROOT, "%s\t%d\t.\t%s\t%s\t%.0f\tPASS\tDP=%d;AD=%d%s%n", v.contig, v.pos + 1, v.ref,
            v.alt, v.qual, v.depth, v.altDepth, ann == null ? "" : ";EFF=" + ann.effect(v));
    }
  }
}
