package helixmap;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class HelixTest {
  @TempDir Path tmp;
  private static byte[] dna(Random r, int n) {
    byte[] b = new byte[n];
    for (int i = 0; i < n; i++) b[i] = (byte) r.nextInt(4);
    return b;
  }
  private static Genome genome(byte[]... s) {
    List<String> n = new ArrayList<>();
    for (int i = 0; i < s.length; i++) n.add("c" + i);
    return new Genome(n, List.of(s));
  }
  private static String str(byte[] b) { return Dna.decode(b, 0, b.length); }

  /** Random text plus the nasty cases: one repeated letter, and long repeats. */
  private static List<byte[]> texts() {
    Random r = new Random(5);
    List<byte[]> l = new ArrayList<>(List.of(new byte[0], new byte[] {2}, new byte[64], new byte[63],
        new byte[200], dna(r, 63), dna(r, 64), dna(r, 65), dna(r, 1000)));
    byte[] rep = new byte[3000], unit = dna(r, 300);
    for (int i = 0; i < rep.length; i++) rep[i] = unit[i % 300];
    l.add(rep);
    return l;
  }

  @Test
  void suffixArrayMatchesNaiveSort() {
    for (byte[] t : texts()) {
      Integer[] want = new Integer[t.length + 1];
      for (int i = 0; i < want.length; i++) want[i] = i;
      String s = str(t);
      Arrays.sort(want, Comparator.comparing(s::substring));
      assertArrayEquals(Arrays.stream(want).mapToInt(x -> x).toArray(), SuffixArray.build(t));
    }
  }

  @Test
  void fmIndexCountsAndLocatesLikeNaiveSearch() {
    Random r = new Random(6);
    for (byte[] t : texts()) {
      if (t.length == 0) continue;
      FmIndex fm = new FmIndex(genome(t));
      String s = str(t);
      for (int k = 0; k < 200; k++) {
        byte[] p = k % 2 == 0
            ? dna(r, 1 + r.nextInt(8))
            : Arrays.copyOfRange(t, k % t.length, Math.min(t.length, k % t.length + 1 + r.nextInt(30)));
        String q = str(p);
        Set<Integer> want = new TreeSet<>();
        for (int i = s.indexOf(q); i >= 0; i = s.indexOf(q, i + 1)) want.add(i);
        assertEquals(want.size(), fm.count(p));
        long range = fm.all();
        for (int i = p.length - 1; i >= 0; i--) range = fm.extend(range, p[i]);
        Set<Integer> got = new TreeSet<>();
        for (int row = (int) range; row < (int) (range >>> 32); row++) got.add(fm.locate(row));
        assertEquals(want, got);
      }
    }
  }

  /** Recomputes a score from the CIGAR alone and checks that every base is accounted for. */
  private static int rescore(Aligner.Hit h, byte[] read, byte[] ref) {
    int q = 0, p = h.refStart(), s = 0, edits = 0;
    String c = h.cigar();
    for (int i = 0; i < c.length();) {
      int n = 0;
      while (Character.isDigit(c.charAt(i))) n = n * 10 + c.charAt(i++) - '0';
      switch (c.charAt(i++)) {
        case 'S' -> q += n;
        case 'I' -> {
          q += n;
          s -= 6 + n;
          edits += n;
        }
        case 'D' -> {
          p += n;
          s -= 6 + n;
          edits += n;
        }
        default -> {
          for (int k = 0; k < n; k++)
            if (read[q++] == ref[p++])
              s++;
            else {
              s -= 4;
              edits++;
            }
        }
      }
    }
    assertEquals(read.length, q, c);
    assertEquals(h.refEnd(), p, c);
    assertEquals(h.edits(), edits, c);
    return s;
  }
  /**
   * Unbanded reference implementation: best local score with end bonuses, plain O(n*m) with three full
   * matrices.
   */
  private static int fullDp(byte[] r, byte[] g) {
    int none = -100000, best = 0;
    int[][] H = new int[r.length + 1][g.length + 1], E = new int[r.length + 1][g.length + 1],
            F = new int[r.length + 1][g.length + 1];
    for (int j = 0; j <= g.length; j++) {
      H[0][j] = 5;
      E[0][j] = F[0][j] = none;
    }
    for (int i = 1; i <= r.length; i++) {
      H[i][0] = E[i][0] = F[i][0] = none;
      for (int j = 1; j <= g.length; j++) {
        E[i][j] = Math.max(H[i][j - 1] - 7, E[i][j - 1] - 1);
        F[i][j] = Math.max(H[i - 1][j] - 7, F[i - 1][j] - 1);
        H[i][j] = Math.max(
            Math.max(E[i][j], F[i][j]), Math.max(H[i - 1][j - 1], 0) + (r[i - 1] == g[j - 1] ? 1 : -4));
        best = Math.max(best, H[i][j] + (i == r.length ? 5 : 0));
      }
    }
    return best;
  }

  @Test
  void alignmentsMatchFullDynamicProgrammingAndTheirOwnCigar() {
    Random r = new Random(7);
    byte[] ref = dna(r, 400);
    Genome g = genome(ref);
    FmIndex fm = new FmIndex(g);
    Aligner al = new Aligner(fm);
    int checked = 0;
    for (int t = 0; t < 3000; t++) {
      int s = r.nextInt(280);
      List<Byte> l = new ArrayList<>();
      for (int i = s; i < s + 100; i++) l.add(ref[i]);
      for (int e = r.nextInt(5); e > 0; e--) {
        int at = r.nextInt(l.size() - 8);
        switch (r.nextInt(3)) {
          case 0 -> l.set(at, (byte) r.nextInt(4));
          case 1 -> {
            for (int k = r.nextInt(5); k >= 0; k--) l.remove(at);
          }
          default -> {
            for (int k = r.nextInt(5); k >= 0; k--) l.add(at, (byte) r.nextInt(4));
          }
        }
      }
      byte[] read = new byte[l.size()];
      for (int i = 0; i < read.length; i++) read[i] = l.get(i);
      Aligner.Hit wide = al.smithWaterman(read, -read.length, ref.length, 0, ref.length, false, 30);
      assertEquals(fullDp(read, ref), wide.rank());
      assertEquals(wide.score(), rescore(wide, read, ref));
      checked++;
      var hits = al.align(read, Dna.reverseComplement(read));
      for (var h : hits)
        assertEquals(h.score(), rescore(h, h.reverse() ? Dna.reverseComplement(read) : read, ref));
      // Full pipeline against the exhaustive answer. Seeding can only lose when edits leave no 19-base
      // exact match.
      if (!hits.isEmpty()) assertTrue(hits.get(0).rank() <= wide.rank());
    }
    assertEquals(3000, checked);
  }

  @Test
  void findsReadsOnBothStrandsAndAcrossSequences() {
    Random r = new Random(8);
    byte[] a = dna(r, 5000), b = dna(r, 5000);
    Genome g = genome(a, b);
    Aligner al = new Aligner(new FmIndex(g));
    for (int t = 0; t < 500; t++) {
      int c = r.nextInt(2), s = r.nextInt(4900);
      byte[] read = Arrays.copyOfRange(c == 0 ? a : b, s, s + 100);
      boolean rev = r.nextBoolean();
      if (rev) read = Dna.reverseComplement(read);
      var h = al.align(read, Dna.reverseComplement(read)).get(0);
      assertEquals(rev, h.reverse());
      assertEquals(g.start[c] + s, h.refStart());
      assertEquals("100M", h.cigar());
    }
    // A read glued together across the boundary of two sequences must not be reported as one match.
    byte[] glued = new byte[100];
    System.arraycopy(a, 4950, glued, 0, 50);
    System.arraycopy(b, 0, glued, 50, 50);
    for (var h : al.align(glued, Dna.reverseComplement(glued)))
      assertEquals(g.contigOf(h.refStart()), g.contigOf(h.refEnd() - 1));
  }

  private void write(String f, List<byte[]> reads, List<String> names) throws Exception {
    StringBuilder b = new StringBuilder();
    for (int i = 0; i < reads.size(); i++)
      b.append('@')
          .append(names.get(i))
          .append('\n')
          .append(str(reads.get(i)))
          .append("\n+\n")
          .append("I".repeat(reads.get(i).length))
          .append('\n');
    Files.writeString(tmp.resolve(f), b);
  }

  @Test
  void pipelineIsDeterministicAcrossThreadCountsAndRecoversPlantedVariants() throws Exception {
    Random r = new Random(9);
    byte[] ref = dna(r, 30000), sample = ref.clone();
    Genome g = genome(ref);
    Set<Integer> planted = new TreeSet<>();
    for (int i = 0; i < 60; i++) {
      int p = 200 + r.nextInt(29600);
      if (planted.add(p)) sample[p] = (byte) ((ref[p] + 1 + r.nextInt(3)) & 3);
    }
    byte[] cut = new byte[sample.length - 3];
    System.arraycopy(sample, 0, cut, 0, 15000);
    System.arraycopy(sample, 15003, cut, 15000, cut.length - 15000);
    planted.removeIf(p -> p >= 14990 && p < 15013);
    List<byte[]> r1 = new ArrayList<>(), r2 = new ArrayList<>();
    List<String> names = new ArrayList<>();
    for (int i = 0; i < 9000; i++) {
      int s = r.nextInt(cut.length - 300);
      byte[] x = Arrays.copyOfRange(cut, s, s + 100),
             y = Dna.reverseComplement(Arrays.copyOfRange(cut, s + 200, s + 300));
      boolean f = r.nextBoolean();
      r1.add(f ? x : y);
      r2.add(f ? y : x);
      names.add("r" + i);
    }
    write("1.fq", r1, names);
    write("2.fq", r2, names);
    FmIndex fm = new FmIndex(g);
    MapCommand.run(fm, tmp.resolve("1.fq"), tmp.resolve("2.fq"), tmp.resolve("a.sam"), 1);
    MapCommand.run(fm, tmp.resolve("1.fq"), tmp.resolve("2.fq"), tmp.resolve("b.sam"), 4);
    assertEquals(-1, Files.mismatch(tmp.resolve("a.sam"), tmp.resolve("b.sam")));
    var v = VariantCaller.call(g, tmp.resolve("a.sam"));
    Set<Integer> snps = new TreeSet<>();
    v.stream().filter(VariantCaller.Variant::snp).forEach(x -> snps.add(x.pos()));
    snps.removeIf(p -> p >= 14990 && p < 15013);
    assertEquals(planted, snps);
    assertEquals(1, v.stream().filter(x -> !x.snp()).count());
    var d = v.stream().filter(x -> !x.snp()).findFirst().get();
    assertEquals(3, d.ref().length() - d.alt().length());
    assertTrue(Math.abs(d.pos() - 14999) <= 6);
  }

  @Test
  void outOfStepFilesAreRejectedAndRepairFixesThem() throws Exception {
    Random r = new Random(10);
    List<byte[]> x = new ArrayList<>();
    for (int i = 0; i < 6; i++) x.add(dna(r, 50));
    Genome g = genome(dna(r, 2000));
    write("1.fq", x, List.of("a/1", "b/1", "c/1", "d/1", "e/1", "f/1"));
    write("2.fq", x, List.of("a/2", "c/2", "b/2", "d/2", "x/2", "f/2"));
    var e = assertThrows(java.io.IOException.class,
        ()
            -> MapCommand.run(
                new FmIndex(g), tmp.resolve("1.fq"), tmp.resolve("2.fq"), tmp.resolve("o.sam"), 2));
    assertTrue(e.getMessage().contains("out of step"), e.getMessage());
    assertFalse(Files.exists(tmp.resolve("o.sam")));
    var s = Repair.run(tmp.resolve("1.fq"), tmp.resolve("2.fq"), tmp.resolve("r1.gz"), tmp.resolve("r2.gz"),
        tmp.resolve("rs.gz"));
    assertEquals(5, s.pairs());
    assertEquals(2, s.orphans());
    try (Fastq o = new Fastq(tmp.resolve("rs.gz"))) {
      assertEquals("e", o.next().name());
      assertEquals("x", o.next().name());
      assertNull(o.next());
    }
    try (Fastq a = new Fastq(tmp.resolve("r1.gz")); Fastq b = new Fastq(tmp.resolve("r2.gz"))) {
      for (int i = 0; i < 5; i++) assertEquals(a.next().name(), b.next().name());
      assertNull(a.next());
      assertNull(b.next());
    }
  }

  @Test
  void damagedFastqNamesTheRecord() throws Exception {
    Files.writeString(tmp.resolve("bad.fq"), "@a\nACGT\n+\nIIII\n@b\nACGT\n+\nII\n");
    try (Fastq f = new Fastq(tmp.resolve("bad.fq"))) {
      f.next();
      var e = assertThrows(java.io.IOException.class, f::next);
      assertTrue(e.getMessage().contains("read 2"), e.getMessage());
    }
    Files.writeString(tmp.resolve("cut.fq"), "@a\nACGT\n");
    try (Fastq f = new Fastq(tmp.resolve("cut.fq"))) {
      assertThrows(java.io.IOException.class, f::next);
    }
  }

  @Test
  void proteinEffectsOnBothStrands() throws Exception {
    // Forward gene ATG TCA TAA at 10; the same gene on the reverse strand at 30.
    String s = "CCCCCCCCCCATGTCATAACCCCCCCCCCCTTATGACATCCCCCCCCCCC";
    Files.writeString(tmp.resolve("g.fa"), ">x\n" + s + "\n");
    Genome g = Genome.readFasta(tmp.resolve("g.fa"));
    Files.writeString(tmp.resolve("g.gb"),
        "FEATURES\n     CDS             11..19\n                     /gene=\"fwd\"\n     CDS             "
            + "complement(31..39)\n                     /gene=\"rev\"\nORIGIN\n");
    Annotator a = new Annotator(g, tmp.resolve("g.gb"));
    assertEquals(2, a.size());
    assertEquals("fwd:S2L:missense", a.effect(new VariantCaller.Variant("x", 14, "C", "T", 99, 9, 9)));
    assertEquals("rev:S2L:missense", a.effect(new VariantCaller.Variant("x", 34, "G", "A", 99, 9, 9)));
    assertEquals("fwd:S2S:synonymous", a.effect(new VariantCaller.Variant("x", 15, "A", "G", 99, 9, 9)));
    assertEquals("intergenic", a.effect(new VariantCaller.Variant("x", 25, "C", "T", 99, 9, 9)));
  }

  @Test
  void screeningReportsTheGenePresentAndNotItsLookAlike() throws Exception {
    Random r = new Random(11);
    byte[] a = dna(r, 900), twin = a.clone(), absent = dna(r, 900);
    twin[450] = (byte) ((twin[450] + 1) & 3); // one base apart
    Genome g = new Genome(
        List.of("db~~~twin~~~x~~~D", "db~~~real~~~y~~~D", "db~~~absent~~~z~~~D"), List.of(twin, a, absent));
    List<byte[]> reads = new ArrayList<>();
    List<String> names = new ArrayList<>();
    for (int i = 0; i < 400; i++) {
      int s = r.nextInt(801);
      reads.add(Arrays.copyOfRange(a, s, s + 100));
      names.add("r" + i);
    }
    for (int s : new int[] {0, 0, 0, 800, 800, 800}) {
      reads.add(Arrays.copyOfRange(a, s, s + 100));
      names.add("e" + names.size());
    }
    write("s.fq", reads, names);
    var found = Screen.run(new FmIndex(g), tmp.resolve("s.fq"));
    assertEquals(List.of("real"), found.stream().map(Screen.Found::gene).toList());
  }
}
