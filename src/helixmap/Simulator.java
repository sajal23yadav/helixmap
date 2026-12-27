package helixmap;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/**
 * Real reads have no answer key, so accuracy is measured on simulated ones: mutate the genome, cut read pairs
 * from it, and remember where each came from. Quality strings are copied from a REAL sequencing run, so
 * errors cluster the way they do in practice.
 */
final class Simulator {
  static void run(Genome g, Path realFastq, Path outDir, int pairs, double snpRate, double indelRate,
      long seed) throws IOException {
    Files.createDirectories(outDir);
    Random r = new Random(seed);
    int n = g.seq.length;
    byte[] mut = new byte[n + n / 10 + 1000];
    int[] origin = new int[mut.length];
    int m = 0;
    List<String> truth = new ArrayList<>();
    for (int p = 0; p < n; p++) {
      double u = r.nextDouble();
      if (p > 100 && p < n - 100 && g.seq[p] < 4 && g.seq[p - 1] < 4 && u < snpRate) {
        byte x = (byte) ((g.seq[p] + 1 + r.nextInt(3)) & 3);
        truth.add(p + "\t" + Dna.decode(g.seq, p, p + 1) + "\t" + (char) Dna.CHAR[x]);
        origin[m] = p;
        mut[m++] = x;
      } else if (p > 100 && p < n - 100 && u < snpRate + indelRate) {
        int len = 1 + r.nextInt(6);
        if (r.nextBoolean()) {
          truth.add(del(g, p, len));
          p += len - 1;
        } else {
          byte[] ins = new byte[len];
          for (int i = 0; i < len; i++) ins[i] = (byte) r.nextInt(4);
          truth.add(ins(g, p, ins));
          for (byte b : ins) {
            origin[m] = p;
            mut[m++] = b;
          }
          origin[m] = p;
          mut[m++] = g.seq[p];
        }
      } else {
        origin[m] = p;
        mut[m++] = g.seq[p];
      }
    }
    Files.write(outDir.resolve("truth.tsv"), truth);
    try (Fastq q = new Fastq(realFastq); PrintStream a = open(outDir.resolve("sim_1.fq"));
        PrintStream b = open(outDir.resolve("sim_2.fq"))) {
      for (int i = 0; i < pairs; i++) {
        Fastq.Read x = q.next(), y = q.next();
        if (y == null) break;
        int l1 = x.bases().length, l2 = y.bases().length,
            frag = Math.max(Math.max(l1, l2) + 1, (int) (250 + 40 * r.nextGaussian())),
            s = r.nextInt(m - frag);
        byte[] f = Arrays.copyOfRange(mut, s, s + l1),
               v = Dna.reverseComplement(Arrays.copyOfRange(mut, s + frag - l2, s + frag));
        boolean flip = r.nextBoolean(); // either strand of the fragment can be sequenced first
        String name =
            "@s" + i + "_" + origin[flip ? s + frag - l2 : s] + "_" + origin[flip ? s : s + frag - l2];
        emit(flip ? b : a, name, f, x.quals(), r);
        emit(flip ? a : b, name, v, y.quals(), r);
      }
    }
  }
  private static PrintStream open(Path p) throws IOException {
    return new PrintStream(new BufferedOutputStream(Files.newOutputStream(p), 1 << 20));
  }
  private static void emit(PrintStream o, String name, byte[] b, byte[] q, Random r) {
    for (int i = 0; i < b.length; i++)
      if (r.nextDouble() < Math.pow(10, -(q[i] - 33) / 10.0)) b[i] = (byte) ((b[i] + 1 + r.nextInt(3)) & 3);
    o.println(name);
    o.println(Dna.decode(b, 0, b.length));
    o.println("+");
    o.println(new String(q, java.nio.charset.StandardCharsets.ISO_8859_1));
  }
  // Truth uses the same left-aligned, anchor-base notation as the VCF.
  private static String del(Genome g, int p, int len) {
    String s = Dna.decode(g.seq, p, p + len);
    while (p > 1 && Dna.CHAR[g.seq[p - 1]] == s.charAt(len - 1)) {
      s = s.charAt(len - 1) + s.substring(0, len - 1);
      p--;
    }
    String a = Dna.decode(g.seq, p - 1, p);
    return (p - 1) + "\t" + a + s + "\t" + a;
  }
  private static String ins(Genome g, int p, byte[] x) {
    int len = x.length;
    String s = Dna.decode(x, 0, len);
    while (p > 1 && Dna.CHAR[g.seq[p - 1]] == s.charAt(len - 1)) {
      s = s.charAt(len - 1) + s.substring(0, len - 1);
      p--;
    }
    String a = Dna.decode(g.seq, p - 1, p);
    return (p - 1) + "\t" + a + "\t" + a + s;
  }
}
