package helixmap;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/**
 * Which known resistance genes does this sample carry? Aligns the raw reads straight to a gene catalogue.
 *
 * The catalogue holds many near-identical versions of each gene, and one read fits them all. Reporting
 * everything that is covered would list a single gene many times over. So: greedy set cover. Report the
 * best-covered version, retire every read it explains, recount, repeat. A look-alike has nothing left to
 * stand on once its reads are gone.
 */
final class Screen {
  record Found(String gene, String accession, String drugs, double breadth, double depth, double identity) {}
  static final double MIN_BREADTH = 0.95, MIN_IDENTITY = 0.95;
  static final int MIN_DEPTH = 2;

  static List<Found> run(FmIndex fm, Path... fastqs) throws IOException {
    Genome g = fm.genome;
    Aligner al = new Aligner(fm, 512);
    List<int[]> reads = new ArrayList<>(); // per read: {start, end, edits} for each tied placement
    for (Path p : fastqs) try (Fastq in = new Fastq(p)) {
        for (Fastq.Read r; (r = in.next()) != null;) {
          byte[] b = Dna.encode(r.bases());
          List<Aligner.Hit> hits = al.align(b, Dna.reverseComplement(b));
          int[] x = new int[hits.size() * 3];
          int n = 0;
          for (Aligner.Hit h : hits) {
            if (h.rank() < hits.get(0).rank()) break;
            if (h.edits() > (1 - MIN_IDENTITY) * (h.refEnd() - h.refStart())) continue;
            x[n++] = h.refStart();
            x[n++] = h.refEnd();
            x[n++] = h.edits();
          }
          if (n > 0) reads.add(Arrays.copyOf(x, n));
        }
      }
    return cover(g, reads);
  }

  static List<Found> cover(Genome g, List<int[]> reads) {
    List<Found> out = new ArrayList<>();
    boolean[] used = new boolean[reads.size()];
    while (true) {
      int[] delta = new int[g.seq.length + 1];
      long[] bases = new long[g.names.length], edits = new long[g.names.length];
      for (int i = 0; i < used.length; i++)
        if (!used[i]) {
          int[] r = reads.get(i);
          for (int k = 0; k < r.length; k += 3) {
            delta[r[k]]++;
            delta[r[k + 1]]--;
            int c = g.contigOf(r[k]);
            bases[c] += r[k + 1] - r[k];
            edits[c] += r[k + 2];
          }
        }
      int best = -1;
      double bb = 0,
             bi = 0; // difference array: +1 where a read starts, -1 where it ends; a running sum gives depth
      for (int c = 0, depth = 0; c < g.names.length; c++) {
        int len = g.start[c + 1] - g.start[c], hit = 0;
        for (int i = g.start[c]; i < g.start[c + 1]; i++) {
          depth += delta[i];
          if (depth >= MIN_DEPTH) hit++;
        }
        double breadth = (double) hit / len, id = bases[c] == 0 ? 0 : 1 - (double) edits[c] / bases[c];
        if (breadth >= MIN_BREADTH
            && (breadth * id > bb * bi || breadth * id == bb * bi && best >= 0 && bases[c] > bases[best])) {
          best = c;
          bb = breadth;
          bi = id;
        }
      }
      if (best < 0) {
        out.sort(Comparator.comparing(Found::gene));
        return out;
      }
      String[] f = g.names[best].split("~~~", -1);
      int from = g.start[best], to = g.start[best + 1];
      out.add(new Found(f.length > 1 ? f[1] : g.names[best], f.length > 2 ? f[2] : "",
          f.length > 3 ? f[3] : "", bb, (double) bases[best] / (to - from), bi));
      for (int i = 0; i < used.length; i++)
        if (!used[i]) {
          int[] r = reads.get(i);
          for (int k = 0; k < r.length; k += 3)
            if (r[k] >= from && r[k] < to) {
              used[i] = true;
              break;
            }
        }
    }
  }
}
