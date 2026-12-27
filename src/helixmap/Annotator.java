package helixmap;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;

/**
 * Says what a DNA change does to a protein, using the gene coordinates in a GenBank file. Single-sequence
 * genomes only.
 */
final class Annotator {
  record Gene(String name, int start, int end, boolean reverse) {}
  private static final String AA =
      "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"; // codons in ACGT order
  private final Genome g;
  private final List<Gene> genes = new ArrayList<>();
  private final int maxLen;

  Annotator(Genome g, Path genbank) throws IOException {
    this.g = g;
    Pattern loc = Pattern.compile("^     CDS             (complement\\()?<?(\\d+)\\.\\.>?(\\d+)\\)?$");
    Gene cur = null;
    String gene = null, locus = null;
    for (String l : Files.readAllLines(genbank, java.nio.charset.StandardCharsets.ISO_8859_1)) {
      if (l.length() > 5 && l.startsWith("     ") && l.charAt(5) != ' ' || l.startsWith("ORIGIN")) {
        if (cur != null)
          genes.add(new Gene(gene != null ? gene
                  : locus != null         ? locus
                                          : "?",
              cur.start, cur.end, cur.reverse));
        Matcher m = loc.matcher(l);
        cur = m.matches()
            ? new Gene("", Integer.parseInt(m.group(2)) - 1, Integer.parseInt(m.group(3)), m.group(1) != null)
            : null;
        gene = locus = null;
      } else if (cur != null) {
        String t = l.trim();
        if (t.startsWith("/gene="))
          gene = t.substring(7, t.length() - 1);
        else if (t.startsWith("/locus_tag="))
          locus = t.substring(12, t.length() - 1);
      }
    }
    genes.sort(Comparator.comparingInt(Gene::start));
    maxLen = genes.stream().mapToInt(x -> x.end - x.start).max().orElse(0);
  }
  int size() { return genes.size(); }

  Gene geneAt(int pos) {
    int lo = 0, hi = genes.size();
    while (lo < hi) {
      int m = (lo + hi) >>> 1;
      if (genes.get(m).start <= pos)
        lo = m + 1;
      else
        hi = m;
    }
    for (int i = lo - 1; i >= 0 && genes.get(i).start > pos - maxLen; i--)
      if (genes.get(i).end > pos) return genes.get(i);
    return null;
  }

  /** For example "gyrA:S84L:missense": amino acid 84 of gyrA changes from serine (S) to leucine (L). */
  String effect(VariantCaller.Variant v) {
    Gene x = geneAt(v.snp() ? v.pos() : v.pos() + 1);
    if (x == null) return "intergenic";
    if (!v.snp())
      return x.name + ":"
          + (Math.abs(v.ref().length() - v.alt().length()) % 3 == 0 ? "inframe_indel" : "frameshift");
    int off = x.reverse ? x.end - 1 - v.pos() : v.pos() - x.start, codon = off / 3;
    int[] b = new int[3];
    if (codon * 3 + 3 > x.end - x.start) return x.name + ":partial_codon";
    for (int i = 0; i < 3; i++) {
      int p = x.reverse ? x.end - 1 - codon * 3 - i : x.start + codon * 3 + i;
      b[i] = x.reverse ? 3 - g.seq[p] : g.seq[p];
      if (g.seq[p] > 3) return x.name + ":unknown";
    }
    char from = translate(b);
    int alt = Dna.CODE[v.alt().charAt(0)];
    b[off % 3] = x.reverse ? 3 - alt : alt;
    char to = translate(b);
    return x.name + ":" + from + (codon + 1) + to + ":"
        + (from == to         ? "synonymous"
                : to == '*'   ? "stop_gained"
                : from == '*' ? "stop_lost"
                              : "missense");
  }
  static char translate(int[] b) { return AA.charAt(b[0] * 16 + b[1] * 4 + b[2]); }
}
