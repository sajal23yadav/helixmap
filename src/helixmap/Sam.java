package helixmap;

/**
 * Writes SAM, the standard text format for alignments, so samtools, bcftools and genome browsers can read
 * the output.
 */
final class Sam {
  private Sam() {}
  static void pair(StringBuilder o, Genome g, Fastq.Read a, Fastq.Read b, PairedAligner.Result r) {
    one(o, g, a, r.a(), r.b(), r.proper(), 64);
    one(o, g, b, r.b(), r.a(), r.proper(), 128);
  }
  private static void one(StringBuilder o, Genome g, Fastq.Read rd, PairedAligner.Placed me,
      PairedAligner.Placed mate, boolean proper, int which) {
    Aligner.Hit h = me == null ? null : me.hit(), m = mate == null ? null : mate.hit();
    int flag = 1 | which | (proper ? 2 : 0)
        | (h == null          ? 4
                : h.reverse() ? 16
                              : 0)
        | (m == null          ? 8
                : m.reverse() ? 32
                              : 0);
    // By convention an unmapped read is filed at its mate's position.
    Aligner.Hit at = h != null ? h : m;
    int c = at == null ? -1 : g.contigOf(at.refStart()), mc = m != null ? g.contigOf(m.refStart()) : c;
    o.append(rd.name()).append('\t').append(flag).append('\t');
    if (at == null)
      o.append("*\t0\t0\t*\t*\t0\t0\t");
    else {
      o.append(g.names[c])
          .append('\t')
          .append(at.refStart() - g.start[c] + 1)
          .append('\t')
          .append(h == null ? 0 : me.mapq())
          .append('\t')
          .append(h == null ? "*" : h.cigar())
          .append('\t');
      Aligner.Hit n = m != null ? m : at;
      int tlen = 0;
      if (h != null && m != null && c == mc) {
        int s = Math.min(h.refStart(), m.refStart()), e = Math.max(h.refEnd(), m.refEnd());
        boolean left = h.refStart() < m.refStart() || h.refStart() == m.refStart() && which == 64;
        tlen = left ? e - s : s - e;
      }
      o.append(mc == c ? "=" : g.names[mc])
          .append('\t')
          .append(n.refStart() - g.start[mc] + 1)
          .append('\t')
          .append(tlen)
          .append('\t');
    }
    byte[] s = rd.bases(), q = rd.quals();
    boolean rev = h != null && h.reverse();
    if (!rev)
      for (byte x : s) o.append((char) x);
    else
      for (int i = s.length - 1; i >= 0; i--) {
        byte k = Dna.CODE[s[i] & 255];
        o.append((char) (k < 4 ? Dna.CHAR[3 - k] : 'N'));
      }
    o.append('\t');
    if (!rev)
      for (byte x : q) o.append((char) x);
    else
      for (int i = q.length - 1; i >= 0; i--) o.append((char) q[i]);
    if (h != null) o.append("\tNM:i:").append(h.edits()).append("\tAS:i:").append(h.score());
    o.append("\tRG:Z:1\n");
  }

  /** The fields of a SAM line that the variant caller and the comparisons need. */
  record Rec(String name, int flag, String contig, int pos, int mapq, String cigar, String seq, String qual) {
    boolean mapped() { return (flag & 4) == 0; }
    boolean primary() { return (flag & 0x900) == 0; }
    boolean reverse() { return (flag & 16) != 0; }
    int mate() { return (flag & 128) != 0 ? 2 : 1; }
    /**
     * Where the read's first base would sit if clipped bases were laid out too; robust to different clipping
     * choices.
     */
    int unclippedStart() {
      int n = 0, i = 0;
      while (i < cigar.length() && Character.isDigit(cigar.charAt(i))) n = n * 10 + cigar.charAt(i++) - '0';
      return i < cigar.length() && (cigar.charAt(i) == 'S' || cigar.charAt(i) == 'H') ? pos - n : pos;
    }
  }
  static Rec parse(String l) {
    String[] f = l.split("\t", 12);
    return new Rec(f[0], Integer.parseInt(f[1]), f[2], Integer.parseInt(f[3]) - 1, Integer.parseInt(f[4]),
        f[5], f[9], f[10]);
  }
}
