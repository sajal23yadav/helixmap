package helixmap;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** One or more reference sequences joined into a single array, with the boundaries remembered. */
final class Genome {
  final String[] names;
  final int[] start; // start[i]..start[i+1] is sequence i
  final byte[] seq;

  Genome(List<String> names, List<byte[]> seqs) {
    this.names = names.toArray(new String[0]);
    start = new int[names.size() + 1];
    for (int i = 0; i < seqs.size(); i++) start[i + 1] = Math.addExact(start[i], seqs.get(i).length);
    seq = new byte[start[names.size()]];
    for (int i = 0; i < seqs.size(); i++) System.arraycopy(seqs.get(i), 0, seq, start[i], seqs.get(i).length);
  }

  static Genome readFasta(Path p) throws IOException {
    List<String> names = new ArrayList<>();
    List<byte[]> seqs = new ArrayList<>();
    ByteArrayOutputStream cur = null;
    try (BufferedReader in = Files.newBufferedReader(p, StandardCharsets.ISO_8859_1)) {
      for (String l; (l = in.readLine()) != null;) {
        if (l.startsWith(">")) {
          if (cur != null) seqs.add(Dna.encode(cur.toByteArray()));
          names.add(l.substring(1).split("\\s", 2)[0]);
          cur = new ByteArrayOutputStream();
        } else if (cur != null)
          cur.writeBytes(l.trim().getBytes(StandardCharsets.ISO_8859_1));
        else if (!l.isBlank())
          throw new IOException(p + " is not FASTA: text before the first '>' line");
      }
    }
    if (cur == null) throw new IOException(p + " contains no sequences");
    seqs.add(Dna.encode(cur.toByteArray()));
    return new Genome(names, seqs);
  }

  /** Which sequence contains this position. */
  int contigOf(int pos) {
    int i = Arrays.binarySearch(start, pos);
    if (i < 0) return -i - 2;
    while (i + 1 < start.length - 1 && start[i + 1] == pos) i++;
    return i;
  }
}
