package helixmap;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/**
 * Puts the two files of a paired run back in step. A symmetric hash join: read both files together and hold a
 * read only until its mate shows up, so memory depends on how far apart mates drift, not on the file size.
 */
final class Repair {
  record Stats(long pairs, long movedOrLost, long orphans, int peakHeld) {}
  static Stats run(Path in1, Path in2, Path out1, Path out2, Path singles) throws IOException {
    Map<String, Fastq.Read> wait1 = new LinkedHashMap<>(), wait2 = new LinkedHashMap<>();
    long pairs = 0, off = 0;
    int peak = 0;
    try (Fastq a = new Fastq(in1); Fastq b = new Fastq(in2); OutputStream o1 = gz(out1);
        OutputStream o2 = gz(out2)) {
      while (true) {
        Fastq.Read x = a.next(), y = b.next();
        if (x == null && y == null) break;
        if (x != null && y != null && x.name().equals(y.name())) {
          write(o1, x);
          write(o2, y);
          pairs++;
          continue;
        }
        off++;
        if (x != null) {
          Fastq.Read m = wait2.remove(x.name());
          if (m != null) {
            write(o1, x);
            write(o2, m);
            pairs++;
          } else
            wait1.put(x.name(), x);
        }
        if (y != null) {
          Fastq.Read m = wait1.remove(y.name());
          if (m != null) {
            write(o1, m);
            write(o2, y);
            pairs++;
          } else
            wait2.put(y.name(), y);
        }
        peak = Math.max(peak, wait1.size() + wait2.size());
      }
    }
    // Never discard these silently. In one public dataset the reads proving antibiotic resistance were all
    // here.
    try (OutputStream o = gz(singles)) {
      for (var waiting : List.of(wait1, wait2))
        for (Fastq.Read r : waiting.values()) write(o, r);
    }
    return new Stats(pairs, off, wait1.size() + wait2.size(), peak);
  }
  private static OutputStream gz(Path p) throws IOException {
    return new BufferedOutputStream(new GZIPOutputStream(Files.newOutputStream(p), 1 << 16) {
      {
        def.setLevel(1);
      }
    }, 1 << 16);
  }
  private static void write(OutputStream o, Fastq.Read r) throws IOException {
    o.write('@');
    o.write(r.name().getBytes(java.nio.charset.StandardCharsets.ISO_8859_1));
    o.write('\n');
    o.write(r.bases());
    o.write("\n+\n".getBytes());
    o.write(r.quals());
    o.write('\n');
  }
}
