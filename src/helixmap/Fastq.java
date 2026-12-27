package helixmap;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPInputStream;

/** Streaming FASTQ reader (plain or .gz) that reports the exact record when a file is damaged. */
final class Fastq implements Closeable {
  record Read(String name, byte[] bases, byte[] quals) {}
  private final InputStream in;
  private final Path path;
  private final byte[] buf = new byte[1 << 16];
  private int pos, len;
  private long count;
  private byte[] line = new byte[512];
  private int lineLen;

  Fastq(Path p) throws IOException {
    path = p;
    InputStream raw = Files.newInputStream(p);
    in = p.toString().endsWith(".gz") ? new GZIPInputStream(raw, 1 << 16) : raw;
  }

  /** Next read, or null at the end of the file. */
  Read next() throws IOException {
    if (!readLine()) return null;
    count++;
    if (lineLen == 0 || line[0] != '@') throw bad("name line must start with '@'");
    int e = 1;
    while (e < lineLen && line[e] != ' ' && line[e] != '\t') e++;
    if (e > 3 && line[e - 2] == '/') e -= 2; // drop /1 and /2: mates share one name
    String name = new String(line, 1, e - 1, StandardCharsets.ISO_8859_1);
    need();
    byte[] s = java.util.Arrays.copyOf(line, lineLen);
    need();
    if (lineLen == 0 || line[0] != '+') throw bad("third line must start with '+'");
    need();
    if (lineLen != s.length) throw bad("quality length differs from sequence length");
    return new Read(name, s, java.util.Arrays.copyOf(line, lineLen));
  }
  private void need() throws IOException {
    if (!readLine()) throw bad("file ends in the middle of a record");
  }
  private IOException bad(String why) { return new IOException(path + ", read " + count + ": " + why); }

  private boolean readLine() throws IOException {
    lineLen = 0;
    while (true) {
      if (pos == len) {
        len = in.read(buf);
        pos = 0;
        if (len <= 0) {
          len = 0;
          return lineLen > 0;
        }
      }
      int s = pos;
      while (pos < len && buf[pos] != '\n') pos++;
      int n = pos - s;
      while (lineLen + n > line.length) line = java.util.Arrays.copyOf(line, line.length * 2);
      System.arraycopy(buf, s, line, lineLen, n);
      lineLen += n;
      if (pos < len) {
        pos++;
        if (lineLen > 0 && line[lineLen - 1] == '\r') lineLen--;
        return true;
      }
    }
  }
  public void close() throws IOException { in.close(); }
}
