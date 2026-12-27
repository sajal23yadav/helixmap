package helixmap;

/**
 * Bases as small numbers: A=0 C=1 G=2 T=3, anything else (N) = 4. With this order the complement of b is
 * 3-b.
 */
final class Dna {
  static final byte[] CODE = new byte[256];
  static final byte[] CHAR = {'A', 'C', 'G', 'T', 'N'};
  static {
    java.util.Arrays.fill(CODE, (byte) 4);
    String s = "ACGT";
    for (int i = 0; i < 4; i++) {
      CODE[s.charAt(i)] = (byte) i;
      CODE[Character.toLowerCase(s.charAt(i))] = (byte) i;
    }
  }
  private Dna() {}

  static byte[] encode(byte[] ascii) {
    byte[] o = new byte[ascii.length];
    for (int i = 0; i < o.length; i++) o[i] = CODE[ascii[i] & 255];
    return o;
  }
  static byte[] reverseComplement(byte[] c) {
    byte[] o = new byte[c.length];
    for (int i = 0; i < o.length; i++) {
      byte b = c[o.length - 1 - i];
      o[i] = b < 4 ? (byte) (3 - b) : 4;
    }
    return o;
  }
  static String decode(byte[] c, int from, int to) {
    StringBuilder b = new StringBuilder();
    for (int i = from; i < to; i++) b.append((char) CHAR[c[i]]);
    return b.toString();
  }
}
