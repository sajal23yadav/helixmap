package helixmap;

import java.nio.file.*;
import java.util.*;

/** Command line. Run without arguments for usage. */
public final class Main {
  public static void main(String[] a) throws Exception {
    if (a.length < 3) {
      System.out.println("""
            map      <ref.fa> <reads_1.fq[.gz]> <reads_2.fq[.gz]> <out.sam> [threads]   align read pairs
            call     <ref.fa> <in.sam> <out.vcf> [genes.gb]                            find variants, optionally with protein effects
            screen   <genes.fa> <reads.fq[.gz]>...                                    list resistance genes present in the reads
            repair   <in_1> <in_2> <out_1.gz> <out_2.gz> <singles.gz>   put mates back in step, keep the rest
            index    <ref.fa> <pattern>                                               index statistics and exact matches of a pattern
            simulate <ref.fa> <real.fq> <out dir> <pairs> <snp rate> <indel rate>     reads with known origin
            accuracy <sim.sam> truth                                                  score simulated reads
            agree    <ours.sam> <other.sam>                                           agreement of two aligners
            variants <ours.vcf> <other.vcf | truth.tsv> [min quality of other]        precision and recall""");
      return;
    }
    Path p = Path.of(a[1]);
    try {
      switch (a[0]) {
        case "map" -> {
          FmIndex fm = index(p);
          int threads = a.length > 5 ? Integer.parseInt(a[5]) : Runtime.getRuntime().availableProcessors();
          var s = MapCommand.run(fm, Path.of(a[2]), Path.of(a[3]), Path.of(a[4]), threads);
          System.out.printf(
              "%,d reads in %.1f s (%,.0f reads/s, %d threads): %.2f%% mapped, %.2f%% in proper pairs, %,d "
                  + "mates rescued, %,.0f DP cells per read, fragment length %d (%d-%d)%n",
              s.reads(), s.seconds(), s.reads() / s.seconds(), threads, 100.0 * s.mapped() / s.reads(),
              100.0 * s.proper() / s.reads(), s.rescued(), (double) s.cells() / s.reads(),
              s.insert().median(), s.insert().lo(), s.insert().hi());
        }
        case "call" -> {
          Genome g = Genome.readFasta(p);
          var v = VariantCaller.call(g, Path.of(a[2]));
          VariantCaller.writeVcf(g, v, Path.of(a[3]), a.length > 4 ? new Annotator(g, Path.of(a[4])) : null);
          System.out.printf("%,d SNPs, %,d indels%n", v.stream().filter(VariantCaller.Variant::snp).count(),
              v.stream().filter(x -> !x.snp()).count());
        }
        case "screen" -> {
          for (var f :
              Screen.run(index(p), Arrays.stream(a, 2, a.length).map(Path::of).toArray(Path[] ::new)))
            System.out.printf("%-16s %-16s breadth %5.1f%%  depth %6.1fx  identity %6.2f%%  %s%n", f.gene(),
                f.accession(), 100 * f.breadth(), f.depth(), 100 * f.identity(), f.drugs());
        }
        case "repair" -> {
          var s = Repair.run(p, Path.of(a[2]), Path.of(a[3]), Path.of(a[4]), Path.of(a[5]));
          System.out.printf("%,d pairs written, %,d positions were out of step, %,d reads without a mate "
                  + "kept apart, at most %,d reads held in memory%n",
              s.pairs(), s.movedOrLost(), s.orphans(), s.peakHeld());
        }
        case "index" -> {
          FmIndex fm = index(p);
          System.out.printf(
              "%,d exact occurrences of %s (forward strand)%n", fm.count(Dna.encode(a[2].getBytes())), a[2]);
        }
        case "simulate" ->
          Simulator.run(Genome.readFasta(p), Path.of(a[2]), Path.of(a[3]), Integer.parseInt(a[4]),
              Double.parseDouble(a[5]), Double.parseDouble(a[6]), 42);
        case "accuracy" -> Compare.truth(p);
        case "agree" -> Compare.sams(p, Path.of(a[2]));
        case "variants" -> Compare.variants(p, Path.of(a[2]), a.length > 3 ? Double.parseDouble(a[3]) : 0);
        default -> {
          System.err.println("unknown command " + a[0]);
          System.exit(2);
        }
      }
    } catch (java.io.IOException | java.util.concurrent.CompletionException e) {
      System.err.println("error: " + (e.getCause() != null ? e.getCause().getMessage() : e.getMessage()));
      System.exit(1);
    }
  }
  private static FmIndex index(Path fasta) throws java.io.IOException {
    long t = System.nanoTime();
    Genome g = Genome.readFasta(fasta);
    FmIndex fm = new FmIndex(g);
    System.err.printf("indexed %,d bases in %.1f s; index %.1f MB (plain suffix array: %.1f MB)%n",
        g.seq.length, (System.nanoTime() - t) / 1e9, fm.bytes() / 1e6, g.seq.length * 4 / 1e6);
    return fm;
  }
}
