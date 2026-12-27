package helixmap;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.LongAdder;

/**
 * The mapping pipeline: one reader -> N workers -> one writer.
 * The queue of futures does two jobs: it is bounded, so a fast reader cannot fill memory (backpressure), and
 * it is first-in-first-out, so output order equals input order and does not depend on the thread count.
 */
final class MapCommand {
  static final int BATCH = 2048;
  record Stats(long reads, long mapped, long proper, long rescued, long cells, PairedAligner.Insert insert,
      double seconds) {}

  static Stats run(FmIndex fm, Path fq1, Path fq2, Path samOut, int threads) throws Exception {
    long t0 = System.nanoTime();
    Genome g = fm.genome;
    LongAdder reads = new LongAdder(), mapped = new LongAdder(), proper = new LongAdder(),
              rescued = new LongAdder(), cells = new LongAdder();
    ExecutorService pool = Executors.newFixedThreadPool(threads);
    BlockingQueue<Future<byte[]>> queue = new ArrayBlockingQueue<>(threads * 4);
    PairedAligner.Insert[] ins = new PairedAligner.Insert[1];
    Path tmp = samOut.resolveSibling(samOut.getFileName() + ".tmp");
    try (Fastq a = new Fastq(fq1); Fastq b = new Fastq(fq2);
        OutputStream out = new BufferedOutputStream(Files.newOutputStream(tmp), 1 << 20)) {
      StringBuilder head = new StringBuilder("@HD\tVN:1.6\tSO:unsorted\n");
      for (int i = 0; i < g.names.length; i++)
        head.append("@SQ\tSN:")
            .append(g.names[i])
            .append("\tLN:")
            .append(g.start[i + 1] - g.start[i])
            .append('\n');
      out.write(head.append("@RG\tID:1\tSM:sample\n@PG\tID:helixmap\tPN:helixmap\tVN:1.0\n")
              .toString()
              .getBytes(StandardCharsets.US_ASCII));

      CompletableFuture<Void> writer = CompletableFuture.runAsync(() -> {
        try {
          while (true) {
            byte[] x = queue.take().get();
            if (x.length == 0) return;
            out.write(x);
          }
        } catch (Exception e) {
          throw new CompletionException(e);
        }
      }, Executors.newSingleThreadExecutor(r -> {
        Thread t = new Thread(r, "writer");
        t.setDaemon(true);
        return t;
      }));

      ThreadLocal<Aligner> mine = ThreadLocal.withInitial(() -> new Aligner(fm));
      List<Fastq.Read[]> batch = nextBatch(a, b);
      ins[0] = PairedAligner.estimate(new Aligner(fm), g, batch);
      for (; !batch.isEmpty(); batch = nextBatch(a, b)) {
        List<Fastq.Read[]> work = batch;
        Future<byte[]> job = pool.submit(() -> {
          Aligner al = mine.get();
          long c0 = al.cells;
          PairedAligner pa = new PairedAligner(al, g, ins[0]);
          StringBuilder sb = new StringBuilder(work.size() * 500);
          for (Fastq.Read[] p : work) {
            var r = pa.align(Dna.encode(p[0].bases()), Dna.encode(p[1].bases()));
            Sam.pair(sb, g, p[0], p[1], r);
            reads.add(2);
            if (r.a() != null) mapped.increment();
            if (r.b() != null) mapped.increment();
            if (r.proper()) proper.add(2);
          }
          rescued.add(pa.rescued);
          cells.add(al.cells - c0);
          return sb.toString().getBytes(StandardCharsets.ISO_8859_1);
        });
        while (!queue.offer(job, 1, TimeUnit.SECONDS))
          if (writer.isCompletedExceptionally()) writer.join(); // disk full, worker crash: stop, do not hang
      }
      while (!queue.offer(CompletableFuture.completedFuture(new byte[0]), 1, TimeUnit.SECONDS))
        if (writer.isCompletedExceptionally()) writer.join();
      writer.join();
    } finally {
      pool.shutdownNow();
    }
    Files.move(tmp, samOut,
        StandardCopyOption.REPLACE_EXISTING); // a crash never leaves a half-written file under the final name
    return new Stats(reads.sum(), mapped.sum(), proper.sum(), rescued.sum(), cells.sum(), ins[0],
        (System.nanoTime() - t0) / 1e9);
  }

  private static List<Fastq.Read[]> nextBatch(Fastq a, Fastq b) throws IOException {
    List<Fastq.Read[]> l = new ArrayList<>(BATCH);
    while (l.size() < BATCH) {
      Fastq.Read x = a.next(), y = b.next();
      if (x == null && y == null) break;
      if (x == null || y == null)
        throw new IOException("the two files have different numbers of reads; run 'repair' first");
      if (!x.name().equals(y.name()))
        throw new IOException(
            "reads are out of step: " + x.name() + " is paired with " + y.name() + "; run 'repair' first");
      l.add(new Fastq.Read[] {x, y});
    }
    return l;
  }
}
