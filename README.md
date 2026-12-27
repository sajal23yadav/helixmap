# HelixMap

[![tests](https://github.com/sajal23yadav/helixmap/actions/workflows/ci.yml/badge.svg)](https://github.com/sajal23yadav/helixmap/actions/workflows/ci.yml)

**A DNA read aligner, variant caller and antibiotic-resistance screener, written from scratch in Java 21 with no dependencies.**

![51 sequencing reads over the gyrA gene, all showing the same changed letter](docs/pileup.png)

A sequencing machine shreds a genome and returns millions of short fragments, unordered and with errors. HelixMap works out where each one belongs, reports what changed, and lists the resistance genes present.

The picture is its own output on a real bacterial sample. All 51 reads over this spot carry the same changed letter: *gyrA* S84L, a well-known mutation behind fluoroquinolone resistance. The same sample also carries *mecA*, the gene that defines MRSA.

## Results against the standard tools

Real data: two *Staphylococcus aureus* samples, 3.7 million reads, placed on a genome of 2.8 million letters.

| | Sample ERR044595 | Sample ERR064912 |
|---|---|---|
| Reads placed, HelixMap / BWA-MEM | 90.62% / 90.73% | 94.33% / 94.40% |
| **Same position, where both are confident** | **99.93%** | **99.94%** |
| Single-letter changes vs BWA + bcftools (precision / recall) | 98.9% / 96.1% | 99.0% / 95.8% |
| Resistance genes found | 2, including *mecA* | 14, including *mecA* and *tet(M)* |

One million simulated reads, where the right answer is known:

| | HelixMap | BWA-MEM + bcftools |
|---|---|---|
| Reads in the right place | 98.105% | 98.082% |
| Wrong among confident reads | 11 | **0** |
| F1 on single-letter changes | 0.9865 | **0.9881** |
| F1 on insertions and deletions | 0.9711 | **0.9733** |

- **Memory:** the index takes 2.6 MB. A plain suffix array takes 11.3 MB.
- **Speed:** BWA is 1.3 to 2 times faster. It is hand-tuned C with SIMD.

Two full runs on different days gave identical accuracy figures. [Full log](results/reproduce.txt).

## How it works

```mermaid
flowchart LR
  A[Genome] --> B[Suffix array]
  B --> C[FM-index]
  R[Reads] --> D[Exact seeds]
  C --> D
  D --> E[Banded Smith-Waterman]
  E --> F[Pair and rescue mates]
  F --> G[SAM file]
  G --> H[Variants and protein effects]
  R --> I[Resistance genes by set cover]
```

| Step | Idea |
|---|---|
| `SuffixArray`, `FmIndex` | A compressed index of the genome. Extending a match by one letter costs the same at any genome size |
| `Aligner` | Exact seeds rule out nearly every position, so the costly dynamic programming runs on a handful |
| `PairedAligner` | Uses the known gap between a fragment's two ends to settle repeats and rescue damaged reads |
| `MapCommand` | One reader, N workers, one writer. The output is identical for any number of threads |
| `VariantCaller`, `Annotator` | Weighs evidence by base quality, then translates changes into protein effects |
| `Screen` | Greedy set cover, so near-identical genes in the catalogue are not counted twice |

## Run it

```bash
./build.sh                          # needs only JDK 21
./build.sh test                     # needs JUnit 5 (apt install junit5)
scripts/get_data.sh data            # public data, about 230 MB

java -jar target/helixmap.jar map    data/ref/n315.fasta data/ERR044595_1.fq.gz data/ERR044595_2.fq.gz out.sam
java -jar target/helixmap.jar call   data/ref/n315.fasta out.sam out.vcf data/ref/n315.gb
java -jar target/helixmap.jar screen data/abricate_ncbi.fa data/ERR044595_1.fq.gz data/ERR044595_2.fq.gz

scripts/reproduce.sh data           # every number above; needs bwa, samtools and bcftools
```

## How it is tested

Each part is checked against a slow version that is obviously right: naive suffix sorting, naive search, and a full dynamic program over 3,000 random reads. Other tests cover thread counts, planted mutations, damaged files and read pairs that are out of step.

## Limits

- Built for short reads and bacterial genomes. Indexing needs about 20 bytes of memory per letter.
- Duplicate reads are not removed, and one copy of each chromosome is assumed.
- Not a clinical tool. Carrying a gene does not prove that an infection resists the drug.

## Data

Reads come from [nf-core/test-datasets](https://github.com/nf-core/test-datasets/tree/bacass), the N315 reference from [staphopia-ap](https://github.com/staphopia/staphopia-ap), and the NCBI gene catalogue from [ABRicate](https://github.com/tseemann/abricate). File 1 of ERR064912 is out of step with file 2 at about 157,000 positions, which stops BWA with an error. `helixmap repair` fixes the order first.

---
Built with AI assistance (Claude). Every number above comes from running the code in this repository.
