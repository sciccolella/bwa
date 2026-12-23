> [!Note]
> **About this fork.** This is a fork of [lh3/bwa](https://github.com/lh3/bwa)
> that adds two options to `bwa mem`: `-J` for reporting all (near-)tied
> alignments and `-Z` for turning clipping off. Without them, the output is
> byte-identical to upstream (except the `@PG` line).
>
> **New option: `-J INT[,INT[,INT]]`** (`margin[,cap[,floor]]`)
>
> - `margin`: a secondary hit is *tied* if its group's best score minus its own
>   score is at most `margin`. `-J 0` reports exact ties only.
> - `cap` (optional, default 0 = unlimited): maximum records written per tie
>   tier, primary included.
> - `floor` (optional, default 0 = best tier only): also report *lower* tie
>   tiers. Secondaries scoring below the best tie group, down to the group's
>   primary score minus `floor`, are clustered into tiers: each tier starts at its
>   own best score and takes hits within `margin` of it. Tiers with at least two
>   hits are written (unique worse hits stay hidden). With `floor` > 0, records
>   also carry `XT:i:k`, the tier number (0 = best tier; a skipped singleton tier
>   still uses a number). `XJ` is then the size of the record's own tier and `XD`
>   stays relative to the primary. Hits below `-D` (0.5) times the best score are
>   never reported, so lower `-D` for deep floors (chains weaker than `-D` are
>   also dropped upstream of this logic).
> - Tied secondaries are written as separate records with flag 0x100, MAPQ 0,
>   `SEQ`/`QUAL` set to `*` and no `XS`.
> - Every non-ALT record in a tie group carries two new tags (plus `XT` when `floor` > 0, see above):
>   - `XJ:i:N`: number of hits in the group within the margin, primary included,
>     counted before the cap. A unique hit has `XJ:i:1`; `XJ` larger than the
>     number of records written means the cap truncated the group.
>   - `XD:i:d`: reported primary score minus this record's `AS`. It is 0 on the
>     primary and can be negative in paired-end mode.
> - Non-tied secondaries are not written unless `-a` is also given. With
>   `-a -J`, all secondaries are written and only the tied ones carry `XJ`/`XD`.
> - `XA` is not generated when `-J` is on (same as with `-a`).
> - Paired-end: each end reports its own ties, and all of an end's records use
>   the other end's reported primary as mate. Pair-level ties are not reported.
> - ALT contigs: ties are computed among primary-assembly hits only; ALT records
>   are written as before, without the new tags.
> - `-J` applies to `bwa mem` only, not to `bwa fastmap`.
>
> **New option: `-Z`** (never clip)
>
> - No CIGAR contains `S` or `H`, including those in `SA`, `XA`, `XB` and `MC`.
>   A read with no alignment over its full length is unmapped.
> - `AS` is the end-to-end score (mismatches and gaps at the read ends count),
>   and `-T`, MAPQ and `-J` use it. `-L` no longer decides between clipping and
>   extending. Hits scoring below `-k` × `-A` (19) are dropped.
> - Split (chimeric) alignments are not produced.
>
> **Caveats of `-Z`**
>
> - **Fewer mapped reads.** Chimeric reads, reads with adapters and many long
>   reads end up unmapped or with a much lower score. Trim adapters first.
> - **Long indels.** An indel longer than about 2 × `-w` (200 bp by default)
>   cannot be aligned through, and the two sides are not joined, so the read is
>   unmapped. Raise `-w` for long reads.
> - **Contig ends.** A read hanging over a contig end is usually unmapped; only
>   sometimes it gets leading or trailing `I`.
> - **MAPQ** can be higher than without `-Z`, because competing partial hits are
>   gone.
> - **Full-length hits can be missed.** Chain filtering (`-D`) runs before
>   extension, so a heavier partial chain can remove a full-length one. An
>   end-to-end path whose running score drops to 0 is lost, and a mate-rescue
>   hit is only extended from its best local segment.
> - **Speed.** Every extension is tried at two band widths, so expect `-Z` to be
>   slower, especially on long reads. Run time has not been measured.
> - **Testing.** Only synthetic data so far, not a real genome.
>
> **How to run**
>
> Build and index as usual (`make`, `./bwa index ref.fa`), then:
>
> ```sh
> # secondaries tied with the best hit (exact ties; no lower tiers)
> bwa mem -J 0 ref.fa reads.fq > out.sam
> # keep only reads with exact ties: tier 0 has more than one hit
> bwa mem -J 0 ref.fa reads.fq | samtools view -e '[XJ]>1'
> # also report lower tie tiers: hits up to 20 below the primary, grouped by score.
> # -D 0.1 lets weaker chains reach the tier logic (default -D 0.5 drops them early)
> bwa mem -D 0.1 -J 0,0,20 ref.fa reads.fq > out.sam
> # only the records of lower tiers (XT >= 1)
> bwa mem -D 0.1 -J 0,0,20 ref.fa reads.fq | samtools view -e '[XT]>=1'
> # tolerate 5 score points inside a tier, at most 3 records per tier, floor 30
> bwa mem -D 0.1 -J 5,3,30 ref.fa reads.fq > out.sam
> ```
>
> Example: with a unique best hit (AS 150) and two copies at AS 135, `-J 0` writes
> only the primary (`XJ:i:1`). `-J 0,0,15 -D 0.1` also writes the two copies,
> each with `XJ:i:2 XD:i:15 XT:i:1`. For high-copy repeats consider raising `-c`.
>
> How it works, with figures and examples: [How `-J` works](#how--j-works).
> Details: [`dev/all-ties/CHANGELOG.md`](dev/all-ties/CHANGELOG.md), [`dev/all-ties/CHANGELOG-tiers.md`](dev/all-ties/CHANGELOG-tiers.md).

## How `-J` works

All numbers below come from real `bwa mem` runs on a toy reference (script: [`dev/all-ties/figures/run_readme.sh`](dev/all-ties/figures/run_readme.sh), data generator: [`gen_readme.py`](dev/all-ties/figures/gen_readme.py), raw records: [`example_se.tsv`](dev/all-ties/figures/example_se.tsv), [`example_pe.tsv`](dev/all-ties/figures/example_pe.tsv)).
The reference holds the same 400 bp segment in ten places, with 0, 0, 1, 3, 3, 4, 5, 6, 6 and 10 mismatches inside a 150 bp read window.
A mismatch costs 5 points, so the read, taken from an exact copy, has ten hits with `AS` 150, 150, 145, 135, 135, 130, 125, 120, 120 and 100.
The first `-J` field is the `margin`, the second the `cap`, the third the `floor`.

![Figure 1](dev/all-ties/figures/fig1_params.svg)

**Figure 1. The three parameters on the running example (`-D 0.1 -J 5,0,30`).**
The dots are the ten hits of the read on a score axis; equal scores are stacked.
Blue circles are tier 0 (the primary and the hits within `margin` of it), orange squares are lower tiers that are written, the gray diamond is a hit below the floor (not written).
Each bracket is one tier, as wide as `margin` allows from its best hit; the dashed line is `primary - floor`; the dotted line is the `-D` hit cutoff (0.5 × best), far below every hit here.

### `margin`: which hits tie with the primary

A secondary hit is tied if the primary's score minus its own is at most `margin`.
`-J 0` keeps exact ties only, `-J 5` also takes the `AS` 145 hit.
Only the hits of this tier are written, so the lower hits stay hidden.
The `XJ` tag is the size of the tier, so a read with `XJ:i:1` is unique at this margin.

### `cap`: how many records are written

`cap` limits the records per tier, primary included, but `XJ` is counted before the cap.
With `-J 5,2` the tier has three hits and two records, so `XJ:i:3` with two records means the cap truncated the tier.
The cap applies to each tier separately once `floor` is set.

### `floor`: lower tiers

With `floor` > 0, the secondaries scoring below tier 0, down to `primary - floor`, are grouped into lower tiers and written.

- **Anchoring.** A tier starts at its own best score and takes the hits within `margin` of that score. Tiers do not chain: with `-J 5,0,30` the `AS` 125 hit is within 5 of the 130 hit but not of the tier's anchor (135), so it starts tier 2.
- **Singletons stay hidden but are counted.** A lower tier with a single hit is not written, but it takes a number, so `XT` skips it. With `-J 0,0,30` the hits at 145, 130 and 125 are singleton tiers 1, 3 and 4; the written lower tiers are 2 and 5.
- **`XT:i:k`** is the tier number (0 is the best tier). `XJ` is the size of the record's own tier and `XD` stays relative to the primary. `XT` is printed only when `floor` > 0, so plain `-J` output is unchanged.
- **`-D` and `-T` still apply.** The default `-D 0.5` already drops weak chains before the tier logic runs; here it removes the copies scoring 125 and below (they appear with `-a` only when `-D 0.1`). `-D 0.9` leaves only the best tier. A deep `floor` therefore needs a lower `-D`.

![Figure 2](dev/all-ties/figures/fig2_tiers.svg)

**Figure 2. Tier assignment for `-J 0,0,30` (top) and `-J 5,0,30` (bottom), both with `-D 0.1`.**
Same ten hits as Figure 1; each bracket is one tier, labeled with its `XT` number and, for written tiers, its `XJ`.
Filled markers are written (blue circle: tier 0, orange square: lower tier), hollow squares are hidden singleton tiers, the gray diamond is below the floor (dashed line).

### Tags of the example commands

Each row is one tier; the records of a tier are written with the first as the primary (flag 0), the others as secondaries (flag 256, MAPQ 0).
`-` means the tag is absent.

| command | AS of the records | `XJ` | `XD` | `XT` |
|---|---|---|---|---|
| `bwa mem -J 0 ref.fa reads.fq` | `150, 150` | 2 | 0, 0 | - |
| `bwa mem -J 5 ref.fa reads.fq` | `150, 150, 145` | 3 | 0, 0, 5 | - |
| `bwa mem -J 5,2 ref.fa reads.fq` | `150, 150` | 3 | 0, 0 | - |
| `bwa mem -D 0.1 -J 0,0,30 ref.fa reads.fq` | `150, 150` | 2 | 0, 0 | 0 |
|  | `135, 135` | 2 | 15, 15 | 2 |
|  | `120, 120` | 2 | 30, 30 | 5 |
| `bwa mem -D 0.1 -J 5,0,30 ref.fa reads.fq` | `150, 150, 145` | 3 | 0, 0, 5 | 0 |
|  | `135, 135, 130` | 3 | 15, 15, 20 | 1 |
|  | `125, 120, 120` | 3 | 25, 30, 30 | 2 |
| `bwa mem -D 0.1 -J 5,2,30 ref.fa reads.fq` | `150, 150` | 3 | 0, 0 | 0 |
|  | `135, 135` | 3 | 15, 15 | 1 |
|  | `125, 120` | 3 | 25, 30 | 2 |
| `bwa mem -J 0,0,30 ref.fa reads.fq` | `150, 150` | 2 | 0, 0 | 0 |
|  | `135, 135` | 2 | 15, 15 | 2 |
| `bwa mem -D 0.9 -J 0,0,30 ref.fa reads.fq` | `150, 150` | 2 | 0, 0 | 0 |

### Paired-end

Each end is tiered on its own and relative to its own reported hit; every record of an end uses the other end's reported hit as mate.
The reported hit is the one the pair prefers, which is not always the best-scoring one, so `XD` can be negative.
Below, the repeat end is paired with a mate placed next to the `AS` 145 copy: the reported hit scores 145, and the two exact copies, scoring more, sit in tier 0 with `XD` -5.
The lower tiers are measured from 145, not from 150.
The mate end is unique, so it carries `XJ:i:1` and no secondary records.

| command | end | AS of the records | `XJ` | `XD` | `XT` |
|---|---|---|---|---|---|
| `bwa mem -J 0 ref.fa r1.fq r2.fq` | repeat end | `145, 150, 150` | 3 | 0, -5, -5 | - |
|  | mate end | `150` | 1 | 0 | - |
| `bwa mem -D 0.1 -J 0,0,30 ref.fa r1.fq r2.fq` | repeat end | `145, 150, 150` | 3 | 0, -5, -5 | 0 |
|  |  | `135, 135` | 2 | 10, 10 | 1 |
|  |  | `120, 120` | 2 | 25, 25 | 4 |
|  | mate end | `150` | 1 | 0 | 0 |
| `bwa mem -D 0.1 -J 5,0,30 ref.fa r1.fq r2.fq` | repeat end | `145, 150, 150` | 3 | 0, -5, -5 | 0 |
|  |  | `135, 135, 130` | 3 | 10, 10, 15 | 1 |
|  |  | `125, 120, 120` | 3 | 20, 25, 25 | 2 |
|  | mate end | `150` | 1 | 0 | 0 |

[![Build Status](https://github.com/lh3/bwa/actions/workflows/ci.yaml/badge.svg)](https://github.com/lh3/bwa/actions)
[![SourceForge Downloads](https://img.shields.io/sourceforge/dt/bio-bwa.svg?label=SF%20downloads)](https://sourceforge.net/projects/bio-bwa/files/?source=navbar)
[![GitHub Downloads](https://img.shields.io/github/downloads/lh3/bwa/total.svg?style=flat&label=GitHub%20downloads)](https://github.com/lh3/bwa/releases)
[![BioConda Install](https://img.shields.io/conda/dn/bioconda/bwa.svg?style=flag&label=BioConda%20install)](https://anaconda.org/bioconda/bwa)

> [!Note]
> BWA-MEM has been replaced by [minimap2][minimap2] for long reads
> and will be replaced by [minibwa][minibwa] for short reads.
> If you still prefer the exact legacy output of BWA-MEM, try [BWA-MEM2][bwa-mem2] or the compatibility mode of [BWA-MEM3][bwa-mem3].

[minimap2]: https://github.com/lh3/minimap2
[bwa-mem2]: https://github.com/bwa-mem2/bwa-mem2
[bwa-mem3]: https://github.com/fg-labs/bwa-mem3
[minibwa]: https://github.com/lh3/minibwa

## Getting started

	git clone https://github.com/lh3/bwa.git
	cd bwa; make
	./bwa index ref.fa
	./bwa mem ref.fa read-se.fq.gz | gzip -3 > aln-se.sam.gz
	./bwa mem ref.fa read1.fq read2.fq | gzip -3 > aln-pe.sam.gz

## Introduction

BWA is a software package for mapping DNA sequences against a large reference
genome, such as the human genome. It consists of three algorithms:
BWA-backtrack, BWA-SW and BWA-MEM. The first algorithm is designed for Illumina
sequence reads up to 100bp, while the rest two for longer sequences ranged from
70bp to a few megabases. BWA-MEM and BWA-SW share similar features such as the
support of long reads and chimeric alignment, but BWA-MEM, which is the latest,
is generally recommended as it is faster and more accurate. BWA-MEM also has
better performance than BWA-backtrack for 70-100bp Illumina reads.

For all the algorithms, BWA first needs to construct the FM-index for the
reference genome (the **index** command). Alignment algorithms are invoked with
different sub-commands: **aln/samse/sampe** for BWA-backtrack,
**bwasw** for BWA-SW and **mem** for the BWA-MEM algorithm.

## Availability

BWA is released under [GPLv3][1]. The latest source code is [freely
available at github][2]. Released packages can [be downloaded][3] at
SourceForge. After you acquire the source code, simply use `make` to compile
and copy the single executable `bwa` to the destination you want. The only
dependency required to build BWA is [zlib][14].

Since 0.7.11, precompiled binary for x86\_64-linux is available in [bwakit][17].
In addition to BWA, this self-consistent package also comes with bwa-associated
and 3rd-party tools for proper BAM-to-FASTQ conversion, mapping to ALT contigs,
adapter triming, duplicate marking, HLA typing and associated data files.

## Seeking help

The detailed usage is described in the man page available together with the
source code. You can use `man ./bwa.1` to view the man page in a terminal. The
[HTML version][4] of the man page can be found at the [BWA website][5]. If you
have questions about BWA, you may [sign up the mailing list][6] and then send
the questions to [bio-bwa-help@sourceforge.net][7]. You may also ask questions
in forums such as [BioStar][8] and [SEQanswers][9].

## Citing BWA

* Li H. and Durbin R. (2009) Fast and accurate short read alignment with
 Burrows-Wheeler transform. *Bioinformatics*, **25**, 1754-1760. [PMID:
 [19451168][10]]. (if you use the BWA-backtrack algorithm)

* Li H. and Durbin R. (2010) Fast and accurate long-read alignment with
 Burrows-Wheeler transform. *Bioinformatics*, **26**, 589-595. [PMID:
 [20080505][11]]. (if you use the BWA-SW algorithm)

* Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs
 with BWA-MEM. [arXiv:1303.3997v2][12] [q-bio.GN]. (if you use the BWA-MEM
 algorithm or the **fastmap** command, or want to cite the whole BWA package)

Please note that the last reference is a preprint hosted at [arXiv.org][13]. I
do not have plan to submit it to a peer-reviewed journal in the near future.

## Frequently asked questions (FAQs)

1. [What types of data does BWA work with?](#type)
2. [Why does a read appear multiple times in the output SAM?](#multihit)
3. [Does BWA work on reference sequences longer than 4GB in total?](#4gb)
4. [Why can one read in a pair has high mapping quality but the other has zero?](#pe0)
5. [How can a BWA-backtrack alignment stands out of the end of a chromosome?](#endref)
6. [Does BWA work with ALT contigs in the GRCh38 release?](#altctg)
7. [Can I just run BWA-MEM against GRCh38+ALT without post-processing?](#postalt)
8. [Why does BWA use a lot of memory?](#largemem)

#### <a name="type"></a>1. What types of data does BWA work with?

BWA works with a variety types of DNA sequence data, though the optimal
algorithm and setting may vary. The following list gives the recommended
settings:

* Illumina/454/IonTorrent single-end reads longer than ~70bp or assembly
  contigs up to a few megabases mapped to a closely related reference genome:

		bwa mem ref.fa reads.fq > aln.sam

* Illumina single-end reads shorter than ~70bp:

		bwa aln ref.fa reads.fq > reads.sai; bwa samse ref.fa reads.sai reads.fq > aln-se.sam

* Illumina/454/IonTorrent paired-end reads longer than ~70bp:

		bwa mem ref.fa read1.fq read2.fq > aln-pe.sam

* Illumina paired-end reads shorter than ~70bp:

		bwa aln ref.fa read1.fq > read1.sai; bwa aln ref.fa read2.fq > read2.sai
		bwa sampe ref.fa read1.sai read2.sai read1.fq read2.fq > aln-pe.sam

* PacBio subreads or Oxford Nanopore reads to a reference genome:

		bwa mem -x pacbio ref.fa reads.fq > aln.sam
		bwa mem -x ont2d ref.fa reads.fq > aln.sam

BWA-MEM is recommended for query sequences longer than ~70bp for a variety of
error rates (or sequence divergence). Generally, BWA-MEM is more tolerant with
errors given longer query sequences as the chance of missing all seeds is small.
As is shown above, with non-default settings, BWA-MEM works with Oxford Nanopore
reads with a sequencing error rate over 20%.

#### <a name="multihit"></a>2. Why does a read appear multiple times in the output SAM?

BWA-SW and BWA-MEM perform local alignments. If there is a translocation, a gene
fusion or a long deletion, a read bridging the break point may have two hits,
occupying two lines in the SAM output. With the default setting of BWA-MEM, one
and only one line is primary and is soft clipped; other lines are tagged with
0x800 SAM flag (supplementary alignment) and are hard clipped.

#### <a name="4gb"></a>3. Does BWA work on reference sequences longer than 4GB in total?

Yes. Since 0.6.x, all BWA algorithms work with a genome with total length over
4GB. However, individual chromosome should not be longer than 2GB.

#### <a name="pe0"></a>4. Why can one read in a pair have a high mapping quality but the other has zero?

This is correct. Mapping quality is assigned for individual read, not for a read
pair. It is possible that one read can be mapped unambiguously, but its mate
falls in a tandem repeat and thus its accurate position cannot be determined.

#### <a name="endref"></a>5. How can a BWA-backtrack alignment stand out of the end of a chromosome?

Internally BWA concatenates all reference sequences into one long sequence. A
read may be mapped to the junction of two adjacent reference sequences. In this
case, BWA-backtrack will flag the read as unmapped (0x4), but you will see
position, CIGAR and all the tags. A similar issue may occur to BWA-SW alignment
as well. BWA-MEM does not have this problem.

#### <a name="altctg"></a>6. Does BWA work with ALT contigs in the GRCh38 release?

Yes, since 0.7.11, BWA-MEM officially supports mapping to GRCh38+ALT.
BWA-backtrack and BWA-SW don't properly support ALT mapping as of now. Please
see [README-alt.md][18] for details. Briefly, it is recommended to use
[bwakit][17], the binary release of BWA, for generating the reference genome
and for mapping.

#### <a name="postalt"></a>7. Can I just run BWA-MEM against GRCh38+ALT without post-processing?

If you are not interested in hits to ALT contigs, it is okay to run BWA-MEM
without post-processing. The alignments produced this way are very close to
alignments against GRCh38 without ALT contigs. Nonetheless, applying
post-processing helps to reduce false mappings caused by reads from the
diverged part of ALT contigs and also enables HLA typing. It is recommended to
run the post-processing script.

### <a name="largemem"></a>8. Why does BWA use a lot of memory?

This is typically caused by FASTQ generated from a coordinate-sorted BAM.
BWA uses a lot more memory for centromeric reads than for unique reads.
In a FASTQ file generated from a sequencing run, centromeric reads are rare in each batch and rarely cause troubles.
However, in a coordinate-sorted FASTQ file, a whole batch could consist of centromeric reads.
Such a batch will take a lot more memory and time to map; the insert size estimate will be distorted as well.
General rule: ***NEVER*** use Picard SamToFastq on coordiate-sorted BAM;
use samtools [collate+fastq][remap] instead.

[remap]: https://lh3.github.io/2021/07/06/remapping-an-aligned-bam
[1]: http://en.wikipedia.org/wiki/GNU_General_Public_License
[2]: https://github.com/lh3/bwa
[3]: http://sourceforge.net/projects/bio-bwa/files/
[4]: http://bio-bwa.sourceforge.net/bwa.shtml
[5]: http://bio-bwa.sourceforge.net/
[6]: https://lists.sourceforge.net/lists/listinfo/bio-bwa-help
[7]: mailto:bio-bwa-help@sourceforge.net
[8]: http://biostars.org
[9]: http://seqanswers.com/
[10]: http://www.ncbi.nlm.nih.gov/pubmed/19451168
[11]: http://www.ncbi.nlm.nih.gov/pubmed/20080505
[12]: http://arxiv.org/abs/1303.3997
[13]: http://arxiv.org/
[14]: http://zlib.net/
[15]: https://github.com/lh3/bwa/tree/mem
[16]: ftp://ftp.ncbi.nlm.nih.gov/genbank/genomes/Eukaryotes/vertebrates_mammals/Homo_sapiens/GRCh38/seqs_for_alignment_pipelines/
[17]: http://sourceforge.net/projects/bio-bwa/files/bwakit/
[18]: https://github.com/lh3/bwa/blob/master/README-alt.md
