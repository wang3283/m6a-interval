# m6a-interval

This script measures m6A in one soybean sample from YTH-APO1 sequencing data. It reads the BAM files of the sample, with one or more replicates, and reports a level for each of 8,006 candidate m6A intervals.

Each replicate needs two libraries:

- **S**: RNA treated with YTH-APO1.
- **P**: RNA blocked with YTH protein before the same treatment. It is used to estimate conversion that does not depend on m6A.

YTH-APO1 binds m6A and converts nearby C to U, which is sequenced as T. For every interval the script compares the converted reads it finds with the number expected from the background:

```
level = observed converted reads / expected converted reads
```

An interval at background has a level of 1. A level of 1.3 means 30% more conversion than expected.

## Requirements

- Linux, Python 3.8 or later with `numpy` and `pandas`, `samtools`, `gcc`
- Reads aligned to the soybean T2T assembly Wm82-NJAU (chromosomes `GWHCAYC00000001` and so on). BAM files made with another assembly are rejected.

```bash
git clone https://github.com/wang3283/m6a-interval.git
cd m6a-interval
pip install numpy pandas
```

`pileup.c` is compiled the first time the script runs.

## Usage

One replicate:

```bash
python m6a_interval.py -S A1-S.bam -P A1-P.bam -n A -o result
```

Two replicates, with S and P in the same order:

```bash
python m6a_interval.py -S A1-S.bam A2-S.bam -P A1-P.bam A2-P.bam -n A -o result
```

If a library was sequenced more than once, join its BAM files with commas and no spaces:

```bash
python m6a_interval.py -S A1-S.bam,A1-S-add.bam A2-S.bam -P A1-P.bam A2-P.bam -n A -o result
```

| Option | Meaning |
|---|---|
| `-S`, `-P` | BAM files of the S and P libraries (required) |
| `-n` | sample name, used for the output files (required) |
| `-o` | output folder, default is the current folder |
| `-t` | chromosomes processed at the same time, default 8, about 0.6 GB of memory each |
| `--samtools` | path to samtools if it is not in `PATH` |

A sample with 22 Gb of S and 12 Gb of P takes about two minutes with five threads.

## Preparing the BAM files

The BAM files must be sorted by coordinate and indexed. The libraries behind the reference files were processed as follows, and new data should be treated the same way:

```bash
# remove adapters and duplicates
fastp -i raw_1.fq.gz -I raw_2.fq.gz -o tmp_1.fq.gz -O tmp_2.fq.gz --detect_adapter_for_pe --dedup
# cut the 7 nt UMI from both reads
fastp -i tmp_1.fq.gz -I tmp_2.fq.gz -o clean_1.fq.gz -O clean_2.fq.gz --trim_front1 7 --trim_front2 7
# align, filter, sort, index
hisat2 --max-intronlen 10000 -x T2T_index -1 clean_1.fq.gz -2 clean_2.fq.gz \
  | samtools view -b -q 30 - | samtools sort -o A1-S.bam -
samtools index A1-S.bam
```

Duplicates have to be removed while the UMI is still on the reads. With the UMI, identical reads are copies of one molecule. Without it, identical fragments from different molecules would be thrown away as well. The script does not remove duplicates itself.

## What the script does, and why

### 1. Check the input

The script checks that every BAM file exists, is indexed and was aligned to the right assembly, and that there is one P for each S. Coordinates differ between assemblies, so a BAM file from the wrong one could still give numbers, all of them meaningless.

### 2. Count reads from the BAM files

Only reads with mapping quality of at least 30 and bases with quality of at least 30 are used. Secondary and supplementary alignments are skipped, and the overlap of two mates is counted once.

Only a few C in a thousand are converted, which is close to the sequencing error rate, so poor bases would look like signal. Where two mates overlap, the same base of the same molecule has been read twice, and counting it twice would turn one molecule into two pieces of evidence.

The count matrix of Bullseye counts overlapping mates twice and ignores base quality. For this reason neither its matrix nor its site list is used here.

### 3. Keep exonic C that follow an A

About 4.56 million positions are counted. For genes on the minus strand, the change appears as G to A. A DRACH motif is not required.

APOBEC1 prefers C after A, and C in other contexts add mostly noise. It is YTH that recognizes m6A, while the converted base is some C nearby. That C is often not part of the DRACH motif, so filtering by motif would remove real signal.

### 4. Remove unusual positions

| Removed | Rule |
|---|---|
| known C/T variants | already left out of the reference file |
| positions high in every accession | conversion above 5% in the pooled P libraries, marked in the reference file |
| variants of this sample | at least 10 reads and conversion above 30% in S or P |
| paralogues and low-frequency variants of this sample | at least 3 converted reads in P, conversion above 4%, and more than 5 times that of the other accessions |

A C/T difference between the sample and the reference genome is also read as T, and a single one can outweigh the real signal of a whole interval. Reads from a similar gene aligned to the wrong place have the same effect. Replicates are summed for this step, so they all lose the same positions.

### 5. Estimate the background from pooled P libraries

The background rate of each C comes from the pooled P libraries of 44 soybean seed accessions. Every position also receives 300 reads at the average rate of its sequence context, which matters mainly where coverage is low.

One P library has very few converted reads at any single C, and its error would be larger than the signal. Pooling makes the background stable. If the P library of the sample is already part of the pool, the script detects this and subtracts it, so that a sample is never compared with itself.

### 6. Scale the background to each library

Expected counts are adjusted so that they agree with the observed total in each of 64 sequence contexts (bases -3, -2 and +1 relative to the C) and in each of 21 classes of background strength. This is repeated three times, separately for S and P and for every replicate.

Enzyme activity and sequence preference vary from one reaction to the next. Without this step, a more active reaction would raise every interval. The price is that levels are relative within a library: **they cannot show whether one sample has more m6A overall than another.**

### 7. Sum over intervals

Observed and expected counts are added up over all C in an interval. The 8,006 intervals are fixed. They were found by scanning 100 nt windows in the 44 accessions, keeping windows that were consistently above background (false discovery rate of 5% or less), and merging those that overlap.

The converted C is not always the same one, even around the same m6A, so single positions repeat poorly. Neighbouring C report on the same modification, and together they give more reads. Fixed intervals also allow samples to be compared one interval at a time.

Intervals carry a grade. The accessions were split at random into two halves, three times. Intervals above background in both halves every time are grade A (2,852), the others are grade B. Use grade A first.

### 8. Calculate the level and correct it with the P library of the sample

```
level_log2 = log2((O_S + 0.5) / (E_S + 0.5)) - log2((O_P + 120) / (E_P + 120))
level      = 2 ^ level_log2
```

O is the observed and E the expected number of converted reads. If an interval is also high in the P library of the same sample, that part is not m6A and is taken off. A single P library is shallow, so 120 is added to both counts to keep its noise out of the result. The fewer reads it has, the smaller the correction.

### 9. Mark reliability

| `reliability` | Expected converted reads in S | Use |
|---|---|---|
| `good` | 30 or more | can be used |
| `low` | 10 to 30 | indication only |
| `insufficient` | below 10 | no level is given |

The random error of a count is roughly 1/√E. It is about 30% at E = 10, as large as the signal itself, and about 18% at E = 30.

### 10. Compare and merge replicates

Each replicate goes through steps 5 to 8 on its own, and correlations are calculated for every pair. For the merged result, the reads of all replicates are added and the calculation is run again. Averaging the levels instead would give a shallow replicate the same weight as a deep one.

The correlation between P libraries is reported next to that between S libraries. It comes from shared background such as sequence preference of the enzyme, not from m6A, and serves as the blank.

## Output

`NAME_interval.tsv` has one row per interval and opens in Excel.

| Column | Meaning |
|---|---|
| `interval`, `chrom`, `start`, `end`, `strand` | name and position, 1-based, both ends included |
| `gene`, `region`, `distance_to_stop` | gene, part of the transcript, distance to the stop codon in nt |
| `n_C`, `grade` | number of C counted, grade of the interval |
| `S_reads`, `S_converted`, `S_expected` | reads, observed and expected converted reads in S |
| `P_reads`, `P_converted`, `P_expected` | the same for P |
| `level`, `level_log2` | level after correction with P, and its log2 |
| `reliability` | see step 9 |
| `replicates_measured`, `replicates_above_1` | replicates with enough reads, and how many of them have a level above 1 (only with replicates) |
| `rep1_...`, `rep2_...` | values of each replicate (only with replicates) |

`NAME_replicates.tsv` lists the correlations between replicates. `NAME_summary.txt` gives conversion rates, the number of usable intervals and any warnings.

## Reading the results

1. Look at S/P in the summary first. Most earlier libraries lie between 1.15 and 1.54. A lower value means weak YTH-dependent signal. If it is below 1, check whether S and P were swapped.
2. Use intervals with grade A and `good` reliability. With replicates, also ask that `replicates_above_1` equals the number of replicates.
3. To compare two groups of samples, add up `S_converted` and `S_expected` within each group and then take the ratio. Do not average `level` over samples.
4. If an interval differs between samples, check whether P differs in the same way. If it does, the difference is not in m6A.

### How well do replicates agree?

At the present sequencing depth, single intervals of a single sample repeat poorly, mainly because there are too few converted reads:

| Comparison | Expected converted reads | r, S against S | r, P against P |
|---|---|---|---|
| two libraries of one accession (S about 11 Gb and 4 Gb) | 30 or more | 0.20 | 0.41 |
| two groups of 22 accessions, reads pooled | 300 or more | 0.74 | 0.45 |
| two groups of 22 accessions, reads pooled | 1,000 or more | 0.85 | 0.41 |

A single interval in a single sample is therefore only a lead. Conclusions should rest on several samples or several intervals taken together. The correlation of raw conversion rates is usually high, but most of it comes from background that both libraries share, so it should not be reported alone.

## Limitations

- Intervals and background come from soybean seeds. Other tissues can be measured, but only in these 8,006 intervals.
- A higher signal in S than in P does not rule out sequence preference of the fusion protein. The intervals are candidates.
- Overall m6A cannot be compared between samples (step 6).
- The script does not check that S, P and the replicates come from the same accession. Check this with SNPs beforehand.

## Error messages

| Message | What to do |
|---|---|
| `BAM index missing` | run `samtools index file.bam` |
| `was aligned to a different genome` | align again to Wm82-NJAU |
| `S replicates but ... P replicates` | give one P for each S |
| `already holds a result for` | choose another folder or name; results are never overwritten |
| `too many reads, increase TABLE_BITS` | very deep library: change `TABLE_BITS` in `pileup.c` from 23 to 24, delete `pileup` and run again |

## Files

| File | Content |
|---|---|
| `m6a_interval.py` | main script |
| `pileup.c` | counts bases from a BAM file |
| `reference/background.npz` | position, sequence context and pooled P background of every C |
| `reference/intervals.tsv` | the 8,006 intervals and their grades |

Intervals and background will be updated as accessions are added, and interval names may change. Keep to one version within a study.

## License

MIT, see `LICENSE`.
