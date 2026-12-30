#!/usr/bin/env python3
"""Quantify m6A intervals in one sample from YTH-APO1 (C-to-U) sequencing.

One replicate:
    python m6a_interval.py -S A1-S.bam -P A1-P.bam -n A -o result
Two replicates:
    python m6a_interval.py -S A1-S.bam A2-S.bam -P A1-P.bam A2-P.bam -n A -o result

S is the library treated with YTH-APO1. P was blocked with YTH before the same treatment.
The level of an interval is the number of converted reads in S divided by the number
expected from the pooled P background, after scaling to the activity of the library.
See README.md for details.
"""
import argparse
import itertools
import os
import shutil
import subprocess
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MIN_MAPQ = 30            # minimum mapping quality
MIN_BASEQ = 30           # minimum base quality
PRIOR_READS = 300        # reads of average background added at every C
OWN_P_WEIGHT = 120       # converted reads added when correcting with the P library of the sample
MIN_EXPECTED = 10        # no level is reported below this
GOOD_EXPECTED = 30       # good from here on
MIN_INTERVALS = 80       # fewer intervals than this give no correlation
N_CONTEXT = 64           # sequence contexts: bases -3, -2 and +1 relative to the C


def stop(message):
    sys.exit('error: ' + message)


def all_bams(args):
    return [bam for library in args.S + args.P for bam in library]


# --------------------------------------------------------------------- input

def prepare(args):
    """Check the input; return the background and the interval table."""
    if not shutil.which(args.samtools):
        stop('samtools not found; install it or give its path with --samtools')
    for name in ('background.npz', 'intervals.tsv'):
        if not os.path.exists(os.path.join(args.reference, name)):
            stop('%s is missing from %s' % (name, args.reference))
    if len(args.S) != len(args.P):
        stop('%d S replicates but %d P replicates; give one P for each S, in the same order' % (len(args.S), len(args.P)))
    bams = all_bams(args)
    if len({os.path.realpath(f) for f in bams}) < len(bams):
        stop('the same BAM file is given twice')

    ref = dict(np.load(os.path.join(args.reference, 'background.npz')))
    lengths = dict(zip(ref['chrom_names'].tolist(), ref['chrom_lengths'].tolist()))
    for bam in bams:
        if not os.path.exists(bam):
            stop('file not found: ' + bam)
        if not any(os.path.exists(x) for x in (bam + '.bai', bam + '.csi', bam[:-4] + '.bai')):
            stop('BAM index missing; run: samtools index ' + bam)
        header = subprocess.run([args.samtools, 'view', '-H', bam], capture_output=True, text=True)
        if header.returncode:
            stop('samtools cannot open %s\n%s' % (bam, header.stderr.strip()))
        found = {}
        for line in header.stdout.splitlines():
            if line.startswith('@SQ'):
                tags = dict(x.split(':', 1) for x in line.split('\t')[1:])
                found[tags['SN']] = int(tags['LN'])
        if any(found.get(c) != n for c, n in lengths.items()):
            stop('%s was aligned to a different genome; the soybean T2T assembly Wm82-NJAU is required (chromosomes %s etc.)'
                 % (bam, ref['chrom_names'][0]))

    if not os.path.exists(args.pileup):                       # compile on first use
        compiler = shutil.which('gcc') or shutil.which('cc')
        if not compiler:
            stop('gcc not found; it is needed to compile pileup.c')
        subprocess.run([compiler, '-O2', '-o', args.pileup, os.path.join(HERE, 'pileup.c')], check=True)
    return ref, pd.read_csv(os.path.join(args.reference, 'intervals.tsv'), sep='\t')


# ------------------------------------------------------------------ counting

def count_chromosome(job):
    """Reads and converted reads at each target C on one chromosome of one BAM."""
    bam, chrom, length, position, strand, samtools, pileup = job
    view = subprocess.Popen([samtools, 'view', '-q', str(MIN_MAPQ), '-F', '0x904', bam, chrom], stdout=subprocess.PIPE)
    pile = subprocess.Popen([pileup, str(MIN_BASEQ), str(length)], stdin=view.stdout, stdout=subprocess.PIPE)
    view.stdout.close()
    record = np.frombuffer(pile.communicate()[0], np.dtype([('pos', '<u4'), ('base', '<u2', 4)]))
    if pile.returncode or view.wait():
        raise RuntimeError('failed to read %s from %s' % (chrom, bam))
    base = np.zeros((len(position), 4), np.int64)             # columns: A, C, G, T
    if len(record):
        row = np.minimum(np.searchsorted(record['pos'], position), len(record) - 1)
        hit = record['pos'][row] == position
        base[hit] = record['base'][row[hit]]
    plus = strand > 0                                         # on the minus strand C to T appears as G to A
    unconverted = np.where(plus, base[:, 1], base[:, 2])
    converted = np.where(plus, base[:, 3], base[:, 0])
    return unconverted + converted, converted


def count_bams(bams, ref, args):
    """Return {bam: (reads, converted)}, in the order of the C positions in the reference."""
    part = [np.flatnonzero(ref['chrom'] == i + 1) for i in range(len(ref['chrom_names']))]
    jobs = [(bam, str(c), int(n), ref['pos'][k], ref['strand'][k], args.samtools, args.pileup)
            for bam in bams for c, n, k in zip(ref['chrom_names'], ref['chrom_lengths'], part)]
    with Pool(args.threads) as pool:
        result = pool.map(count_chromosome, jobs, chunksize=1)
    out = {}
    for b, bam in enumerate(bams):
        reads, converted = np.zeros(len(ref['pos']), np.int64), np.zeros(len(ref['pos']), np.int64)
        for i, k in enumerate(part):
            reads[k], converted[k] = result[b * len(part) + i]
        out[bam] = reads, converted
    return out


# ------------------------------------------------------------ quantification

def unusual(S, P, others):
    """Positions that look like a C/T variant or a paralogue in this sample."""
    (sn, se), (pn, pe), (on, oe) = S, P, others
    high = ((pe > .3 * pn) & (pn >= 10)) | ((se > .3 * sn) & (sn >= 10))
    only_here = (pe >= 3) & (pe > .04 * pn) & (pe * np.maximum(on, 1) > 5 * np.maximum(oe, 1) * pn)
    return high | only_here


def expected(reads, converted, background, ref):
    """Expected converted reads at each C: background rate x reads, scaled to the library by context and background strength."""
    bn, be = background
    context = ref['context'].astype(np.int64)
    by_context = lambda v: np.bincount(context, v, N_CONTEXT)
    mean = by_context(be) / np.maximum(by_context(bn), 1)
    rate = (be + PRIOR_READS * mean[context]) / (bn + PRIOR_READS)
    strength = np.digitize(np.log2(np.maximum(rate, 1e-7) / mean[context]), ref['strength_edges'])
    by_strength = lambda v: np.bincount(strength, v, len(ref['strength_edges']) + 1)
    x = reads * rate
    for _ in range(3):
        x = x * (by_context(converted) / np.maximum(by_context(x), 1e-9))[context]
        x = x * (by_strength(converted) / np.maximum(by_strength(x), 1e-9))[strength]
    return x


def by_interval(value, ref, n):
    k = ref['interval'] >= 0
    return np.bincount(ref['interval'][k], value[k], n)


def measure(S, P, background, ref, n):
    """Counts, expected counts and level of every interval for one pair of S and P libraries."""
    t = pd.DataFrame(index=range(n))
    for name, (reads, converted) in (('S', S), ('P', P)):
        t[name + '_reads'] = by_interval(reads, ref, n).astype(int)
        t[name + '_converted'] = by_interval(converted, ref, n).astype(int)
        t[name + '_expected'] = by_interval(expected(reads, converted, background, ref), ref, n)
    level = np.log2((t.S_converted + .5) / (t.S_expected + .5))
    level -= np.log2((t.P_converted + OWN_P_WEIGHT) / (t.P_expected + OWN_P_WEIGHT))
    t['level_log2'] = level.where(t.S_expected >= MIN_EXPECTED)
    return t


def quantify(counts, table, ref, args):
    """Return the merged result, the replicates, summed S and P, BAMs already in the background, and positions removed."""
    add = lambda pairs: tuple(sum(x[i] for x in pairs) for i in (0, 1))
    library = lambda bams: add([counts[b] for b in bams])
    S, P = [library(x) for x in args.S], [library(x) for x in args.P]            # one entry per replicate
    raw = ref['raw_reads'].astype(np.int64), ref['raw_converted'].astype(np.int64)

    # If the P library of this sample is part of the pooled background, subtract it first.
    # A library in the pool never has more reads than the pool at any position; a new one does.
    inside = [b for bams in args.P for b in bams if all((c <= t).all() for c, t in zip(counts[b], raw))]
    own = library(inside) if inside else (np.zeros_like(raw[0]), np.zeros_like(raw[1]))

    # Judged on the sum of the replicates, so that all replicates lose the same positions
    bad = unusual(add(S), add(P), (raw[0] - own[0], raw[1] - own[1]))
    drop = bad | ref['blank']
    clean = lambda pair: tuple(np.where(drop, 0, v) for v in pair)
    S, P, own = [clean(x) for x in S], [clean(x) for x in P], clean(own)
    background = ref['reads'] - own[0], ref['converted'] - own[1]

    each = [measure(s, p, background, ref, len(table)) for s, p in zip(S, P)]
    merged = measure(add(S), add(P), background, ref, len(table)) if len(each) > 1 else each[0]
    return merged, each, add(S), add(P), inside, int(bad.sum())


def compare(each):
    """Correlation of interval levels between replicates; P against P is the blank."""
    rows = []
    r = lambda a, b, k: np.corrcoef(a[k], b[k])[0, 1] if k.sum() >= MIN_INTERVALS else np.nan
    p_level = lambda t: np.log2((t.P_converted + .5) / (t.P_expected + .5))
    for (i, a), (j, b) in itertools.combinations(enumerate(each, 1), 2):
        for least in (10, 30, 100):
            s = (a.S_expected >= least) & (b.S_expected >= least)
            p = (a.P_expected >= least) & (b.P_expected >= least)
            rows.append(dict(replicate_1=i, replicate_2=j, min_expected=least, S_intervals=s.sum(), S_r=r(a.level_log2, b.level_log2, s),
                             P_intervals=p.sum(), P_r=r(p_level(a), p_level(b), p)))
    return pd.DataFrame(rows)


# -------------------------------------------------------------------- output

def assemble(table, merged, each):
    """Interval annotation, merged result and, if there are several, the values of each replicate."""
    out = pd.concat([table, merged], axis=1)
    out.insert(out.columns.get_loc('level_log2'), 'level', 2 ** out.level_log2)
    out['reliability'] = np.select([out.S_expected >= GOOD_EXPECTED, out.S_expected >= MIN_EXPECTED], ['good', 'low'], 'insufficient')
    if len(each) > 1:
        levels = pd.concat([t.level_log2 for t in each], axis=1)
        out['replicates_measured'] = levels.notna().sum(axis=1)                  # replicates with enough reads
        out['replicates_above_1'] = (levels > 0).sum(axis=1)                     # of these, how many are above background
        for i, t in enumerate(each, 1):
            out = pd.concat([out, t.drop(columns=['S_reads', 'P_reads']).add_prefix('rep%d_' % i)], axis=1)
    return out


def report(table, merged, each, S, P, inside, n_bad, ref, args):
    out = assemble(table, merged, each)
    rate = lambda n, e: 100 * e / max(n, 1)
    low, median, high = ref['ratio_range']
    grade_a = (table.grade == 'A').to_numpy()
    pooled = lambda t, x: t[x + '_converted'][grade_a].sum() / max(t[x + '_expected'][grade_a].sum(), 1e-9)
    background = 'pooled P libraries of %d soybean seed accessions' % ref['n_accessions']
    lines = ['Sample: %s, replicates: %d' % (args.name, len(each)),
             'Background: ' + background + (', minus %d BAM file(s) of this sample' % len(inside) if inside else ''),
             '']
    for i, t in enumerate(each, 1):
        lines += ['Replicate %d' % i, '  S: ' + ', '.join(args.S[i - 1]), '  P: ' + ', '.join(args.P[i - 1]),
                  '  Intervals with expected converted reads >= %d: %d; >= %d: %d' % (
                      MIN_EXPECTED, (t.S_expected >= MIN_EXPECTED).sum(), GOOD_EXPECTED, (t.S_expected >= GOOD_EXPECTED).sum()),
                  '  Level over all grade A intervals: S %.2f, P %.2f' % (pooled(t, 'S'), pooled(t, 'P'))]
    s, p = rate(S[0].sum(), S[1].sum()), rate(P[0].sum(), P[1].sum())
    ratio = s / max(p, 1e-9)
    lines += ['', 'Merged',
              '  C read as T after an A: S %.3f%%, P %.3f%%, S/P = %.2f (most earlier libraries %.2f to %.2f, median %.2f)' % (
                  s, p, ratio, low, high, median),
              '  Intervals with expected converted reads >= %d: %d; >= %d: %d; total: %d' % (
                  MIN_EXPECTED, (out.S_expected >= MIN_EXPECTED).sum(), GOOD_EXPECTED, (out.S_expected >= GOOD_EXPECTED).sum(), len(out)),
              '  Unusual positions removed for this sample: %d' % n_bad]
    if ratio <= 1:
        lines.append('  Warning: conversion in S is not higher than in P; check that S and P are not swapped')
    elif ratio < low:
        lines.append('  Warning: S/P is lower than in most earlier libraries; the YTH-dependent signal is weak')

    path = os.path.join(args.out, args.name)
    files = [path + '_interval.tsv', path + '_summary.txt']
    os.makedirs(args.out, exist_ok=True)
    digits = {c: 2 if c.endswith('expected') else 3 for c in out.columns if c.endswith(('expected', 'level', 'level_log2'))}
    out.round(digits).to_csv(files[0], sep='\t', index=False)
    if len(each) > 1:
        r = compare(each)
        lines += ['', 'Correlation between replicates (S: interval level, P: blank)']
        show = lambda x: 'too few intervals' if np.isnan(x) else '%.2f' % x
        for x in r.itertuples():
            lines.append('  %d and %d, expected >= %d in both: S %s (%d intervals), P %s (%d intervals)' % (
                x.replicate_1, x.replicate_2, x.min_expected, show(x.S_r), x.S_intervals, show(x.P_r), x.P_intervals))
        files.append(path + '_replicates.tsv')
        r.round(3).to_csv(files[-1], sep='\t', index=False)
    with open(files[1], 'w', encoding='utf8') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines) + '\n\nFiles:\n  ' + '\n  '.join(files))


def main():
    library = lambda text: [x for x in text.split(',') if x]
    p = argparse.ArgumentParser(description='Quantify m6A intervals in one sample, with one or more replicates.',
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog='''examples:
  one replicate:
    python m6a_interval.py -S A1-S.bam -P A1-P.bam -n A -o result
  two replicates:
    python m6a_interval.py -S A1-S.bam A2-S.bam -P A1-P.bam A2-P.bam -n A -o result
  replicate 1 sequenced twice:
    python m6a_interval.py -S A1-S.bam,A1-S-add.bam A2-S.bam -P A1-P.bam A2-P.bam -n A -o result''')
    p.add_argument('-S', nargs='+', required=True, metavar='BAM', type=library, help='S library. Separate replicates with spaces; join several BAM files of one replicate with commas, without spaces')
    p.add_argument('-P', nargs='+', required=True, metavar='BAM', type=library, help='P library, written the same way and in the same order')
    p.add_argument('-n', '--name', required=True, help='sample name, used for the output files')
    p.add_argument('-o', '--out', default='.', help='output folder (default: current folder)')
    p.add_argument('-t', '--threads', type=int, default=8, help='chromosomes processed at the same time (default: 8)')
    p.add_argument('--samtools', default='samtools', help='path to samtools')
    p.add_argument('--reference', default=os.path.join(HERE, 'reference'), help='reference folder')
    p.add_argument('--pileup', default=os.path.join(HERE, 'pileup'), help=argparse.SUPPRESS)
    args = p.parse_args()
    if os.path.exists(os.path.join(args.out, args.name + '_interval.tsv')):
        stop('%s already holds a result for %s; choose another folder or name' % (args.out, args.name))
    ref, table = prepare(args)
    bams = all_bams(args)
    print('Counting %d BAM files ...' % len(bams), flush=True)
    counts = count_bams(bams, ref, args)
    print('Quantifying ...\n', flush=True)
    report(table, *quantify(counts, table, ref, args), ref, args)


if __name__ == '__main__':
    main()
