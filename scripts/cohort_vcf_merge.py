#!/usr/bin/env python3
"""Merge existing cohort VCFs and publish the requested variant categories."""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import heapq
import json
import os
from pathlib import Path
import pickle
import re
import shutil
import garbage
import sys
import time

import graphvcfmerge as sv
import graphvcfmerge_snp as snp
import cohort_merge_stats as merge_stats


def add_modes(parser):
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        '--exact', nargs='?', const='auto', default=None, metavar='QUERY_PATHS',
        help='default: like --all, and realign merged SVs against the indexed '
             'assemblies (NAME FASTA [FAI] per line; default: the cohort\'s '
             'inputs/query_paths.normalized.txt)')
    for name, help_text in (
        ('all', 'merge into separate cohort.sv.vcf, cohort.indel.vcf and cohort.snp.vcf'),
        ('svonly', 'merge SVs at or above --svcutoff into cohort.sv.vcf'),
        ('snp', 'merge only SNPs into cohort.snp.vcf'),
        ('svindel', 'merge SVs and split by size into cohort.sv.vcf and cohort.indel.vcf'),
    ):
        group.add_argument('--' + name, dest='merge_mode', action='store_const', const=name, help=help_text)
    # Not --no-realignment: the cohort-call pipeline and LinGraph already use
    # that for graph-CIGAR/VCF realignment.
    parser.add_argument(
        '--no-merge-realignment', action='store_true',
        help='with --exact: do not realign shifted members onto their row\'s '
             'breakpoint (the forced shift still moves small shifts unless --no-shift)')
    parser.add_argument(
        '--no-shift', action='store_true',
        help='with --exact: no forced shift (movement rule with edge I/D) of shifted '
             'members; with --no-merge-realignment every shifted member keeps its own row')
    return group


def resolve_mode(args):
    return getattr(args, 'merge_mode', None) or 'all'


def resolve_exact(args):
    """--exact value ('auto' or a query-path list); None for an explicit mode."""
    if getattr(args, 'merge_mode', None):
        return None
    return getattr(args, 'exact', None) or 'auto'


def resolve_realignment(args):
    """False for --no-merge-realignment, which only applies to --exact."""
    if not getattr(args, 'no_merge_realignment', False):
        return True
    if resolve_exact(args) is None:
        raise ValueError('--no-merge-realignment applies to --exact only')
    return False


def resolve_shift(args):
    """False for --no-shift, which only applies to --exact."""
    if not getattr(args, 'no_shift', False):
        return True
    if resolve_exact(args) is None:
        raise ValueError('--no-shift applies to --exact only')
    return False


def mode_arguments(args):
    """Command-line form of the resolved mode, for forwarding to a backend."""
    exact = resolve_exact(args)
    if exact is None:
        return ['--' + resolve_mode(args)]
    return (['--exact'] + ([] if exact == 'auto' else [str(exact)])
            + ([] if resolve_realignment(args) else ['--no-merge-realignment'])
            + ([] if resolve_shift(args) else ['--no-shift']))


def file_stamp(path):
    """Resolved path, size and mtime: a file edited in place gets a new stamp."""
    path = Path(path)
    if not path.is_file():
        return [str(path)]
    stat = path.stat()
    return [str(path.resolve()), stat.st_size, stat.st_mtime_ns]


def exact_input_stamps(query_paths, references):
    """Stamps of every --exact input the merge reads: the query-path list,
    each assembly FASTA (and index) it names, and the reference FASTAs."""
    queries = sv.read_query_paths(query_paths)
    return [file_stamp(query_paths),
            [[name, file_stamp(fasta), file_stamp(fai)]
             for name, (fasta, fai) in sorted(queries.items())],
            [[file_stamp(path), file_stamp(str(path) + '.fai')] for path in references]]


def exact_inputs(output, exact, references=()):
    """Query-path list and reference FASTAs for --exact.

    'auto' uses the cohort's normalized query list; without explicit FASTAs,
    the run configuration's reference and the lifted local templates are used.
    """
    output = Path(output)
    query_paths = (output/'inputs/query_paths.normalized.txt'
                   if exact == 'auto' else Path(exact))
    references = [str(path) for path in references]
    if not references:
        run_config = output/'inputs/cohort_call.run.json'
        if run_config.is_file():
            references.append(json.loads(run_config.read_text())['reference_fasta'])
        # Reference-free calls are on alternative loci (or, in older runs,
        # on local templates); either FASTA holds their sequences.
        for templates in (output/'checkpoints/alternative_loci.fa',
                          output/'checkpoints/local_reference_templates.fa'):
            if templates.is_file():
                references.append(str(templates))
    if not query_paths.is_file() or not references:
        raise ValueError(
            f'--exact needs a query-path list ({query_paths}) and reference '
            'FASTAs (--reference-fasta, or a cohort output folder); '
            'pass --all to merge without realignment')
    return str(query_paths), references


def output_paths(output, mode):
    kinds = {'all': ('sv', 'indel', 'snp'), 'svindel': ('sv', 'indel'), 'svonly': ('sv',), 'snp': ('snp',)}[mode]
    return [Path(output) / f'cohort.{kind}.vcf' for kind in kinds]


# Insertions of at least this size that one haplotype carries (NSUP=1) are
# published to their own file, cohort.unusesingleton.vcf, with every row nested
# in them, instead of cohort.sv/indel/snp.vcf, which the graph export and
# everything downstream read; all four files together are the whole merge.
# 0 keeps them in the cohort files. NSUP counts haplotypes, not alleles: one
# haplotype carrying the insertion twice (e.g. 2 copies 1 bp apart) gets
# nested rows for their differences, and small ones (indel and SNP rows) are
# appended to cohort.unusesingleton.vcf after its SV rows.
# An insertion whose carrier has a PA name (FORMAT/ALLELENAME) was called
# inside one alignment (a block and its anchors), not from a gap-fill row
# between alignments: it stays in the cohort files, with the rows nested in it.
# The exception is an insertion whose position is inferred, not aligned
# (INFO/PACLASS): chain-placed (consecutivedup: consecutive source-locus
# pieces joined and placed by the query walk) or rescued (anchorplaced:
# unmapped sequence inserted at the point GenomeLift gave its PA). Like an
# insertion without a PA name it is a low-confidence call: one of at least
# this size on one haplotype is moved whether or not it has a PA name. Smaller
# ones stay, and so does one a second haplotype carries (NSUP >= 2).
LARGE_SINGLETON_SIZE = 10000
CHAIN_PLACED_CLASS = 'consecutivedup'
LIFT_PLACED_CLASS = 'anchorplaced'
INFERRED_PLACE_CLASSES = (CHAIN_PLACED_CLASS, LIFT_PLACED_CLASS)
# Deletions follow the same rule since 2026-11-16: one of at least this size
# on one haplotype whose carrier has no PA name (derived between alignments,
# not called inside one) is moved too.
ROUTED_TYPES = ('INS', 'DEL')


def large_singleton_path(output, size=None):
    """cohort.unusesingleton.vcf: the rows left out of the cohort files (the
    size no longer names the file)."""
    return Path(output) / 'cohort.unusesingleton.vcf'


def previous_large_singleton_path(output, size):
    """The name merges from 2026-11-08 to 2026-11-15 used, same layout:
    cohort.10Ksingleton.vcf for 10000 (cohort.<BP>bpsingleton.vcf for a size
    that is not whole kb)."""
    label = f'{size // 1000}K' if size % 1000 == 0 else f'{size}bp'
    return Path(output) / f'cohort.{label}singleton.vcf'


def published_large_singleton_path(output, size):
    """The singleton file a merge folder holds: cohort.unusesingleton.vcf, or
    the file under its previous name when only that one is there."""
    path, previous = large_singleton_path(output, size), previous_large_singleton_path(output, size)
    return previous if previous.is_file() and not path.is_file() else path


def old_large_singleton_path(output, size):
    """The name merges before 2026-11-08 used: cohort.sv.10Ksingleton.vcf
    (the nested indel/SNP rows were not in it)."""
    path = previous_large_singleton_path(output, size)
    return path.with_name(path.name.replace('cohort.', 'cohort.sv.', 1))


VCF_DEFINITIONS = ('##INFO=', '##FORMAT=', '##FILTER=', '##ALT=')

# A sample column whose fields after GT are all missing ('0:.:.:.' or
# '.:.:.:.', as many fields as FORMAT) is published as its GT alone ('0' or
# '.'): VCF allows trailing FORMAT fields to be dropped. Any other column is
# kept as it is.

def shorten_sample_columns(line):
    """LINE (one VCF row, str or bytes) with each empty sample column cut to its GT."""
    text = not isinstance(line, bytes)
    tab, newline, missing = ('\t', '\n', ':.') if text else (b'\t', b'\n', b':.')
    start = before = -1
    for _ in range(9):                  # the tabs around FORMAT
        before, start = start, line.find(tab, start + 1)
        if start < 0:
            return line
    width = line.count(':' if text else b':', before, start)
    end = len(line) - 1 if line.endswith(newline) else len(line)
    if not width or line.find(missing, start, end) < 0:
        return line
    # Doubled tabs keep neighbouring columns from sharing one, so each replace
    # (C speed) cuts whole columns only.
    tail = (line[start:end] + tab).replace(tab, tab * 2)
    for gt in ('0', '.') if text else (b'0', b'.'):
        tail = tail.replace(tab + gt + missing * width + tab, tab + gt + tab)
    return line[:start] + tail.replace(tab * 2, tab)[:-1] + line[end:]


def append_vcf_rows(target, parts):
    """Append the data rows of PARTS (VCFs with the same samples) to TARGET.
    Definition lines a part has and TARGET lacks are added to its header
    (TARGET is then rewritten). Returns the number of rows appended."""
    def header(path):
        lines = []
        with open(path) as handle:
            for line in handle:
                lines.append(line)
                if line.startswith('#CHROM'):
                    return lines
        raise ValueError(f'{path}: no #CHROM line')
    head = header(target)
    known, missing = set(head), []
    for part in parts:
        lines = header(part)
        if lines[-1] != head[-1]:
            raise ValueError(f'{part}: sample columns differ from {target}')
        for line in lines[:-1]:
            if line.startswith(VCF_DEFINITIONS) and line not in known:
                known.add(line)
                missing.append(line)
    temporary = Path(str(target) + '.tmp')
    if missing:
        with open(target, 'rb') as source, open(temporary, 'wb') as out:
            for _ in range(len(head)):
                source.readline()
            out.write(''.join(head[:-1] + missing + head[-1:]).encode())
            shutil.copyfileobj(source, out, 1 << 24)
        os.replace(temporary, target)
    appended = 0
    with open(target, 'ab') as out:
        for part in parts:
            with open(part, 'rb') as source:
                for line in source:
                    if line.startswith(b'#') or not line.strip():
                        continue
                    out.write(line if line.endswith(b'\n') else line + b'\n')
                    appended += 1
    return appended


def carrier_has_pa(line, start):
    """True when the carrier of LINE (one NSUP=1 VCF row, str or bytes; START
    = the offset of its FORMAT column) has a PA name: any FORMAT/ALLELENAME
    value of the GT 1 column that is not '.'."""
    text = not isinstance(line, bytes)
    tab, colon, comma, name, carrier, newline, missing = (
        ('\t', ':', ',', 'ALLELENAME', '\t1:', '\r\n', ('', '.')) if text else
        (b'\t', b':', b',', b'ALLELENAME', b'\t1:', b'\r\n', (b'', b'.')))
    end = line.find(tab, start)
    if end < 0:
        return False
    keys = line[start:end].split(colon)
    if name not in keys:
        return False
    first = line.find(carrier, end)
    if first < 0:
        return False
    last = line.find(tab, first + 1)
    fields = line[first + 1:last if last >= 0 else len(line)].rstrip(newline).split(colon)
    index = keys.index(name)
    return index < len(fields) and any(value not in missing for value in fields[index].split(comma))


class LargeSingletons:
    """Routes rows while a merged SV file is written: an insertion or deletion
    of at least MIN_SIZE with NSUP=1 whose carrier has no PA name
    (carrier_has_pa) or whose position is inferred (PACLASS consecutivedup or
    anchorplaced), and any row on such a row (CHROM = its ID).
    keep() fixes the IDs routed so far (from cohort.sv.vcf) before the indel
    and SNP files are written, so the rows on them there are found too."""

    def __init__(self, min_size):
        self.min_size, self.ids, self.kept = int(min_size), set(), set()

    def keep(self):
        """The IDs routed so far stay routed through later reset() calls."""
        self.kept = set(self.ids)

    def reset(self):
        """Forget the IDs routed since keep() (the rows are written again from the start)."""
        self.ids = set(self.kept)

    def __call__(self, line):
        """True when LINE (str or bytes, one VCF row) goes to the singleton file."""
        # Only CHROM, ID and INFO are cut out: the sample columns of a wide
        # row are never copied or split.
        tab = b'\t' if isinstance(line, bytes) else '\t'
        ends, start = [], 0
        for column in range(8):
            start = line.find(tab, start)
            if start < 0:
                if column < 7:
                    return False
                start = len(line.rstrip(b'\r\n' if tab == b'\t' else '\r\n'))   # no sample columns
            ends.append(start)
            start += 1
        piece = (lambda a, b: line[a:b].decode()) if isinstance(line, bytes) else (lambda a, b: line[a:b])
        chrom, row_id = piece(0, ends[0]), piece(ends[1] + 1, ends[2])
        if chrom in self.ids:
            self.ids.add(row_id)
            return True
        info_text = piece(ends[6] + 1, ends[7])
        if 'NSUP=1' not in info_text or ('SVTYPE=INS' not in info_text and 'SVTYPE=DEL' not in info_text):
            return False
        info = {}
        for item in info_text.split(';'):
            key, _, value = item.partition('=')
            if key in ('SVTYPE', 'NSUP', 'MAXSIZE', 'SVLEN', 'PACLASS'):
                info[key] = value
        if info.get('SVTYPE') not in ROUTED_TYPES or info.get('NSUP') != '1':
            return False
        size = info.get('MAXSIZE', '')
        if size in ('', '.'):
            size = info.get('SVLEN', '')
        size = size.lstrip('-')
        if not size.isdigit() or int(size) < self.min_size:
            return False
        # An insertion at an inferred position (chain-placed or rescued) is
        # routed with or without a PA name; any other only without one.
        if info.get('PACLASS') not in INFERRED_PLACE_CLASSES and carrier_has_pa(line, ends[7] + 1):
            return False
        self.ids.add(row_id)
        return True


def input_paths(output, listing=None):
    output = Path(output)
    if listing:
        paths = sv.expand_vcf_inputs(sv.read_vcf_input_lists([str(listing)]))
    else:
        listing = next((p for p in (output/'inputs/mergevcf.list', output/'lingraph/vcfs.list') if p.is_file()), None)
        if listing:
            return input_paths(output, listing)
        run_config = output/'inputs/cohort_call.run.json'
        if run_config.is_file():
            config = json.loads(run_config.read_text())
            paths = [str(output/'samples'/sample/(sample + '.vcf')) for sample in config['selected_samples']]
        else:
            paths = [str(p) for p in sorted((output/'samples').glob('*/*.vcf')) if p.name == p.parent.name + '.vcf']
    if not paths:
        raise FileNotFoundError(f'no existing per-sample VCFs or mergevcf.list found in {output}')
    for path in paths:
        if not Path(path).is_file():
            raise FileNotFoundError(f'missing merge input: {path}')
    return paths


def combine(paths, output, split=None):
    """Union compatible headers/samples and coordinate-sort VCF records on disk.
    SPLIT = (route, other path): the rows ROUTE(row) accepts are written to
    the other file (same header) instead of OUTPUT; ROUTE.reset() restarts it.
    Returns [(path, cohort_merge_stats table)] for OUTPUT (and the other file):
    the rows each one received, counted while they are written."""
    paths = [str(path) for path in paths]
    samples, metadata, seen, file_samples, definitions = [], [], set(), [], {}
    known = set()
    for path in paths:
        meta, names = sv.collect_vcf_header_info(path)
        if not names or len(names) != len(set(names)):
            raise ValueError(f'{path}: expected unique VCF sample columns')
        file_samples.append(names)
        for name in names:
            if name not in known:
                known.add(name)
                samples.append(name)
        for line in meta:
            if line.startswith('##source=merge_locus_vcfs_'):
                continue
            if line.startswith('##pseudoLinearMapping'):
                continue
            if line.startswith('##contig=<'):
                values = sv._parse_structured_meta(line, 'contig')
                name, length = values['ID'], values.get('length')
                if name in definitions and definitions[name] != length:
                    raise ValueError(f'conflicting contig lengths for {name!r}')
                if name in definitions:
                    continue
                definitions[name] = length
            if line not in seen:
                metadata.append(line)
                seen.add(line)
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    contig_order = sv._contig_order(metadata)
    stats = [merge_stats.RowStats(output)] + ([merge_stats.RowStats(split[1])] if split else [])

    def tables():
        return [(s.path, s.table()) for s in stats]

    if len(paths) == 1 and _combine_sorted(paths[0], output, metadata, samples, contig_order, split, stats):
        return tables()
    for s in stats:
        s.reset()
    import tempfile
    with tempfile.TemporaryDirectory(prefix='combine-vcf-', dir=output.parent) as directory:
        body, ordered = Path(directory)/'rows.tsv', Path(directory)/'sorted.tsv'
        with body.open('w') as handle:
            for path, names in zip(paths, file_samples):
                indexes = {name: index for index, name in enumerate(names)}
                with sv.open_text(path) as source:
                    for number, raw in enumerate(source, 1):
                        if raw.startswith('#') or not raw.strip():
                            continue
                        row = sv.parse_vcf_record(raw, number)
                        if len(row.samples) != len(names):
                            raise ValueError(f'{path}:{number}: sample column count differs from header')
                        row.samples = [row.samples[indexes[name]] if name in indexes else
                                       sv._state_sample_field('.', row.fmt) for name in samples]
                        handle.write(f'{contig_order.get(row.chrom, len(contig_order))}\t' + sv.format_vcf_record(row) + '\n')
        sv.run_sort(str(body), str(ordered), ['-k1,1n', '-k2,2', '-k3,3n', '-k5,5', '-k6,6', '-k4,4'])
        with snp.atomic_output(output) as handle, \
                (snp.atomic_output(split[1]) if split else contextlib.nullcontext()) as other:
            sv.write_vcf_header(handle, metadata, samples, 'small')
            if other is not None:
                sv.write_vcf_header(other, metadata, samples, 'small')
            with ordered.open() as source:
                for raw in source:
                    row = shorten_sample_columns(raw.split('\t', 1)[1])
                    if other is not None and split[0](row):
                        other.write(row)
                        stats[1].add(row)
                    else:
                        handle.write(row)
                        stats[0].add(row)
    return tables()


# A merged VCF arrives in (or close to) publication order: its rows are copied
# in one pass, or its few sorted runs k-way merged, instead of the full sort.
_SORTED_RUNS_LIMIT = 64


class _Unsortable(Exception):
    """A row only the full parse and sort reproduces (or reports) exactly."""


def _combine_sorted(path, output, metadata, samples, contig_order, split=None, stats=None):
    """Write one file's rows in the order combine()'s external sort gives:
    contig rank, CHROM, POS, REF, ALT, ID, then the whole line (sort's last
    resort), compared as bytes like LC_ALL=C.  False when the full sort is
    needed (odd rows, too many runs, gzip input)."""
    if str(path).endswith('.gz') or str(output).endswith('.gz'):
        return False
    ranks = {name.encode(): rank for name, rank in contig_order.items()}
    unknown, columns = len(contig_order), 9 + len(samples)

    def key(line):
        fields = line.split(b'\t', 6)
        if len(fields) < 7 or b'\r' in line or line.count(b'\t') != columns - 1:
            raise _Unsortable
        try:
            pos = int(fields[1])
        except ValueError:
            raise _Unsortable from None
        if b'%d' % pos != fields[1]:
            raise _Unsortable  # the full parse rewrites POS
        return ranks.get(fields[0], unknown), fields[0], pos, fields[3], fields[4], fields[2], line

    def rows(source, start=0, end=None):
        """(offset, line) of each data row in [start, end)."""
        source.seek(start)
        offset = start
        while end is None or offset < end:
            raw = source.readline()
            if not raw:
                return
            offset += len(raw)
            if raw.startswith(b'#') or not raw.strip():
                continue
            yield offset - len(raw), raw[:-1] if raw.endswith(b'\n') else raw

    def keyed(start, end):
        with open(path, 'rb') as source:
            for _offset, line in rows(source, start, end):
                yield key(line)

    try:
        with snp.atomic_output(output) as handle, \
                (snp.atomic_output(split[1]) if split else contextlib.nullcontext()) as other_handle:
            sv.write_vcf_header(handle, metadata, samples, 'small')
            handle.flush()
            out = handle.buffer
            body = out.tell()
            other = other_body = None
            if other_handle is not None:
                sv.write_vcf_header(other_handle, metadata, samples, 'small')
                other_handle.flush()
                other = other_handle.buffer
                other_body = other.tell()

            def write(line):
                line = shorten_sample_columns(line)
                if other is not None and split[0](line):
                    other.write(line + b'\n')
                    stats and stats[1].add(line)
                else:
                    out.write(line + b'\n')
                    stats and stats[0].add(line)

            starts, previous = [], None
            with open(path, 'rb') as source:
                for offset, line in rows(source):
                    current = key(line)
                    if previous is None or current < previous:
                        starts.append(offset)
                        if len(starts) > _SORTED_RUNS_LIMIT:
                            raise _Unsortable
                    if len(starts) == 1:
                        write(line)
                    previous = current
            if len(starts) > 1:
                out.seek(body)
                out.truncate()
                if other is not None:
                    other.seek(other_body)
                    other.truncate()
                    split[0].reset()
                for s in stats or ():
                    s.reset()
                ends = starts[1:] + [None]
                for current in heapq.merge(*(keyed(start, end) for start, end in zip(starts, ends))):
                    write(current[-1])
    except _Unsortable:
        if split:
            split[0].reset()     # combine() writes every row again
        return False
    return True


def cleanup_merge_directories(output, directories, *, protected=()):
    """Remove completed-merge scratch, never the output root or its parents."""
    output = Path(output).resolve()
    protected = [output, *(Path(path).resolve() for path in protected)]
    candidates = []
    for value in directories:
        path = Path(value)
        if path.is_symlink():
            raise ValueError(f'refusing to clean a symlinked merge directory: {path}')
        path = path.resolve()
        if any(path == target or path in target.parents for target in protected):
            raise ValueError(f'merge cleanup would remove a protected path: {path}')
        if path.exists() and not path.is_dir():
            raise ValueError(f'merge cleanup target is not a directory: {path}')
        if path not in candidates:
            candidates.append(path)
    # Validate every target before deleting any of them.
    sv._exact_release()
    for path in candidates:
        if path.exists():
            for attempt in range(2):
                try:
                    garbage.discard(path)
                    print(f'[cohort-merge] removed temporary directory: {path}', flush=True)
                    break
                except OSError as error:
                    if attempt:
                        # The merged VCFs are already published: leftover
                        # scratch (e.g. an NFS .nfs* file of a file another
                        # process still has open) must not fail the merge.
                        print(f'[cohort-merge] warning: could not remove temporary directory '
                              f'{path}: {error}; remove it once no merge process is running',
                              file=sys.stderr, flush=True)
                    else:
                        time.sleep(5)


SAMPLE_HEADERS = 'cohort.samples.headers.gz'
SAMPLE_HEADER_PREFIXES = ('##referenceCoverage', '##pseudoLinearMapping')


def write_sample_headers(sample_vcfs, target):
    """Each input sample's coverage and mapping-run header lines (dropped
    from merged headers), as SAMPLE<TAB>LINE, so the merged files can be
    split back into individual grVCFs (tools/convert_merged_grvcf.py)."""
    import gzip
    import re
    sample_attr = re.compile(r'[<,]Sample="?([^",>]+)"?')
    target = Path(target)
    temporary = target.with_name(target.name + '.tmp')
    with gzip.open(temporary, 'wt') as out:
        for path in sample_vcfs:
            samples = []
            with sv.open_text(str(path)) as handle:
                lines = []
                for line in handle:
                    if line.startswith('#CHROM'):
                        samples = line.rstrip('\n').split('\t')[9:]
                        break
                    if line.startswith(SAMPLE_HEADER_PREFIXES):
                        lines.append(line.rstrip('\n'))
            for line in lines:
                named = sample_attr.search(line)
                owners = [named.group(1)] if named else samples
                for sample in owners:
                    out.write(f'{sample}\t{line}\n')
    temporary.replace(target)
    return target


def publish(output, mode, *, sv_input=None, snp_input=None, indel_input=None,
            cleanup_tmpdirs=(), sample_vcfs=None, large_singleton_size=LARGE_SINGLETON_SIZE):
    targets = output_paths(output, mode)
    sources = {'all': [sv_input, indel_input, snp_input], 'svonly': [sv_input],
               'snp': [snp_input], 'svindel': [sv_input, indel_input]}[mode]
    if any(path is None or not Path(path).is_file() for path in sources):
        raise ValueError(f'{mode}: missing merged input VCFs: {sources}')
    # Large singleton insertions go to their own file while cohort.sv.vcf is
    # written (no second pass, no copy).
    splits = {}
    if large_singleton_size and mode != 'snp':
        route = LargeSingletons(large_singleton_size)
        splits[str(targets[0])] = (route, large_singleton_path(output, large_singleton_size))
    if splits and mode in ('svindel', 'all'):
        # The rows nested in a moved insertion (at any depth: an indel row on
        # it, an SNP row on that) leave the indel and SNP files too, so one
        # file after the other: each needs the IDs moved before it. They are
        # appended to the singleton file after its SV rows.
        singletons = splits[str(targets[0])][1]
        tables = combine([sources[0]], targets[0], splits[str(targets[0])])
        parts = []
        for source, target in zip(sources[1:], targets[1:]):
            route.keep()
            part = singletons.with_name(f'{singletons.name}.{target.name.split(".")[1]}.part')
            parts.append(part)
            for path, table in combine([source], target, (route, part)):
                # The singleton file's rows from this file, by their own kinds.
                tables.append((singletons if path == str(part) else path, table))
        appended = append_vcf_rows(singletons, parts)
        for part in parts:
            part.unlink()
        print(f'[cohort-merge] {appended} indel/SNP row(s) nested in large singleton insertions '
              f'appended to {singletons}', flush=True)
    elif mode in ('svindel', 'all'):
        # One process per category file: each combine is a separate stream.
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=len(targets)) as pool:
            tables = [table for done in [pool.submit(combine, [source], target, splits.get(str(target)))
                                         for source, target in zip(sources, targets)]
                      for table in done.result()]
    else:
        tables = combine(sources, targets[0], splits.get(str(targets[0])))
    for _route, path in splits.values():
        rows = sum(1 for line in open(path) if not line.startswith('#'))
        print(f'[cohort-merge] large singleton insertions and deletions (NSUP=1, >= {large_singleton_size} bp, '
              f'carrier without a PA name, chain-placed or rescued) and the rows nested in them: '
              f'{rows} row(s) in {path}', flush=True)
        previous = previous_large_singleton_path(output, large_singleton_size)
        if previous.is_file():
            print(f'[cohort-merge] WARNING: {previous} is the singleton file of an earlier merge '
                  f'(previous name); {Path(path).name} replaces it', flush=True)
    merge_stats.write_summary(output, tables)
    if sample_vcfs is None:
        try:
            sample_vcfs = input_paths(output)
        except (OSError, ValueError, KeyError):
            sample_vcfs = None
    if sample_vcfs:
        write_sample_headers(sample_vcfs, Path(output) / SAMPLE_HEADERS)
    else:
        print(f'[cohort-merge] warning: input per-sample VCFs unknown; {SAMPLE_HEADERS} '
              'not written, so these merged files cannot be split back with each sample\'s '
              'coverage (pass -I VCF_LIST to publish)', file=sys.stderr, flush=True)
    cleanup_merge_directories(output, cleanup_tmpdirs,
                              protected=[*targets, *(path for _route, path in splits.values())])
    return targets


def run(output, mode='svonly', *, listing=None, paths=None, processes=1, cutoff=20,
        merge_distance=500, size_similarity=.5, sequence_similarity=.7, var_in_insert=100,
        kmermatch=sv.DEFAULT_KMERMATCH, dry_run=False, keep_merge_tmpdir=False,
        ignore_full_locus_dup_insertions=True, exact=None, reference_fastas=(),
        realignment=True, shift=True, large_singleton_size=LARGE_SINGLETON_SIZE):
    paths = list(paths) if paths is not None else input_paths(output, listing)
    if exact and mode != 'all':
        raise ValueError('--exact merges like --all')
    if not realignment and not exact:
        raise ValueError('--no-realignment applies to --exact only')
    if not shift and not exact:
        raise ValueError('--no-shift applies to --exact only')
    if not paths or processes < 1 or cutoff < 1:
        raise ValueError('merge requires input VCFs and positive process count/cutoff')
    print(f'[cohort-merge] mode={mode}; {len(paths)} input VCFs; {processes} workers', flush=True)
    if dry_run:
        if exact:
            exact_inputs(output, exact, reference_fastas)
        print('[cohort-merge] outputs: ' + ', '.join(map(str, output_paths(output, mode))), flush=True)
        return output_paths(output, mode)
    plan = merge_plan(output, mode, paths, cutoff=cutoff, merge_distance=merge_distance,
                      size_similarity=size_similarity, sequence_similarity=sequence_similarity,
                      var_in_insert=var_in_insert, kmermatch=kmermatch,
                      ignore_full_locus_dup_insertions=ignore_full_locus_dup_insertions,
                      exact=exact, reference_fastas=reference_fastas, realignment=realignment,
                      shift=shift)
    plan['large_singleton_size'] = large_singleton_size
    stage_sv_scan(plan, processes)
    stage_sv_chrom(plan, sv_chroms(plan), processes)
    stage_sv_concat(plan, processes)
    stage_snp_prepare(plan, processes)
    for key in snp_chroms(plan):
        stage_snp_chrom(plan, key, processes)
    stage_snp_concat(plan)
    targets = stage_publish(plan)
    if not keep_merge_tmpdir:
        cleanup_plan(plan, targets)
    return targets


# Stages of run(), in order. tools/merge_grvcfs.py runs each as its own process
# (locally one after another, or as Slurm jobs) from the JSON plan. A stage
# that does not apply to the plan's mode does nothing.

def merge_plan(output, mode, paths, *, cutoff=20, merge_distance=500, size_similarity=.5,
               sequence_similarity=.7, var_in_insert=100, kmermatch=sv.DEFAULT_KMERMATCH,
               ignore_full_locus_dup_insertions=True, exact=None, reference_fastas=(),
               realignment=True, shift=True, partial_merge=False,
               large_singleton_size=LARGE_SINGLETON_SIZE,
               partial_merge_min_size=sv._PARTIAL_MERGE_MIN_SIZE, merge_recurrent=False):
    """Inputs, settings and work folder (OUTPUT/tmp/merge_only/IDENTITY) of a merge.
    partial_merge: no size cutoff, --exact moves judged on the shorter allele,
    an insertion representative of at least large_singleton_size whose
    largest other member is below size_similarity of it keeps its own row,
    and insertion similarity leaves trimmed edges out of its denominator but
    needs a score of min(partial_merge_min_size, half the shorter).
    merge_recurrent (--exact): insertion rows of at least
    partial_merge_min_size merge into longer nearby rows at the end of the
    top level (graphvcfmerge._exact_merge_recurrent)."""
    paths = [str(path) for path in paths]
    exact_query_paths, reference_fastas = (
        exact_inputs(output, exact, reference_fastas) if exact else (None, [])
    )
    stamps = [(str(Path(path).resolve()), Path(path).stat().st_size, Path(path).stat().st_mtime_ns) for path in paths]
    settings = dict(minsvsize=cutoff, merge_distance=merge_distance, size_similarity=size_similarity,
                    sequence_similarity=sequence_similarity, var_in_insert=var_in_insert,
                    emit_small=mode in ('all', 'svindel'))
    if exact and not realignment:
        # Only when off: default --exact merges keep their work folder.
        settings['realignment'] = False
    if exact and not (realignment and shift):
        # Only when off: before --no-shift, --no-realignment merges never shifted.
        settings['shift'] = bool(shift)
    if partial_merge:
        # Only when on: default merges keep their work folder.
        # The chromosome stage drops the size cutoff; size_similarity stays
        # for its singleton test.
        settings['partial_merge'] = True
        settings['large_singleton_size'] = large_singleton_size
        settings['partial_merge_min_size'] = partial_merge_min_size
    if exact and merge_recurrent:
        # Only when on: default merges keep their work folder.
        settings['merge_recurrent'] = True
        settings['partial_merge_min_size'] = partial_merge_min_size
    identity_settings = dict(
        settings,
        ignore_full_locus_dup_insertions=bool(
            ignore_full_locus_dup_insertions
        ),
    )
    if exact:
        identity_settings['exact'] = exact_input_stamps(exact_query_paths, reference_fastas)
    if mode != 'snp':
        # The SV stage scores sequences with this executable.
        identity_settings['kmermatch'] = file_stamp(shutil.which(str(kmermatch)) or kmermatch)
    identity = hashlib.sha256(json.dumps([stamps, identity_settings, mode == "all", "worker-snp-v3"]).encode()).hexdigest()[:20]
    root = Path(output)/'tmp'/'merge_only'/identity
    root.mkdir(parents=True, exist_ok=True)
    return dict(output=str(output), mode=mode, paths=paths, root=str(root), settings=settings,
                ignore_full_locus_dup_insertions=bool(ignore_full_locus_dup_insertions),
                exact_query_paths=exact_query_paths, reference_fastas=list(reference_fastas),
                kmermatch=str(kmermatch))


def _plan_folders(plan):
    root = Path(plan['root'])
    insertion_snps = str(root/'insertion_snps') if plan['mode'] == 'all' else None
    return root, root/'sv_shards', root/'snp_shards', insertion_snps


def stage_sv_scan(plan, processes):
    root, shards, snp_root, _insertion_snps = _plan_folders(plan)
    if plan['mode'] == 'snp' or (shards/'chroms.txt').is_file():
        return
    sv._fast_stage_scan(
        plan['paths'], str(shards), processes,
        snp_root if plan['mode'] == 'all' else None,
        ignore_full_locus_dup_insertions=(
            plan['ignore_full_locus_dup_insertions']
        ),
        exact_query_paths=plan['exact_query_paths'],
        reference_paths=plan['reference_fastas'],
    )


def sv_chroms(plan):
    """Chromosomes of the SV scan, in merge order."""
    if plan['mode'] == 'snp':
        return []
    with open(_plan_folders(plan)[1]/'manifest.pkl', 'rb') as handle:
        manifest = pickle.load(handle)
    return sorted(manifest['chrom_sections'])


def stage_sv_chrom(plan, chroms, processes):
    _root, shards, _snp_root, insertion_snps = _plan_folders(plan)
    if plan['mode'] == 'snp':
        return
    sv._fast_stage_chrom(str(shards), list(chroms), processes=processes,
                         svcutoff=None, winnowmap=None, meryl='meryl', kmermatch=plan['kmermatch'],
                         insertion_snps=insertion_snps, **plan['settings'])


def stage_sv_concat(plan, processes):
    root, shards, _snp_root, insertion_snps = _plan_folders(plan)
    if plan['mode'] == 'snp':
        return
    sv._fast_stage_concat(str(shards), str(root/'sv.vcf'), output_small=plan['settings']['emit_small'],
                          processes=processes, insertion_snps=insertion_snps)


def stage_snp_prepare(plan, processes):
    """The SNP shard manifest (after the SV stages in --all, which add insertion SNPs)."""
    _root, _shards, snp_root, insertion_snps = _plan_folders(plan)
    if plan['mode'] not in ('all', 'snp'):
        return None
    from graphvcfmerge_snp_compact import scan, prepare
    if plan['mode'] == 'all':
        return prepare(snp_root, snp_root/'raw.manifest.json', insertion_snps=insertion_snps)
    if (snp_root/'manifest.json').is_file():
        return json.loads((snp_root/'manifest.json').read_text())
    return scan(plan['paths'], snp_root, processes)


def snp_chroms(plan):
    """Keys of the prepared SNP chromosomes, in merge order."""
    if plan['mode'] not in ('all', 'snp'):
        return []
    return list(json.loads((_plan_folders(plan)[2]/'manifest.json').read_text())['chroms'])


def stage_snp_chrom(plan, key, processes):
    from graphvcfmerge_snp_compact import merge_chrom
    merge_chrom(_plan_folders(plan)[2], key, processes)


def stage_snp_concat(plan):
    root, _shards, snp_root, _insertion_snps = _plan_folders(plan)
    if plan['mode'] in ('all', 'snp'):
        snp.concat(snp_root, root/'snp.vcf')


def stage_publish(plan):
    root = Path(plan['root'])
    return publish(plan['output'], plan['mode'], sv_input=root/'sv.vcf', snp_input=root/'snp.vcf',
                   indel_input=str(root/'sv.vcf') + '.small.vcf', sample_vcfs=plan['paths'],
                   large_singleton_size=plan.get('large_singleton_size', LARGE_SINGLETON_SIZE))


def cleanup_plan(plan, targets):
    cleanup_merge_directories(plan['output'], [Path(plan['root'])],
                              protected=[*plan['paths'], *targets])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('run', 'publish'))
    add_modes(parser)
    parser.add_argument('-O', '--output', required=True)
    parser.add_argument('-I', '--vcf-list')
    parser.add_argument('-t', '--processes', type=int, default=1)
    parser.add_argument('--svcutoff', type=int, default=20)
    parser.add_argument('--merge-distance', type=int, default=500)
    parser.add_argument('--size-similarity', type=float, default=.5)
    parser.add_argument('--sequence-similarity', type=float, default=.7)
    parser.add_argument('--var-in-insert', type=int, default=100)
    parser.add_argument('--kmermatch', default=sv.DEFAULT_KMERMATCH)
    parser.add_argument('--reference-fasta', action='append', default=[],
                        help='--exact: indexed reference FASTA; repeat for the local reference templates')
    parser.add_argument('--sv-input')
    parser.add_argument('--snp-input')
    parser.add_argument('--indel-input')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--keep-merge-tmpdir', action='store_true',
                        help='retain merge intermediates after successful publication')
    locus_dup = parser.add_mutually_exclusive_group()
    locus_dup.add_argument(
        '--ignore-full-locus-dup-insertions',
        dest='ignore_full_locus_dup_insertions', action='store_true',
        default=True,
        help='exclude redundant full-locus duplication parent insertions (default)',
    )
    locus_dup.add_argument(
        '--keep-full-locus-dup-insertions',
        dest='ignore_full_locus_dup_insertions', action='store_false',
        help='retain full-locus duplication parent insertions',
    )
    parser.add_argument('--cleanup-tmpdir', action='append', default=[],
                        help='publish: remove this merge directory after all final VCFs are written')
    parser.add_argument('--large-singleton-size', type=int, default=LARGE_SINGLETON_SIZE, metavar='BP',
                        help='publish the insertions and deletions of at least BP that one haplotype carries (NSUP=1) '
                             'without a PA name (FORMAT/ALLELENAME ".": called between alignments) '
                             'or at an inferred position (PACLASS consecutivedup or anchorplaced), '
                             'and every row nested in them, '
                             'to cohort.unusesingleton.vcf instead of cohort.sv/indel/snp.vcf; '
                             f'0 keeps them (default {LARGE_SINGLETON_SIZE})')
    args = parser.parse_args(argv)
    if args.large_singleton_size < 0:
        parser.error('--large-singleton-size cannot be negative')
    mode = resolve_mode(args)
    if args.action == 'publish':
        publish(args.output, mode, sv_input=args.sv_input, snp_input=args.snp_input, indel_input=args.indel_input,
                cleanup_tmpdirs=() if args.keep_merge_tmpdir else args.cleanup_tmpdir,
                sample_vcfs=input_paths(args.output, args.vcf_list) if args.vcf_list else None,
                large_singleton_size=args.large_singleton_size)
    else:
        run(args.output, mode, listing=args.vcf_list, processes=args.processes, cutoff=args.svcutoff,
            merge_distance=args.merge_distance, size_similarity=args.size_similarity,
            sequence_similarity=args.sequence_similarity, var_in_insert=args.var_in_insert,
            kmermatch=args.kmermatch, dry_run=args.dry_run,
            keep_merge_tmpdir=args.keep_merge_tmpdir,
            ignore_full_locus_dup_insertions=(
                args.ignore_full_locus_dup_insertions
            ), exact=resolve_exact(args), reference_fastas=args.reference_fasta,
            realignment=resolve_realignment(args), shift=resolve_shift(args),
            large_singleton_size=args.large_singleton_size)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
