"""Fuzz for the --exact merger: several nearby events on one haplotype, so that
moves partly succeed or fail and other nearby events are still tried. Not a
pytest file (about 10 s per seed); run it by hand after changing the merger.

  python tests/fuzz_nearby_merge.py ROOT OUT SEED [NSAMPLES] [NLOCI] [merge options]

ROOT = folder holding scripts/ and tools/ (the code under test; "." for this
repository, or a copy of it to compare two versions on the same seeds).
Defaults: 12 samples, 8 loci. Merge options are passed to merge_grvcfs.py,
e.g. --merge-recurrent; give a thread count as --threads=4 (bare numbers are
read as NSAMPLES and NLOCI).

Loci are drawn from FUZZ_KINDS (default ins,ins,del,vntr,two,two):
  ins      one insertion row: shifted, partial, edited and unrelated alleles
  del      one deletion row with shifted starts and ends, insertions at its edges
  vntr     copies inserted and deleted at different places of a tandem repeat
  two      two insertion rows a few bases apart, some samples on both
  rec      rows A = X+Y+Z, B = X+Y, C = X ... a few bases apart (--merge-recurrent)
  nestrec  the same alleles inside one long shared insertion (nested rounds)
Every fifth sample is on the reverse strand; samples also carry small
deletions, insertions and SNPs next to the main event.

Steps: inputs (checked lossless) -> merge_grvcfs --exact -> check_merge_lossless
(lossless + unified per sample) -> convert_merged_grvcf split -> check_vcf_lossless.
Prints one summary line per seed; exit 0 always (the line carries the verdicts:
merge_bad = samples the merged VCFs do not rebuild, unified_bad = samples with
a line check failure, split_bad = samples the split grVCFs do not rebuild).

Many seeds at once, then the ones with a loss:
  seq 1 120 | xargs -P 8 -I{} python tests/fuzz_nearby_merge.py . OUT/s{} {} > OUT.summary
  FUZZ_KINDS=rec,rec,nestrec python tests/fuzz_nearby_merge.py . OUT/r1 1 14 6 --merge-recurrent
  grep -v "merge_bad=\[\]\sunified_bad=\[\]" OUT.summary
"""
import os
import random
import subprocess
import sys
from pathlib import Path

SV = ('GT:TYPE:SIZE:EXTENDGRAPHCIGAR:ASSEMBLYCONTIG:QUERYCOORD:TEMPLATEOFFSET:'
      'LIFTCATEGORY:ALLELENAME:LABEL_H')
SNPF = 'GT:TYPE:SIZE:BASE:ASSEMBLYCONTIG:QUERYCOORD:ALLELENAME:LABEL_H'
HEAD, TAIL = 'A' * 10, 'C' * 10


def revcomp(text):
    return text[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def fasta(path, name, sequence):
    path.write_text(f'>{name}\n{sequence}\n')
    Path(str(path) + '.fai').write_text(
        f'{name}\t{len(sequence)}\t{len(name) + 2}\t{len(sequence)}\t{len(sequence) + 1}\n')


def build(out, seed, nsamples, nloci):
    rng = random.Random(seed)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))  # noqa: E731

    def mutate(text, count):
        text = list(text)
        for at in rng.sample(range(len(text)), min(count, len(text))):
            text[at] = rng.choice([b for b in 'ACGT' if b != text[at]])
        return ''.join(text)

    spacing = 4000
    parts, loci = [], []
    for number in range(nloci):
        kind = rng.choice(os.environ.get('FUZZ_KINDS', 'ins,ins,del,vntr,two,two').split(','))
        block = seq(spacing)
        if kind == 'vntr':
            motif = seq(rng.randint(25, 45))
            copies = rng.randint(6, 10)
            block = block[:1500] + motif * copies + block[1500 + len(motif) * copies:]
            loci.append((kind, number * spacing + 1500, motif, copies))
        else:
            loci.append((kind, number * spacing + 1500))
        parts.append(block)
    ref = ''.join(parts)
    samples = [f's{index + 1:02d}' for index in range(nsamples)]
    edits = {sample: [] for sample in samples}     # (kind, start, end, bases)

    def companions(sample, low, high, taken):
        """Other events of the sample near [low, high]: small DEL/INS, SNPs."""
        for _ in range(rng.choice([0, 0, 1, 1, 2, 3])):
            what = rng.choice(['DEL', 'INS', 'SNP', 'SNP'])
            side = rng.choice([-1, 1])
            gap = rng.randint(3, 90)
            if what == 'DEL':
                size = rng.randint(22, 130)
                start = low - gap - size if side < 0 else high + gap
                item = ('DEL', start, start + size, '')
            elif what == 'INS':
                point = low - gap if side < 0 else high + gap
                item = ('INS', point, point, seq(rng.randint(22, 160)))
            else:
                point = low - gap if side < 0 else high + gap
                item = ('SNP', point, point + 1,
                        rng.choice([b for b in 'ACGT' if b != ref[point]]))
            if all(item[2] + 3 <= other[1] or other[2] + 3 <= item[1] for other in taken):
                taken.append(item)

    for locus in loci:
        kind, p = locus[0], locus[1]
        if kind in ('ins', 'two'):
            template = seq(rng.randint(300, 1400))
            second = seq(rng.randint(300, 1400))
            offset2 = rng.randint(8, 45)
            unrelated = seq(len(template) + rng.randint(-40, 40))
            for sample in samples:
                if rng.random() < 0.15:
                    continue
                taken = []
                choice = rng.choice(['exact', 'exact', 'shift', 'shift', 'prefix', 'suffix',
                                     'indel', 'snps', 'unrelated', 'plusflank'])
                d = rng.choice([0, 0, 1, 2, 5, 9, 17, 30, 44]) * rng.choice([-1, 1])
                if choice == 'exact':
                    item = ('INS', p, p, template)
                elif choice == 'shift':
                    item = ('INS', p + d, p + d, template)
                elif choice == 'prefix':
                    item = ('INS', p + d, p + d, template[:int(len(template) * rng.uniform(.45, .95))])
                elif choice == 'suffix':
                    item = ('INS', p + d, p + d, template[int(len(template) * rng.uniform(.05, .55)):])
                elif choice == 'indel':
                    at = rng.randint(30, len(template) - 120)
                    body = (template[:at] + template[at + rng.randint(20, 90):]
                            if rng.random() < .5 else template[:at] + seq(rng.randint(20, 70)) + template[at:])
                    item = ('INS', p + d, p + d, body)
                elif choice == 'snps':
                    item = ('INS', p + d, p + d, mutate(template, rng.randint(1, 4)))
                elif choice == 'plusflank':
                    # The template with reference flank bases folded in: realigns
                    # onto the row with edge edits.
                    k = rng.randint(3, 30)
                    item = ('INS', p + d, p + d, seq(k) + template + seq(rng.randint(0, 12)))
                else:
                    item = ('INS', p + d, p + d, unrelated)
                taken.append(item)
                if kind == 'two' and rng.random() < 0.7:
                    body = second if rng.random() < .6 else second[:int(len(second) * rng.uniform(.5, .95))]
                    q = p + offset2 + rng.choice([0, 0, 1, -2, 6])
                    if abs(q - item[1]) >= 3:
                        taken.append(('INS', q, q, body))
                    if rng.random() < .3 and taken[0] is item and len(taken) == 2:
                        taken.remove(item)          # only the second row's allele
                low = min(entry[1] for entry in taken)
                high = max(entry[2] for entry in taken)
                companions(sample, low, high, taken)
                edits[sample].extend(taken)
        elif kind in ('rec', 'nestrec'):
            # Rows for --merge-recurrent: A = X+Y+Z, B = X+Y, C = X (and a
            # suffix, an unrelated one) a few bases apart; samples carry one
            # or two of them, so a shorter row often cannot move onto the
            # longest row (its sample is already there) and must try the next.
            x, y, z = seq(rng.randint(330, 520)), seq(rng.randint(300, 500)), seq(rng.randint(300, 420))
            alleles = {'A': x + y + z, 'B': x + y, 'C': x, 'S': y + z, 'U': seq(rng.randint(320, 700))}
            where = {'A': 0, 'B': rng.randint(3, 20), 'C': rng.randint(22, 31),
                     'S': rng.randint(-20, -3), 'U': rng.randint(-31, -22)}
            parent = seq(6000)
            combos = [['A'], ['A']] + rng.sample(
                [['B'], ['C'], ['C'], ['S'], ['U'], ['A', 'C'], ['A', 'B'], ['B', 'C'], ['A', 'S'],
                 ['S', 'C'], ['A', 'B', 'C'], ['U', 'B']], rng.randint(2, 5))
            big = seq(1300)
            for index, sample in enumerate(samples):
                if kind == 'nestrec' and index == 0:
                    edits[sample].append(('INS', p, p, parent[:1000] + big + parent[1000:]))
                    continue
                if rng.random() < 0.1:
                    continue
                names = rng.choice(combos)
                taken = []
                for name in names:
                    body = alleles[name]
                    how = rng.choice(['same', 'same', 'same', 'snps', 'shift', 'trim'])
                    at = where[name]
                    if how == 'snps':
                        body = mutate(body, rng.randint(1, 3))
                    elif how == 'shift':
                        at += rng.choice([-2, -1, 1, 2])
                    elif how == 'trim':
                        body = body[:len(body) - rng.randint(5, 40)]
                    if all(abs(at - other[0]) >= 3 for other in taken):
                        taken.append((at, body))
                if kind == 'rec':
                    items = [('INS', p + at, p + at, body) for at, body in taken]
                    companions(sample, min(i[1] for i in items), max(i[2] for i in items), items)
                    edits[sample].extend(items)
                else:
                    allele, cursor_ = [], 0
                    for at, body in sorted(taken):
                        allele += [parent[cursor_:4000 + at], body]
                        cursor_ = 4000 + at
                    allele.append(parent[cursor_:])
                    edits[sample].append(('INS', p, p, ''.join(allele)))
        elif kind == 'del':
            size = rng.randint(200, 1500)
            for sample in samples:
                if rng.random() < 0.15:
                    continue
                choice = rng.choice(['exact', 'exact', 'start', 'end', 'both', 'inside'])
                d = rng.choice([1, 2, 5, 9, 17, 30, 60]) * rng.choice([-1, 1])
                e = rng.choice([1, 2, 5, 9, 17, 30, 60]) * rng.choice([-1, 1])
                start, end = p, p + size
                if choice in ('start', 'both'):
                    start += d
                if choice in ('end', 'both'):
                    end += e
                if choice == 'inside':
                    start, end = p + abs(d), p + size - abs(e)
                taken = [('DEL', start, end, '')]
                if rng.random() < .35:
                    # An insertion of the sample close to one deletion edge.
                    point = rng.choice([start - rng.randint(3, 40), end + rng.randint(3, 40)])
                    taken.append(('INS', point, point, seq(rng.randint(25, 300))))
                companions(sample, min(t[1] for t in taken), max(t[2] for t in taken), taken)
                edits[sample].extend(taken)
        else:
            motif, copies = locus[2], locus[3]
            for sample in samples:
                if rng.random() < 0.15:
                    continue
                unit = rng.randint(0, copies)
                phase = rng.choice([0, 0, 0, rng.randint(1, len(motif) - 1)])
                at = min(p + unit * len(motif) + phase, p + copies * len(motif))
                taken = []
                if rng.random() < .65:
                    count = rng.randint(2, 7)
                    body = (motif * (count + 1))[phase:phase + count * len(motif)]
                    if rng.random() < .3:
                        body = mutate(body, rng.randint(1, 3))
                    taken.append(('INS', at, at, body))
                else:
                    count = rng.randint(2, max(2, copies - 2))
                    start = min(at, p + (copies - count) * len(motif))
                    taken.append(('DEL', start, start + count * len(motif), ''))
                if rng.random() < .4:
                    point = p + rng.randint(0, copies * len(motif) - 1)
                    item = ('SNP', point, point + 1, rng.choice([b for b in 'ACGT' if b != ref[point]]))
                    if all(item[2] + 3 <= o[1] or o[2] + 3 <= item[1] for o in taken):
                        taken.append(item)
                companions(sample, min(t[1] for t in taken), max(t[2] for t in taken), taken)
                edits[sample].extend(taken)

    fasta(out / 'c.fa', 'c', ref)
    for number, sample in enumerate(samples):
        reverse = number % 5 == 4
        items = sorted(edits[sample], key=lambda item: (item[1], item[2]))
        hap, cursor, placed = [], 0, []
        length = 0
        for kind, start, end, bases in items:
            hap.append(ref[cursor:start])
            length += start - cursor
            placed.append((kind, start, end, bases, length))
            hap.append(bases)
            length += len(bases)
            cursor = end
        hap.append(ref[cursor:])
        hap = ''.join(hap)
        n, q0, contig = len(hap), len(HEAD), 'q' + sample
        rows = []
        for kind, start, end, bases, at in placed:
            if kind == 'SNP':
                point = f'{q0 + n - at}-' if reverse else f'{q0 + at}+'
                rows.append(f'c\t{start + 1}\tSNP_c_{start + 1}_{bases}\t{ref[start]}\t{bases}\t.\tPASS\t'
                            f'NSUP=1\t{SNPF}\t1:SNP:1:{bases}:{contig}:{point}:.:.\n')
            elif kind == 'DEL':
                size = end - start
                point = f'{q0 + n - at}-' if reverse else f'{q0 + at}+'
                rows.append(f'c\t{start}\tDEL_c_{start}_{sample}\t{ref[start - 1]}\t<DEL>\t.\tPASS\t'
                            f'SVTYPE=DEL;END={end};SVLEN=-{size};SEQ=.;EXTENDGRAPHCIGAR=>{size}D\t{SV}\t'
                            f'1:DEL:{size}:>{size}D:{contig}:{point}:0:.:.:.\n')
            else:
                size = len(bases)
                coord = (f'{q0 + n - at - size}-{q0 + n - at}-' if reverse
                         else f'{q0 + at}-{q0 + at + size}+')
                rows.append(f'c\t{start}\tINS_c_{start}_{sample}\t{ref[start - 1]}\t<INS>\t.\tPASS\t'
                            f'SVTYPE=INS;END={start};SVLEN={size};MAXSIZE={size};SEQ={bases};'
                            f'EXTENDGRAPHCIGAR=>{size}I\t{SV}\t'
                            f'1:INS:{size}:>{size}I:{contig}:{coord}:0:.:.:.\n')
        fasta(out / f'{sample}.fa', contig, HEAD + (revcomp(hap) if reverse else hap) + TAIL)
        strand_q, strand_r = ('-', '+') if reverse else ('+', '+')
        (out / f'{sample}.vcf').write_text(
            f'##fileformat=VCFv4.2\n##contig=<ID=c,length={len(ref)}>\n'
            f'##referenceCoverage=<Sample="{sample}",Chrom="c",Start=0,End={len(ref)}>\n'
            '##pseudoLinearMappingCoordinateSystem=0-based-half-open\n'
            f'##pseudoLinearMapping=<ID="0",Sample="{sample}",Query="{contig}:0-{q0}+",'
            'Reference=".",Category="UNMAPPED",Path="pri">\n'
            f'##pseudoLinearMapping=<ID="1",Sample="{sample}",Query="{contig}:{q0}-{q0 + n}{strand_q}",'
            f'Reference="c:0-{len(ref)}{strand_r}",Category="PRIMARY",Path="pri">\n'
            f'##pseudoLinearMapping=<ID="2",Sample="{sample}",'
            f'Query="{contig}:{q0 + n}-{q0 + n + len(TAIL)}+",'
            'Reference=".",Category="UNMAPPED",Path="pri">\n'
            f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n' + ''.join(rows))
    (out / 'queries.txt').write_text(''.join(
        f'{sample}\t{out / (sample + ".fa")}\n' for sample in samples))
    return samples


def main():
    root, out, seed = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
    rest = sys.argv[4:]
    numbers = [int(value) for value in rest if value.isdigit()]
    extra = [value for value in rest if not value.isdigit()]
    nsamples, nloci = (numbers + [12, 8][len(numbers):])[:2]
    inputs = out / 'inputs'
    inputs.mkdir(parents=True, exist_ok=True)
    samples = build(inputs, seed, nsamples, nloci)
    tools = root / 'tools'

    def run(*command, log=None):
        result = subprocess.run([sys.executable, *map(str, command)], capture_output=True, text=True)
        if log:
            (out / log).write_text(result.stdout + '\n=====STDERR\n' + result.stderr)
        return result

    def sample_ok(vcf, tag):
        report = run(tools / 'check_vcf_lossless.py', '-v', vcf, '-r', inputs / 'c.fa',
                     '-q', inputs / f'{vcf.stem}.fa', '-o', out / f'{vcf.stem}.{tag}.report')
        return 'lossless\tyes' in report.stdout

    bad_inputs = [s for s in samples if not sample_ok(inputs / f'{s}.vcf', 'input')]
    merged_dir = out / 'merged'
    result = run(tools / 'merge_grvcfs.py', '-i', *sorted(inputs.glob('s*.vcf')), '-O', merged_dir,
                 '--exact', inputs / 'queries.txt', '--reference-fasta', inputs / 'c.fa',
                 '-t', '2', *extra, log='merge.log')
    if result.returncode:
        print(f'seed={seed}\tMERGE_FAILED\t{result.stderr.strip().splitlines()[-1][:200]}')
        return
    merged = [merged_dir / f'cohort.{kind}.vcf' for kind in ('sv', 'indel', 'snp')]
    rows = sum(1 for vcf in merged[:2] for line in vcf.read_text().splitlines()
               if line and not line.startswith('#'))
    check = run(tools / 'check_merge_lossless.py', '-v', *merged, '-s',
                *sorted(inputs.glob('s*.vcf')), '-r', inputs / 'c.fa', '-q', inputs / 'queries.txt',
                '-o', out / 'check', log='check.log')
    bad_merge, bad_unified = ['CHECK_FAILED'], []
    if list((out / 'check').glob('*summary*')):
        summary = next((out / 'check').glob('*summary*')).read_text().splitlines()
        header = summary[0].split('\t')
        verdicts = [dict(zip(header, line.split('\t'))) for line in summary[1:]]
        bad_merge = [v.get('sample', '?') for v in verdicts if v['lossless'] != 'yes']
        bad_unified = [v.get('sample', '?') for v in verdicts if v['unified'] != 'yes']
        if len(verdicts) != len(samples):
            bad_merge.append(f'verdicts={len(verdicts)}')
    split = run(tools / 'convert_merged_grvcf.py', 'split', '-v', *merged, '-r', inputs / 'c.fa',
                '-o', out / 'split', log='split.log')
    bad_split = (['SPLIT_FAILED'] if split.returncode else
                 [vcf.stem for vcf in sorted((out / 'split').glob('s*.vcf'))
                  if not sample_ok(vcf, 'split')])
    print(f'seed={seed}\trows={rows}\tinputs_bad={bad_inputs}\tmerge_bad={bad_merge}\t'
          f'unified_bad={bad_unified}\tsplit_bad={bad_split}')


if __name__ == '__main__':
    main()
