"""End-to-end exact VCF emission, per-line alleles and whole-haplotype checks.

D1 uses reconstructed local sequences with reference coordinates rebased by
the fixture offset. No original assembly or full cohort is assumed here.
"""
from pathlib import Path
import csv
import json
import random
import re
import sys

import pytest

from test_merge_tools import HEAD, SV, SNPF, TOOLS, fasta, run, write_sample

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))


def write_case(directory, sample, reference, edits, reverse=False):
    """Independent edit application and query coordinates for a local FASTA."""
    reference = reference.upper()
    edits = [(a,b,alt.upper(),kind) for a,b,alt,kind in edits]
    cursor = 0
    parts, events = [], []
    query_cursor = 0
    for start, end, alt, kind in sorted(edits, key=lambda e: (e[0], e[1])):
        assert cursor <= start <= end <= len(reference)
        unchanged = reference[cursor:start]
        parts.extend([unchanged, alt])
        query_cursor += len(unchanged)
        events.append((start, end, alt, kind, query_cursor, query_cursor+len(alt)))
        query_cursor += len(alt)
        cursor = end
    parts.append(reference[cursor:])
    hap = ''.join(parts)
    rows, snps = [], []
    for number, (start, end, alt, kind, q0, q1) in enumerate(events):
        if reverse:
            q0, q1 = len(hap)-q1, len(hap)-q0
        q0, q1 = len(HEAD)+q0, len(HEAD)+q1
        strand = '-' if reverse else '+'
        if kind == 'SNP':
            point = q1 if reverse else q0
            snps.append(f'c\t{start+1}\tS_{sample}_{number}\t{reference[start]}\t{alt}\t.\tPASS\t'
                        f'NSUP=1\t{SNPF}\t1:SNP:1:{alt}:q{sample}:{point}{strand}:.:.\n')
            continue
        deleted, inserted = end-start, len(alt)
        typ = 'SUB' if deleted and inserted else 'DEL' if deleted else 'INS'
        size = max(deleted, inserted)
        cigar = (f'{deleted}D' if deleted else '')+(f'{inserted}I' if inserted else '')
        coord = f'{q0}-{q1}{strand}' if inserted else f'{q0}{strand}'
        rows.append(f'c\t{start}\t{typ}_{sample}_{number}\t{reference[start-1]}\t<{typ}>\t.\tPASS\t'
                    f'SVTYPE={typ};END={end};SVLEN={inserted-deleted};MAXSIZE={size};SEQ={alt or "."};'
                    f'EXTENDGRAPHCIGAR=>{cigar}\t{SV}\t'
                    f'1:{typ}:{size}:>{cigar}:q{sample}:{coord}:0:.:.:.\n')
    write_sample(directory, sample, reference, hap, rows+snps, reverse)
    if reverse:
        path = directory/f'{sample}.vcf'
        path.write_text(path.read_text().replace(
            f'Query="q{sample}:{len(HEAD)}-{len(HEAD)+len(hap)}+",Reference="c:0-{len(reference)}-"',
            f'Query="q{sample}:{len(HEAD)}-{len(HEAD)+len(hap)}-",Reference="c:0-{len(reference)}+"'))
    return hap


def check_emitted(inputs, out, processes=1):
    samples = sorted(inputs.glob('*.vcf'))
    for path in samples:
        checked = run(TOOLS/'check_vcf_lossless.py','-v',path,'-r',inputs/'c.fa',
                      '-q',inputs/f'{path.stem}.fa','-o',out/f'{path.stem}.input_check.tsv')
        assert 'lossless\tyes' in checked.stdout
    (inputs/'queries.txt').write_text(''.join(f'{p.stem}\t{p}\n' for p in sorted(inputs.glob('*.fa')) if p.stem!='c'))
    result = run(TOOLS/'merge_grvcfs.py','-i',*samples,'-O',out/'merged',
                 '--exact',inputs/'queries.txt','--reference-fasta',inputs/'c.fa','-t',processes)
    (out/'merge.log').write_text(result.stdout+result.stderr)
    vcfs = [out/'merged'/f'cohort.{kind}.vcf' for kind in ['sv','indel','snp','unusesingleton']]
    result = run(TOOLS/'check_merge_lossless.py','-v',*vcfs,'-s',*samples,
                 '-r',inputs/'c.fa','-q',inputs/'queries.txt','-o',out/'check')
    (out/'check.log').write_text(result.stdout+result.stderr)
    with (out/'check/summary.tsv').open() as handle:
        summaries = list(csv.DictReader(handle,delimiter='\t'))
    assert all(r['lossless']=='yes' and r['unified']=='yes' for r in summaries)
    assert len((out/'check/line_check.tsv').read_text().splitlines())==1
    # Re-read emitted DEL metadata independently of the row-based allele
    # checker, which otherwise ignores a stale per-sample SIZE/CIGAR.
    import graphvcfmerge as merger
    import graphreftovcf as core
    readers={name:core.IndexedFastaReader(str(inputs/f'{name}.fa')) for name in [p.stem for p in samples]}
    metadata_counts=dict(deletion_carriers_checked=0,snp_carriers_checked=0)
    for path in vcfs:
        names=[]
        for line in path.read_text().splitlines():
            if line.startswith('#CHROM'): names=line.split('\t')[9:]
            elif not line.startswith('#') and 'SVTYPE=DEL;' in line:
                row=line.split('\t')
                info=dict(x.split('=',1) for x in row[7].split(';') if '=' in x)
                observations,_=merger._observations_from_row(line,list(range(len(names))),names,0)
                for o in observations:
                    metadata_counts['deletion_carriers_checked']+=1
                    assert o.pos==int(row[1])
                    assert o.size==abs(int(info['SVLEN']))
                    # Nested paths use 1-based inclusive coordinates;
                    # their CIGAR can address the parent template.
                    assert o.end==o.pos+o.size-(row[0]!='c')
                    if row[0]=='c':
                        assert o.cigar==f'>{o.size}D'
            elif not line.startswith('#'):
                row=line.split('\t')
                if len(row[4])!=1 or 'BASE' not in row[8].split(':'):
                    continue
                keys=row[8].split(':')
                for name,field in zip(names,row[9:]):
                    if not field.startswith('1:'):
                        continue
                    values=dict(zip(keys,field.split(':')))
                    for base,contig,coord in zip(values['BASE'].split(','),values['ASSEMBLYCONTIG'].split(','),values['QUERYCOORD'].split(',')):
                        match=re.fullmatch(r'(\d+)([+-])',coord)
                        assert match,coord
                        point=int(match[1])-(match[2]=='-')
                        expected=readers[name].fetch(merger.vcf_unescape(contig),point,point+1,'+')
                        alternate=row[4] if match[2]=='+' else core.revcomp(row[4])
                        assert base.upper()==row[4].upper()
                        assert alternate.upper()==expected.upper()
                        metadata_counts['snp_carriers_checked']+=1
    (out/'check/per_line_metadata.json').write_text(json.dumps(metadata_counts,indent=2)+'\n')
    return vcfs, summaries


def make_d1_inputs(inputs,anchor_control=False):
    window = Path(__file__).parent / 'data' / 'd1_exact_window.json'
    if not window.is_file():
        pytest.skip('local fixture data/d1_exact_window.json is not distributed')
    fixture = json.loads(window.read_text())
    pad = 'ACGT'*25
    reference = (pad+fixture['reference']+pad).upper()
    origin = fixture['reference_start']-len(pad)
    fasta(inputs/'c.fa','c',reference)
    for case in fixture['samples']:
        lookup = {tuple(ref):o for ref,o in case['observations']}
        own = [lookup[tuple(r[0])] for r in case['item'][4]]
        edits = [(o['pos']-origin,(o['pos']+o['size'] if o['svtype']=='DEL' else o['pos'])-origin,
                  o['sequence'],o['svtype']) for o in own]
        edits.extend((s['pos']-origin,s['end']-origin,s['sequence'],'SNP') for s in case['snps'])
        write_case(inputs,case['sample'],reference,edits,own[0]['qry_strand']=='-')
    write_case(inputs,'HG00099_h1',reference,[(42605124-origin,42617269-origin,'','DEL')])
    if anchor_control:
        # Outside the five target haplotypes, a synthetic carrier defines
        # the shared 1-bp row, as in the full-cohort replay. Without this,
        # GW00019 itself is protected and correctly remains separate.
        write_case(inputs,'A_anchor_control',reference,[(42616074-origin,42616075-origin,'','DEL')])
    (inputs/'coordinate_map.json').write_text(json.dumps(dict(local_chrom='c',original_chrom='NC_060946.1',
        reference_offset=origin,rule='original POS/END = local POS/END + reference_offset; query coordinates local to reconstructed FASTAs'),indent=2)+'\n')
    return origin


@pytest.mark.parametrize('processes',[1,2])
@pytest.mark.parametrize('anchor_control',[False,True])
def test_d1_emitted_vcf_has_exact_per_line_alleles(tmp_path,processes,anchor_control):
    inputs=tmp_path/'inputs';inputs.mkdir()
    origin=make_d1_inputs(inputs,anchor_control)
    vcfs,summaries=check_emitted(inputs,tmp_path,processes)
    rows=[line.split('\t') for line in vcfs[0].read_text().splitlines() if not line.startswith('#')]
    d1=[r for r in rows if r[0]=='c' and int(r[1])==42605124-origin and 'SVTYPE=DEL;' in r[7]]
    assert len(d1)==1
    assert f'NSUP={5 if anchor_control else 4};' in d1[0][7]
    assert sum(s.startswith('1:') for s in d1[0][9:])==(5 if anchor_control else 4)


@pytest.mark.parametrize('kind',['INS','DEL'])
@pytest.mark.parametrize('reverse',[False,True])
def test_conflicting_edit_survives_emission(tmp_path,kind,reverse):
    inputs=tmp_path/'inputs';inputs.mkdir()
    rng=random.Random(41)
    seq=lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    reference=seq(600);insertion=seq(80)
    if kind=='DEL':
        rep=[(200,400,'','DEL')]
        member=[(190,391,'','DEL'),(395,396,'','DEL')]
    else:
        rep=[(200,200,insertion,'INS')]
        member=[(200,200,'G','INS'),(210,210,insertion[:-1],'INS')]
    fasta(inputs/'c.fa','c',reference)
    write_case(inputs,'s1',reference,rep)
    write_case(inputs,'s2',reference,member,reverse)
    vcfs,summaries=check_emitted(inputs,tmp_path)
    rows=[line.split('\t') for line in vcfs[0].read_text().splitlines() if not line.startswith('#')]
    assert any(r[0]=='c' and int(r[1])==200 and 'NSUP=2;' in r[7] for r in rows)
