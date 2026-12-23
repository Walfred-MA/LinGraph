"""Single-reference block handoff, checkpoint safety, and graph-only dispatch."""
import contextlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import blockindex
import LinGraph
import minsetref
import self_clean_reference
import map_assemblies_to_block_reference as mapper
from minsetref_core import IndexedFasta
from static_blocks import write_static_paths, validate_static_paths


def faidx(path):
    # Generate the same five-column geometry using the project's FASTA reader.
    with IndexedFasta(str(path)) as reader:
        Path(str(path) + '.fai').write_text(''.join(
            '\t'.join(map(str, (name, *values))) + '\n'
            for name, values in reader.index.items()))


class ReferenceFixture(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.reference = self.root / 'reference.fa'
        self.reference.write_text('>chr1\n' + 'ACGT' * 1000 + '\n')
        faidx(self.reference)
        self.output = self.root / 'blocks'
        self.args = ['-i', str(self.reference), '-s', 'Species_h1', '-o', str(self.output), '-t', '4']


class BlockIndexTests(ReferenceFixture):
    def test_rejects_stale_fasta_index_before_starting(self):
        self.reference.write_text('>different\n' + 'ACGT' * 1000 + '\n')
        with self.assertRaisesRegex(ValueError, 'mismatch'):
            blockindex.main([*self.args, '--dry-run'])
        self.assertFalse(self.output.exists())

    def test_mapper_keeps_existing_default_and_accepts_cpu_budget(self):
        options = ['-q', 'query.fa', '-t', 'target.fa', '-o', 'aligned.bed']
        self.assertEqual(mapper.parse_args(options).threads, mapper.DEFAULT_THREADS)
        self.assertEqual(mapper.parse_args([*options, '--threads', '4']).threads, 4)

    def test_dry_run_writes_nothing_and_maps_original_reference(self):
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            self.assertEqual(blockindex.main([*self.args, '--dry-run']), 0)
        self.assertFalse(self.output.exists())
        plan = stream.getvalue()
        mapping = next(line for line in plan.splitlines() if 'map-reference:' in line)
        self.assertIn(f'-q {self.reference}', mapping)
        self.assertIn('--only-kmer', plan)
        self.assertIn('--minimum-block-size 20000', plan)

    def test_pipeline_retains_unlifted_source_and_resumes(self):
        # A third, fully masked source block must not leak into the exported
        # BED or target index after the local-block retention filter.
        self.reference.write_text('>chr1\n' + 'ACGT' * 350 + 'acgt' * 250 + 'ACGT' * 400 + '\n')
        real_run = subprocess.run
        commands = []

        def execute(command, **kwargs):
            command = list(map(str, command))
            commands.append(command)
            executable = Path(command[0]).name
            script = Path(command[1]).name if len(command) > 1 else ''
            def value(flag):
                return Path(command[command.index(flag) + 1])
            if script == 'self_clean_reference.py':
                folder = value('-o')
                folder.mkdir(parents=True, exist_ok=True)
                # Two representatives, only the first receives a mapper hit.
                (folder / 'main_chroms.fa').write_text(
                    '>Species_h1_chr1_100_1300 Species_h1:chr1:100-1300\n' + 'ACGT' * 300 + '\n'
                    '>Species_h1_chr1_2500_3700 Species_h1:chr1:2500-3700\n' + 'ACGT' * 300 + '\n'
                    '>Species_h1_chr1_1400_2400 Species_h1:chr1:1400-2400\n' + 'acgt' * 250 + '\n')
            elif executable == 'samtools':
                faidx(Path(command[2]))
            elif executable == 'kmerindex':
                value('-o').write_bytes(b'index')
            elif executable == 'kmerblocking':
                value('-o').write_text('Species_h1_chr1_100_1300\t0\t1200\nSpecies_h1_chr1_2500_3700\t0\t1200\nSpecies_h1_chr1_1400_2400\t0\t1000\n')
            elif script == 'map_assemblies_to_block_reference.py':
                self.assertEqual(value('-q'), self.reference)
                value('-o').write_text('chr1\t100\t1300\tg1_Species_h1_chr1_100_1300\t1000\t+\tSpecies_h1\t0\t1200\t1200\t1200\t600\t100\t1\t1\t1\n')
            elif executable == 'kmerpartitionmerger':
                self.assertIn('--only-kmer', command)
                value('-o').write_text('chr1\t100\t1300\tmerged_g1g2\n')
                Path(str(value('-o')) + '.groups.tsv').write_text(
                    'partition\tmerged_partition\n'
                    'g1_Species_h1_chr1_100_1300\tmerged_g1g2\n'
                    'g2_Species_h1_chr1_2500_3700\tmerged_g1g2\n'
                    'g3_Species_h1_chr1_1400_2400\tg3_Species_h1_chr1_1400_2400\n')
            elif executable == 'kmer_searcher':
                Path(str(value('-T')) + '.bin').write_bytes(b'cache')
                Path(str(value('-T')) + '.bin.fasta_target_unique_v2').write_text('fasta_target_unique_v2\n')
            else:
                # Exercise the actual extractor, mapping filter and local-block
                # builder; only native/alignment boundaries use fixtures.
                return real_run(command, **kwargs)
            return subprocess.CompletedProcess(command, 0)

        with patch.object(blockindex.shutil, 'which', return_value='/tool'), \
                patch.object(blockindex.subprocess, 'run', side_effect=execute), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(blockindex.main(self.args), 0)
            self.assertEqual((self.output / 'blocks.bed').read_text(),
                             'chr1\t100\t1300\tmergedg1g2\nchr1\t2500\t3700\tmergedg1g2\n')
            self.assertEqual(json.loads((self.output / 'blocks.stats.json').read_text())['uncovered_bases'], 1600)
            self.assertEqual(len((self.output / 'partition_targets.list').read_text().splitlines()), 1)
            count = len(commands)
            self.assertEqual(blockindex.main([*self.args, '--resume']), 0)
            self.assertEqual(len(commands), count)
            # A missing cache is rebuilt, without redoing cleaning or mapping.
            (self.output / 'partition_targets.list.bin').unlink()
            blockindex.main(self.args)
            self.assertEqual(len(commands), count + 1)
            self.assertEqual(Path(commands[-1][0]).name, 'kmer_searcher')
            # Missing template invalidates materialization/export/index.
            target = Path((self.output / 'partition_targets.list').read_text().strip())
            target.unlink()
            blockindex.main(self.args)
            self.assertTrue(target.is_file())
            self.assertEqual(sum(Path(c[1]).name == 'self_clean_reference.py' for c in commands), 1)

        # The emitted reference BED can enter the existing grouped extraction
        # and static-manifest path with both source copies preserved.
        graphdir = self.root / 'graph' / 'mergedg1g2'
        graphdir.mkdir(parents=True)
        graphfa = graphdir / 'mergedg1g2.fasta'
        real_run([sys.executable, str(SCRIPTS / 'extract_named_blocks.py'), '-f', str(self.reference),
                  '-b', str(self.output / 'blocks.bed'), '-o', str(graphfa), '--sample', 'Species_h1'], check=True)
        manifest = write_static_paths(graphfa, self.root / 'adjusted')
        validate_static_paths(graphfa, manifest)
        self.assertEqual(sum(line.startswith('>') for line in graphfa.read_text().splitlines()), 2)
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            blockindex.main([*self.args, '--block-size', '10000'])

    def test_failed_stage_never_commits_and_changed_input_invalidates(self):
        stages = blockindex.Stages(self.output)
        artifact = self.root / 'result'
        calls = []
        def write():
            calls.append(True)
            artifact.write_text('complete')
        with contextlib.redirect_stdout(io.StringIO()):
            stages.run('test', ['test'], [self.reference], [artifact], write)
            stages.run('test', ['test'], [self.reference], [artifact], write)
            self.assertEqual(len(calls), 1)
            self.reference.write_text(self.reference.read_text() + '\n')
            stages.run('test', ['test'], [self.reference], [artifact], write)
            self.assertEqual(len(calls), 2)
            with self.assertRaises(RuntimeError):
                stages.run('test', ['changed'], [self.reference], [artifact],
                           lambda: (_ for _ in ()).throw(RuntimeError('failed')))
        self.assertFalse((self.output / 'checkpoints' / 'test.json').exists())

    def test_self_clean_wrapper_reuses_first_genome_algorithm(self):
        with patch.object(minsetref, 'check_dependencies'), \
                patch.object(minsetref, 'make_self_align_fn', return_value=lambda pieces, cycle: []):
            self_clean_reference.main(['-i', str(self.reference), '-s', 'Species_h1',
                                       '-o', str(self.output), '-t', '4', '--resume'])
        content = (self.output / 'main_chroms.fa').read_text()
        self.assertIn('Species_h1:chr1:0-4000', content)
        self.assertNotIn('novel_loci', '\n'.join(str(p) for p in self.output.iterdir()))


class GraphConstructionTests(ReferenceFixture):
    def setUp(self):
        super().setUp()
        self.listing = self.root / 'query_paths.txt'
        self.listing.write_text(f'Species_h1\t{self.reference}\n')
        self.bed = self.root / 'blocks.bed'
        self.bed.write_text('chr1\t0\t4000\tg1\n')
        self.graph = self.root / 'graph'
        self.base = ['graph', '-I', str(self.listing), '-r', 'Species_h1', '-G', str(self.graph),
                     '-b', str(self.bed), '--bed-grouped', '-t', '4']

    def test_construct_only_dry_run_preserves_native_names_and_omits_calling(self):
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            self.assertEqual(LinGraph.main([*self.base, '--construct-only', '--static-block', '--dry-run']), 0)
        plan = stream.getvalue()
        self.assertIn('--static-block', plan)
        self.assertNotIn('call-cohort:', plan)
        self.assertNotIn('Merged VCF:', plan)
        self.assertFalse(self.graph.exists())
        self.assertTrue(self.reference.read_text().startswith('>chr1\n'))

    def test_real_dispatch_stops_after_build_and_keeps_summary(self):
        self.graph.mkdir()
        (self.graph / 'Graphs.list').write_text('/graph/g1/g1.fasta\n')
        with patch.object(LinGraph, 'graph_complete', return_value=True), \
                patch.object(LinGraph.Runner, 'script') as run, \
                contextlib.redirect_stdout(io.StringIO()):
            LinGraph.main([*self.base, '--construct-only', '--static-block'])
        self.assertEqual([call.args[0] for call in run.call_args_list], ['build-graph'])
        self.assertEqual((self.graph / 'summary' / 'Graphs.list').read_text(), '/graph/g1/g1.fasta\n')
        self.assertFalse((self.graph / 'samples').exists())

    def test_default_graph_still_calls_and_requires_separate_output(self):
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            LinGraph.main([*self.base, '--dry-run'])
        # Prepared cohort input keeps the legacy graph+call behavior.
        self.reference.write_text('>Species#1#chr1\nACGTacgt\n')
        Path(str(self.reference) + '.fai').unlink()
        faidx(self.reference)
        self.bed.write_text('Species#1#chr1\t0\t8\tg1\n')
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            LinGraph.main([*self.base, '-O', str(self.root / 'calls'), '--dry-run'])
        self.assertIn('call-cohort:', stream.getvalue())
        self.assertIn('Merged VCF:', stream.getvalue())
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            LinGraph.main([*self.base, '-O', str(self.graph), '--dry-run'])

    def test_conflicting_stages_and_call_settings_are_rejected(self):
        for extra in (['--make-graph'], ['--merge-only'], ['--gfa-only'], ['--recall-only'], ['--samples', 'Species_h1']):
            with self.subTest(extra=extra), self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                LinGraph.main([*self.base, '--construct-only', *extra])

    def test_normal_validation_still_requires_prepared_names(self):
        with self.assertRaises(LinGraph.NeedsPreparation):
            LinGraph.check_prepared('Species_h1', self.reference)


if __name__ == '__main__':
    unittest.main()
