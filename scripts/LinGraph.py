#!/usr/bin/env python3
"""LinGraph: a small, resumable interface to graph building and assembly calling."""
from __future__ import annotations

import argparse
from contextlib import nullcontext
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

import run_sample_pipeline as sample_pipeline
import cohort_vcf_merge as cohort_merge
import lingraph_options as cli_options
from graph_list_cache import graph_list_path, template_list_path
import snakemake_workdir
import garbage

ROOT = Path(__file__).resolve().parent
SAMPLE = re.compile(r"^[A-Za-z0-9.-]+_h[1-9][0-9]*$")


def say(message):
    print(f"[LinGraph] {message}", flush=True)


def absolute(value, base=None):
    path = Path(value).expanduser()
    return ((base or Path.cwd()) / path).resolve() if not path.is_absolute() else path.resolve()


def parser(show_advanced=False):
    p = argparse.ArgumentParser(
        description=(
            "LinGraph — independent per-haplotype VCF calling or cohort "
            "pangenome graph construction."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Run modes:
  individual   Call each sample/haplotype independently; write individual VCFs
             against an existing graph cache. A reference cache can be reused.
  blockindex   Automatically create grouped blocks and an index for one reference.
  horalign   Align one query to one reference across a tandem repeat (HOR) array;
             write one graph CIGAR.
  graph      Build/resume a pangenome graph from a cohort run; variants are
             called across the assemblies as part of graph construction.

Common run options (place after graph or individual):
  -G/--graph DIR          Graph save/resume directory; existing graph for individual
  -O/--output DIR         Calling output directory
  -I/--input-list FILE    Assembly list: NAME FASTA per row
  -r/--reference NAME     Reference assembly name or FASTA
  -t/--threads INT        CPU budget (default: up to 16)
  --all / --svonly / --svindel / --snp
                         VCF output selection, primarily for individual calls
  --exact                Cohort merge using indexed assemblies (graph default)
  --merge-only           Merge existing per-sample VCFs
  --slurm                Submit work through SLURM
  --slurm-args TEXT      Quoted sbatch options
  --slurm-memory MEM     Memory of run-once SLURM jobs, which also get -t CPUs
  --dry-run              Show commands without running or writing files

Graph-only options:
  --make-graph           Also export cohort.gfa and per-sample GAFs
  --gfa-only             Export existing merged VCFs
  --gaf-threads N        Samples walked at once for the GAFs (default: -t)
  --static-block         Keep initial templates; skip additional novel loci
  --construct-only       Build/cache graphs without calling variants; -O optional
  --recall-only          Recall and merge from saved calling alignments
  --slurm-jobs INT       Maximum simultaneous SLURM jobs (default: 20)
  --dag-dry-run          Preview actual Snakemake jobs for a completed graph;
                         refresh saved configurations without running jobs

Full options:
  python LinGraph.py graph --help-all
  python LinGraph.py individual --help-all
  python LinGraph.py prepare --help

Examples:
  python LinGraph.py individual -I samples.list -G graph_cache -O sample_calls
  python LinGraph.py graph -I cohort.list -G cohort_graph -O cohort_calls --exact
  python LinGraph.py --unlock cohort_graph cohort_calls
""")
    p.add_argument("--unlock", nargs="*", metavar="RUN_DIR",
                   help="clear the Snakemake locks of the given graph (-G) and/or output (-O) folders, then exit")
    p.add_argument("--dry-run", action="store_true", help="with --unlock, show lock directories without removing them")
    modes = p.add_subparsers(dest="mode", title="commands")
    prepare = modes.add_parser('prepare', add_help=False, help='explicitly prepare assemblies; use prepare --help for all options')
    prepare.add_argument('arguments', nargs=argparse.REMAINDER)
    blockindex = modes.add_parser('blockindex', add_help=False,
                                  help='create blocks for one reference; use blockindex --help')
    blockindex.add_argument('arguments', nargs=argparse.REMAINDER)
    horalign = modes.add_parser('horalign', add_help=False,
                                help='align one query to one reference across a repeat array; use horalign --help')
    horalign.add_argument('arguments', nargs=argparse.REMAINDER)
    for mode in ("graph", "individual"):
        # Short help hides options inside mutually exclusive groups, which makes
        # Python < 3.12 argparse fail an assertion while wrapping the usage line.
        q = modes.add_parser(mode, formatter_class=argparse.RawDescriptionHelpFormatter,
            usage=None if show_advanced else f"%(prog)s -G DIR -O DIR [options]",
            help=("build/resume a pangenome graph from a cohort run"
                  if mode == "graph" else
                  "independent VCF calling per sample/haplotype against an existing graph"),
            description=("Build/resume the pangenome graph from a cohort run; call variants across its assemblies." if mode == "graph"
                         else "Independent calling: write a VCF for each input sample/haplotype using an existing graph."),
            epilog=("Examples:\n  python LinGraph.py graph -I cohort.list -G cohort_graph -O calls --exact\n"
                    "  python LinGraph.py graph -I cohort.list -r CHM13_h1 -G cohort_graph -O calls --exact --make-graph"
                    if mode == "graph" else
                    "Examples:\n  python LinGraph.py individual -i query.fa --sample HG002_h1 -G graph -O calls\n"
                    "  python LinGraph.py individual -I samples.list -G graph -r reference.fa -O calls --merge")
                    + "\n\nLists: NAME FASTA, one sample/haplotype per row; index: FASTA.fai.\n"
                    "Prepare assemblies separately with LinGraph.py prepare.\n"
                    "LinGraph checks the first sequence and adjacent index; with --force-prepare it\n"
                    "prepares fixed copies of inputs that are not ready.\n"
                    "Relative FASTA paths are relative to the list. Omit -L to use all partitions.\n"
                    "Run locally by default. Repeat the command to resume. --dry-run only prints the plan.")
        q.add_argument("-G", "--graph", "--graph-folder", required=True,
                       help="directory to save or resume graph construction" if mode == "graph" else
                            "existing compact summary/graph directory")
        q.add_argument("-O", "--output", "--output-folder", required=mode != "graph",
                       help="output directory for VCFs, logs, and run metadata" +
                            ("; optional with --construct-only" if mode == "graph" else ""))
        inputs = q.add_mutually_exclusive_group()
        inputs.add_argument("-I", "--input-list", help="NAME FASTA list; graph defaults to its saved cohort list")
        if mode == "individual":
            q.set_defaults(mc_graph=False, gfa_only=False, insertion_only=None, alternative=[])
            inputs.add_argument("-i", "--input", help="one query FASTA (requires --sample)")
            q.add_argument("--sample", help="query name, e.g. HG002_h1, for -i")
            q.add_argument("--reference-caches", metavar="DIR",
                           help="use this reference cache folder without validation; default: a GRAPH/references/ cache "
                                "matching the reference name, mode and contig fingerprint, else one built in OUTPUT/references/")
            q.add_argument("--merge", action="store_true", help="also write cohort SNP/indel/SV VCFs when calling multiple samples (off by default)")
            q.add_argument("--novel-loci", metavar="FASTA",
                           help="original fixed alternatives (alternatives and novel loci) with source= headers; "
                                "a merged alternative locus identical to one of its records takes its name "
                                "(default: GRAPH/summary/novel_loci.fa when present)")
            q.add_argument("--reuse-alignments", metavar="DIR",
                           help="reuse each sample's graph alignment (hotspots, align.txt, segment summary, blocks) "
                                "from an earlier individual output DIR made with the same graph, e.g. to call the same "
                                "assemblies against another reference; no content validation")
            q.add_argument("--reference-only", action="store_true",
                           help="build or resume the reference cache for -r FASTA in GRAPH/references/NAME_rig "
                                "(NAME_<fingerprint>_rig if that holds another reference; or --reference-caches DIR), "
                                "then stop; no samples are called")
        q.add_argument("-r", "--reference", help="reference NAME or FASTA; default: first saved cohort assembly")
        q.add_argument("-L", "--graph-list", help="partition names or paths, one per row; default: all")
        q.add_argument("-t", "-j", "--threads", "--cores", type=int,
                       default=max(4 if mode == "graph" else 1, min(16, os.cpu_count() or 1)),
                       help="local CPU budget / calling worker CPUs with SLURM; graph requires >=4 (default: %(default)s)")
        if mode == "graph":
            q.add_argument("--make-graph", dest="mc_graph", action="store_true",
                           help="convert merged VCF to cohort.gfa")
            q.add_argument("--gaf-threads", type=int, metavar="N",
                           help="samples walked at once for the per-sample GAFs, each holding about "
                                "400 bytes per carried allele (default: -t)")
            # Former names, still accepted.
            q.add_argument("--MC-graph", "--mc-graph", dest="mc_graph", action="store_true",
                           help=argparse.SUPPRESS)
        q.add_argument("--force-prepare", action="store_true",
                       help="prepare fixed copies of assemblies that are not ready in "
                            f"OUTPUT/{PREPARED_FOLDER} (in parallel, sharing -t; with --slurm one job "
                            "per assembly with -t CPUs and --slurm-memory (default 2G per CPU), --slurm-jobs "
                            "at once; removed when the run "
                            "finishes) instead of stopping; duplicates those assemblies on disk")
        alignment = q.add_mutually_exclusive_group()
        if mode == "graph":
            alignment.add_argument("--fast", "--fast-mode", dest="alignment_mode", action="store_const", const="fast",
                                   help=("BLASTN first; Winnowmap for qualifying unfinished queries (graph default)"
                                         if show_advanced else argparse.SUPPRESS))
        alignment.add_argument("--rigorous", "--slow-rigorous", dest="alignment_mode", action="store_const", const="rigorous",
                               help=("run BLASTN and Winnowmap for every query (always used by individual)"
                                     if show_advanced else argparse.SUPPRESS))
        merge_modes = cohort_merge.add_modes(q)
        for action in merge_modes._group_actions:
            if action.dest == "exact" and mode == "graph":
                action.help = (
                    "cohort merged VCFs (default); realign merged SVs against "
                    "the indexed assemblies"
                )
        if not show_advanced:
            for action in merge_modes._group_actions:
                if (mode == "graph" and action.dest == "merge_mode") or (
                    mode == "individual" and action.dest == "exact"
                ):
                    action.help = argparse.SUPPRESS
        stages = q.add_mutually_exclusive_group()
        stages.add_argument("--merge-only", action="store_true", help="merge existing per-sample VCFs" +
                            ("; add --make-graph to also export GFA" if mode == "graph" else ""))
        if mode == "graph":
            stages.add_argument("--gfa-only", action="store_true", help="export existing merged VCFs to GFA, without calling or merging")
        q.add_argument("--vcf-list", help="input VCF list for --merge-only")
        if mode == 'graph':
            stages.add_argument("--construct-only", action="store_true",
                                help="build/cache graphs without variant calling or merging; -O defaults to -G")
            q.add_argument("--static-block", action="store_true",
                           help="keep initial block templates fixed; skip additional novel-locus discovery")
            stages.add_argument("--recall-only", action="store_true", help="recall VCFs from saved gap-filled alignments and merge; require existing upstream inputs")
            q.add_argument("--dag-dry-run", action="store_true",
                           help="show actual Snakemake jobs for an existing graph; refreshes saved run configurations but runs no jobs")
            q.add_argument("--snakemake-args", default="", metavar="TEXT",
                           help="quoted extra Snakemake options for cohort calling, e.g. '--forcerun graphreftovcf_sample'")
        q.add_argument("--svcutoff", type=int, default=20, help="SV size boundary; --svindel writes smaller SVs to .indel.vcf (default: 20)")
        if mode == "graph":
            q.add_argument("--insertion-only", nargs="?", const=50, type=int, metavar="SIZE",
                           help="export only insertions in --make-graph, minimum size [50]")
        q.add_argument("-slurm", "--slurm", action="store_true",
                       help="submit graph workflow stages, or one job per individual haplotype, as SLURM jobs; partial runs use one allocation")
        q.add_argument("--slurm-args", default="", metavar="TEXT", help="quoted sbatch options, passed to each submitted job")
        q.add_argument("--slurm-jobs", type=int, default=None,
                       help=("maximum simultaneous workflow SLURM jobs (default: 20)" if mode == "graph" else
                             "maximum haplotypes called at once, one SLURM allocation each (default: 20)"))
        q.add_argument("--dry-run", action="store_true", default=argparse.SUPPRESS,
                       help="validate inputs and show commands without running or writing files")
        q.add_argument("--help-all", action="help", help="show help including additional settings")
        a = q.add_argument_group("additional settings")
        a.add_argument("--reference-name", help="sample/haplotype name for an external reference FASTA")
        if mode == 'graph':
            a.add_argument("--alternative", action="append", default=[], metavar="FASTA",
                           help="imported alternatives for graph construction")
            a.add_argument("--snakemake", default="snakemake", help="Snakemake executable (requires 6.15.1)")
        a.add_argument("--slurm-account", help="SLURM account, if required by your cluster")
        a.add_argument("--slurm-partition", help="SLURM partition, otherwise cluster default")
        a.add_argument("--slurm-memory", help="memory of every run-once SLURM job (with -t CPUs), e.g. merge scans, "
                                              "publish, GFA export, GAF index and one-allocation runs; per-sample, "
                                              "per-batch and per-chromosome jobs keep their own sizes "
                                              "(default: each stage's own, 64G for one allocation)")
        a.add_argument("--slurm-time", default="200:00:00", help="allocation time limit (default: %(default)s)")
        if mode == "graph":
            a.add_argument("-b", "--bed", help="optional graph construction BED")
            a.add_argument("--bed-grouped", action="store_true", help="BED already defines repeat groups (requires -b)")
            a.add_argument("--find-novel-loci", nargs="?", const=True,
                           help="discover novel loci; optional assembly list, otherwise use -I")
        else:
            a.add_argument("--satellite-bed", help="optional annotation for coverage categories")
            a.add_argument("--graph-assemblies", help="optional NAME FASTA cohort metadata; summary reconstruction does not read cohort assemblies")
        if not show_advanced:
            for option in a._group_actions:
                option.help = argparse.SUPPRESS
        if mode == "graph":
            cli_options.add_options(q, 'call', 'calling and merge settings', show_advanced)
            cli_options.add_options(q, 'build', 'graph construction settings', show_advanced)
        else:
            cli_options.add_options(q, 'sample', 'sample calling settings', show_advanced)
            cli_options.add_options(q, 'merge', 'merge settings', show_advanced)
        if mode == "graph":
            cli_options.add_options(q, 'gfa', 'GFA export settings (require --make-graph)', show_advanced)
    return p


def unlock_workflows(run_dirs, dry_run=False):
    # Both launchers run Snakemake with --directory set to the graph (-G) or
    # output (-O) folder, so each run keeps its own .snakemake/locks.  Snakemake
    # 6.15.1 cleanup_locks() removes exactly that directory; do the same without
    # loading a Snakefile, which may require unavailable run data.
    if not run_dirs:
        # Runs started before state moved to the run folder locked the code
        # tree. List those, but never release them for every run at once.
        for workflow in ("graph_build_snakemake", "cohort_call_snakemake"):
            locks = snakemake_workdir.state_dir(ROOT / workflow) / "locks"
            if locks.exists():
                say(f"Old in-tree locks (not removed): {locks}")
        say("Name the run folders to unlock, e.g. LinGraph.py --unlock GRAPH_DIR OUTPUT_DIR")
        return 0
    for run_dir in map(absolute, run_dirs):
        locks = snakemake_workdir.state_dir(run_dir) / "locks"
        if not locks.exists():
            say(f"No locks: {locks}")
        elif dry_run:
            say(f"Would unlock: {locks}")
        else:
            snakemake_workdir.unlock(run_dir)
            say(f"Unlocked: {locks}")
    return 0


PREPARED_FOLDER = "PreparedAssemblies"


class NeedsPreparation(ValueError):
    """An input assembly LinGraph can repair into OUTPUT/PreparedAssemblies."""


def check_fasta(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"FASTA missing or empty: {path}")
    if any(c.isspace() for c in str(path)):
        raise ValueError(f"FASTA paths cannot contain whitespace: {path}")
    if path.suffix.lower() in {".gz", ".bgz", ".bgzf"}:
        raise ValueError(f"Compressed FASTA is not supported: {path}; decompress it first")


def check_prepared(name, fasta, require_mask=True, preserve_contigs=False):
    """Inspect the first FASTA record and the FAI names; never modify inputs.

    require_mask=False for a prepared copy: prepare_assemblies.py decides
    masking over the whole assembly, not only the first record.
    preserve_contigs=True permits a single construction-only reference to use
    native contig names, as the bundled human references already do."""
    native_reference = preserve_contigs or name in {"CHM13_h1", "HG38_h1"}
    prefix = name.rsplit("_h", 1)[0] + "#" + name.rsplit("_h", 1)[1]

    def fail(reason, *, fix_names=False, name_collision=False):
        if native_reference:
            raise ValueError(
                f"Assembly {name} is not ready: {reason}.\n"
                "Repair the FASTA/index while preserving its contig names. "
                "Regenerate the adjacent index with: "
                + shlex.join(["samtools", "faidx", str(fasta)])
            )
        message = f"Assembly {name} is not ready: {reason}.\n"
        if name_collision:
            raise ValueError(
                message
                + "The FASTA header and assembly-list name refer to different "
                "sample/haplotypes. Correct the source header or assembly-list "
                "label so each haplotype has one unique prefix, then rebuild its "
                "FASTA index with samtools faidx. Do not add another prefix to "
                "this contig. LinGraph has not modified the assembly."
            )
        # Missing index, unprefixed contig names or no soft masking: LinGraph
        # can prepare a fixed copy (--force-prepare); the input is never modified.
        raise NeedsPreparation(message.rstrip("\n"))

    index = Path(str(fasta) + ".fai")
    if not index.is_file():
        fail(f"missing adjacent index {index}")
    with fasta.open("rb") as handle:
        raw = handle.readline()
        if not raw.startswith(b">"):
            fail("the first line must be a FASTA header")
        fields = raw[1:].split()
        if not fields:
            fail("the first FASTA header is empty")
        contig = fields[0].decode("ascii", errors="replace")
        if not native_reference and contig != prefix and not contig.startswith(prefix + "#"):
            embedded = re.match(r"^([A-Za-z0-9.-]+#[1-9][0-9]*)#", contig)
            if embedded and embedded.group(1) != prefix:
                fail(
                    f"first sequence {contig!r} has conflicting sample/haplotype "
                    f"prefix {embedded.group(1)!r}; expected {prefix!r}",
                    name_collision=True,
                )
            fail(
                f"first sequence {contig!r} must be {prefix!r} or start with "
                f"{prefix + '#'!r}",
                fix_names=True,
            )
        offset = handle.tell()
        with index.open() as fai:
            record = fai.readline().split()
        try:
            valid_index = (len(record) >= 5 and record[0] == contig and int(record[1]) > 0
                           and int(record[2]) == offset and int(record[3]) > 0
                           and int(record[4]) >= int(record[3]))
        except ValueError:
            valid_index = False
        if not valid_index:
            fail(f"the first entry of {index} is invalid or does not match the FASTA")
        if native_reference:
            return
        # Every indexed name, not just the first: a collision such as
        # HG002#1#HG002#2#chr19_MATERNAL can follow a correctly named chrM.
        with index.open() as fai:
            for row in fai:
                indexed = row.split("\t", 1)[0]
                rest = indexed
                while rest.startswith(prefix + "#"):
                    rest = rest[len(prefix) + 1:]
                collision = re.match(r"([A-Za-z0-9.-]+#[1-9][0-9]*)#", rest)
                if collision:
                    fail(
                        f"sequence {indexed!r} carries sample prefix "
                        f"{collision.group(1)!r}, which collides with {prefix!r}; "
                        "sample names may not collide",
                        name_collision=True,
                    )
        masked = False
        for line in handle:
            if line.startswith(b">"):
                break
            if any(base in line for base in (b"a", b"c", b"g", b"t")):
                masked = True
                break
        if not masked and require_mask:
            fail("no lowercase a/c/g/t masking was found in the first sequence")


def prepared_map_path(output):
    """Persistent map prepared copy -> original input; the copies are deleted
    after a successful run but saved lists (e.g. GRAPH/inputs) keep naming them."""
    return output / "lingraph" / "prepared_inputs.tsv"


def read_prepared_map(*paths):
    mapping = {}
    for path in paths:
        if path.is_file():
            for line in path.read_text().splitlines():
                fields = line.split("\t")
                if len(fields) == 3:
                    mapping[fields[2]] = Path(fields[1])
    return mapping


def restore_prepared_inputs(rows, mapping):
    """Saved rows whose prepared copy was removed point at the input again."""
    return [(name, mapping[str(fasta)]
             if not fasta.is_file() and str(fasta) in mapping else fasta)
            for name, fasta in rows]


def prepare_assemblies(args, output, pending, graph=None):
    """Fixed copies of input assemblies that are not ready to use.

    Each copy is OUTPUT/PreparedAssemblies/NAME/: contig names prefixed when
    needed, WindowMasker only for an unmasked assembly (an existing mask is
    kept), and a fresh index. Inputs are never modified. A copy made from the
    same input (path, size, time) is reused; copies take the input's file
    time, so a resumed run does not see newer inputs. The map copy -> input
    is kept (OUTPUT/lingraph, and GRAPH/inputs in graph mode). Returns
    {(name, input): prepared FASTA}.
    """
    folder = output / PREPARED_FOLDER
    tool = ROOT / "tools" / "prepare_assemblies.py"
    prepared = {}
    todo = []
    for name, fasta in pending:
        target = folder / name
        listing = target / "query_paths.prepared.txt"
        stamp_file = target / "input.stamp"
        stat = fasta.stat()
        stamp = f"{fasta.resolve()}\t{stat.st_size}\t{stat.st_mtime_ns}\n"
        if listing.is_file() and stamp_file.is_file() and stamp_file.read_text() == stamp:
            fields = listing.read_text().split()
            previous = Path(fields[1]) if len(fields) == 2 and fields[0] == name else None
            if previous and previous.is_file():
                try:
                    check_prepared(name, previous, require_mask=False)
                except ValueError:
                    pass
                else:
                    say(f"Reuse prepared assembly {name}: {previous}")
                    prepared[(name, fasta)] = previous
                    continue
        todo.append((name, fasta, target, listing, stamp_file, stat, stamp))
    # The -t budget is shared: several assemblies at once, each masked with
    # its part of the threads (prepare_assemblies.share_threads).
    import importlib.util
    module = sys.modules.get("lingraph_prepare_assemblies")
    if module is None:
        spec = importlib.util.spec_from_file_location("lingraph_prepare_assemblies", tool)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module  # its dataclasses look their module up there
        spec.loader.exec_module(module)
    slurm = getattr(args, "slurm", False)
    if slurm:
        # One SLURM job per assembly, with -t CPUs, at most --slurm-jobs at once.
        jobs, threads = max(1, min(len(todo), getattr(args, "slurm_jobs", None) or 20)), args.threads
    else:
        jobs, threads = module.share_threads(len(todo), None, args.threads)
    if todo:
        say(f"Preparing {len(todo)} assemblies: {jobs} at once"
            + (" as SLURM jobs" if slurm else "") + f", {threads} WindowMasker process(es) each")
    commands = []
    for name, fasta, target, *_rest in todo:
        command = [sys.executable, str(tool), "-i", str(fasta), "--name", name,
                   "-O", str(target), "--contignamefix", "-t", str(threads)]
        if slurm:
            wrapper = [sys.executable, str(ROOT / "graph_build_snakemake/workflow/scripts/pipeline_inputs.py"),
                       "run-slurm", "--cpus", str(args.threads), "--memory", args.slurm_memory or f"{2 * args.threads}G",
                       "--job-name", f"LinGraph-prepare-{name}", "--log-dir", str(output / "lingraph" / "slurm_logs"),
                       "--time", args.slurm_time]
            for option, value in (("--account", args.slurm_account), ("--partition", args.slurm_partition)):
                if value:
                    wrapper += [option, value]
            wrapper += ["--sbatch-arg=" + value for value in shlex.split(args.slurm_args)]
            command = wrapper + ["--", *command]
        say("Prepare: " + shlex.join(command))
        commands.append(command)
    codes = []
    if todo and not args.dry_run:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            codes = list(pool.map(lambda command: subprocess.run(command).returncode, commands))
    failed = [(item, code) for item, code in zip(todo, codes) if code]
    if failed:
        raise RuntimeError("preparing assemblies failed (see the messages above): " + "; ".join(
            f"{name} exit {code} (input {fasta})" for (name, fasta, *_rest), code in failed))
    for name, fasta, target, listing, stamp_file, stat, stamp in (todo if codes else ()):
        fields = listing.read_text().split()
        result = Path(fields[1])
        check_prepared(name, result, require_mask=False)
        for path in (result, Path(str(result) + ".fai")):
            os.utime(path, ns=(stat.st_mtime_ns, stat.st_mtime_ns))
        stamp_file.write_text(stamp)
        prepared[(name, fasta)] = result
    if prepared:
        lines = "".join(f"{name}\t{fasta}\t{copy}\n" for (name, fasta), copy in prepared.items())
        for path in (prepared_map_path(output), *((graph / "inputs" / "prepared_inputs.tsv",) if graph else ())):
            known = path.read_text() if path.is_file() else ""
            write_text(path, known + "".join(line for line in lines.splitlines(True) if line not in known))
    return prepared


def read_samples(path, legacy=False, validate=True):
    rows = []
    seen = set()
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 2 and not (legacy and len(fields) == 3):
            raise ValueError(f"{path}:{number}: expected NAME FASTA; the index is always FASTA.fai")
        name, filename = fields[:2]
        if not SAMPLE.fullmatch(name) or name in seen:
            raise ValueError(f"{path}:{number}: duplicate or invalid name {name!r}; use SAMPLE_h1, SAMPLE_h2, …")
        fasta = absolute(filename, path.parent)
        if validate:
            check_fasta(fasta)
        if validate and len(fields) == 3 and absolute(fields[2], path.parent) != Path(str(fasta) + ".fai"):
            raise ValueError(f"{path}:{number}: move the index to {fasta}.fai")
        rows.append((name, fasta))
        seen.add(name)
    if not rows:
        raise ValueError(f"Empty sample list: {path}")
    return rows


def write_text(path, content, dry=False):
    if dry:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_file() and path.read_text() == content:
        return
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    temporary.write_text(content)
    temporary.replace(path)


LATENCY_WAIT = 120  # seconds, as the workflows' Snakemake --latency-wait


def wait_for_files(paths, seconds=LATENCY_WAIT):
    """The paths still missing after waiting up to ``seconds``: files a SLURM
    job wrote on another node can take a while to appear on this one."""
    deadline = time.monotonic() + seconds
    missing = [Path(path) for path in paths if not Path(path).is_file()]
    while missing and time.monotonic() < deadline:
        time.sleep(2)
        for folder in {path.parent for path in missing}:
            try:
                os.listdir(folder)  # refreshes a shared filesystem's cached listing
            except OSError:
                pass
        missing = [path for path in missing if not path.is_file()]
    return missing


def stamps(paths):
    result = []
    for path in paths:
        path = Path(path)
        stat = path.stat() if path.exists() else None
        result.append([str(path), stat.st_size if stat else None, stat.st_mtime_ns if stat else None])
    return result


def partition_dependency_paths(graphroot, names):
    """Legacy checkpoint paths, constructed without inspecting partition files."""
    return [str(graphroot / name / (name + suffix)) for name in names
            for suffix in ('.FA', '.fasta', 'cache.json')]


class Runner:
    def __init__(self, args):
        self.args = args
        self.work = absolute(args.output) / "lingraph"

    def run(self, name, command, inputs=(), outputs=(), force=False, before=None,
            graph_inputs=(), legacy_graph_inputs=()):
        command = list(map(str, command))
        marker = self.work / "checkpoints" / f"{name}.json"
        stage_inputs = tuple(inputs)
        inputs = (*stage_inputs, *graph_inputs)
        signature = {"command": command, "inputs": stamps(inputs)}
        signature["scripts"] = stamps(Path(c) for c in command if c.endswith(".py") and Path(c).is_file())
        try:
            previous = json.loads(marker.read_text())
        except (FileNotFoundError, ValueError):
            previous = None
        if not force and outputs and all(Path(x).is_file() for x in outputs):
            expected = dict(signature, outputs=stamps(outputs))
            if previous == expected:
                say(f"Reuse {name}")
                return
            if legacy_graph_inputs and isinstance(previous, dict):
                # Replace only the old graph-dependency tail for comparison;
                # commands, scripts, stage inputs and outputs must still match.
                old_inputs = previous.get('inputs', [])
                count = len(stage_inputs)
                completed_at = marker.stat().st_mtime_ns
                if (isinstance(old_inputs, list)
                        and [row[0] for row in old_inputs[count:]
                             if isinstance(row, list) and len(row) == 3] == list(legacy_graph_inputs)
                        and len(old_inputs) == count + len(legacy_graph_inputs)
                        and dict(previous, inputs=old_inputs[:count] + signature['inputs'][count:]) == expected
                        and all(row[2] is None or row[2] <= completed_at
                                for row in signature['inputs'][count:])):
                    write_text(marker, json.dumps(expected, indent=2) + '\n', self.args.dry_run)
                    say(f"Reuse {name} (upgraded graph checkpoint metadata)")
                    return
        say(f"{name}: {shlex.join(command)}")
        if getattr(self.args, 'dag_dry_run', False) and name in {'build-graph', 'call-cohort'}:
            code = subprocess.call(command)
            if code:
                raise RuntimeError(f"{name} DAG preview failed (exit {code})")
            return
        if self.args.dry_run:
            return
        marker.unlink(missing_ok=True)
        for output in outputs:
            Path(output).parent.mkdir(parents=True, exist_ok=True)
        logs = self.work / "logs"
        logs.mkdir(parents=True, exist_ok=True)
        if before:
            before()
        with (logs / f"{name}.log").open("w") as log:
            log.write(shlex.join(command) + "\n")
            log.flush()
            with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as process:
                try:
                    for line in process.stdout:
                        print(line, end="", flush=True)
                        log.write(line)
                        log.flush()
                    code = process.wait()
                except BaseException:
                    process.terminate()
                    process.wait()
                    raise
            if code:
                raise RuntimeError(f"{name} failed (exit {code}). See {logs / (name + '.log')}; repeat the command to resume.")
        missing = [str(x) for x in wait_for_files(outputs, LATENCY_WAIT if self.args.slurm else 0)]
        if missing:
            raise RuntimeError(f"{name} finished without expected output(s): {', '.join(missing)}")
        # Capture post-run inputs: faidx and graph caches may be created by a stage.
        signature["inputs"] = stamps(inputs)
        write_text(marker, json.dumps(dict(signature, outputs=stamps(outputs)), indent=2) + "\n")

    def current(self, name, command, inputs=(), outputs=()):
        """Whether run() would reuse this stage's recorded outputs."""
        command = list(map(str, command))
        signature = {"command": command, "inputs": stamps(inputs)}
        signature["scripts"] = stamps(Path(c) for c in command if c.endswith(".py") and Path(c).is_file())
        try:
            previous = json.loads((self.work / "checkpoints" / f"{name}.json").read_text())
        except (FileNotFoundError, ValueError):
            return False
        return (bool(outputs) and all(Path(x).is_file() for x in outputs)
                and previous == dict(signature, outputs=stamps(outputs)))

    def adopt(self, name, command, inputs=(), outputs=(), graph_inputs=()):
        """Record outputs placed from another run as this stage's completed result."""
        command = list(map(str, command))
        signature = {"command": command, "inputs": stamps((*inputs, *graph_inputs))}
        signature["scripts"] = stamps(Path(c) for c in command if c.endswith(".py") and Path(c).is_file())
        write_text(self.work / "checkpoints" / f"{name}.json",
                   json.dumps(dict(signature, outputs=stamps(outputs)), indent=2) + "\n", self.args.dry_run)

    def script(self, name, script, arguments, **kwargs):
        return self.run(name, [sys.executable, ROOT / script, *arguments], **kwargs)

def reference(args, cohort, samples):
    known = dict(cohort)
    known.update(dict(samples))
    if args.reference in known:
        return args.reference, known[args.reference]
    if args.reference:
        fasta = absolute(args.reference)
        check_fasta(fasta)
        matching = [name for name, path in known.items() if path == fasta]
        with fasta.open() as handle:
            first_fields = handle.readline().lstrip(">").split()
        if not first_fields:
            raise ValueError(f"Empty reference FASTA header: {fasta}")
        first = first_fields[0]
        prefix = first.split("#")
        inferred = prefix[0] + "_h" + prefix[1] if len(prefix) >= 2 else sample_pipeline.fasta_stem(fasta)
        name = args.reference_name or (matching[0] if matching else inferred)
        if not SAMPLE.fullmatch(name):
            name += "_h1"
        if not SAMPLE.fullmatch(name):
            raise ValueError("Supply --reference-name SAMPLE_h1 for this reference FASTA")
        if (name in known and known[name] != fasta
                and (args.mode != 'individual' or name in dict(samples))):
            raise ValueError(f"Reference name {name} already identifies another FASTA")
        return name, fasta
    # An existing cohort call keeps the reference it was called against
    # (--merge-only/--recall-only/--gfa-only reuse it), not the first assembly.
    run_config = absolute(args.output) / "inputs" / "cohort_call.run.json" if getattr(args, "output", None) else None
    if args.mode == "graph" and run_config is not None and run_config.is_file():
        try:
            called = json.loads(run_config.read_text())
        except ValueError:
            called = {}
        name = called.get("reference")
        if name:
            say(f"Reference from the existing cohort call ({run_config}): {name}")
            return name, known.get(name, Path(called.get("reference_fasta") or ""))
    defaults = cohort or (samples if args.mode == "graph" else [])
    if defaults:
        return defaults[0]
    raise ValueError("Supply -r reference.fa (or a reference NAME from the saved graph cohort)")


def partition_names(path):
    from align_partition_hotspots import graph_name_from_list_entry
    names = []
    seen = set()
    for line in path.read_text().splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            name = graph_name_from_list_entry(line.split()[0], str(path))
            if name in {".", ".."} or not re.fullmatch(r"[A-Za-z0-9_.#-]+", name):
                raise ValueError(f"Unsafe graph partition name: {name}")
            if name in seen:
                raise ValueError(f"Duplicate partition {name} in {path}")
            names.append(name)
            seen.add(name)
    if not names:
        raise ValueError(f"Empty partition list: {path}")
    return names


PARTITION_INTEGRITY_FILES = (".FA", "_align.txt", "_breakpoint_consistency.bed", "cache.json")
_REPORTED_SKIPS = set()


def graph_complete(graph):
    listing = graph_list_path(graph / "Graphs")
    if (
        not (graph / "Graphs" / "graphs.complete").is_file()
        or not listing.is_file() or not listing.stat().st_size
    ):
        return False
    # The build legitimately finishes some partitions without these files
    # (e.g. breakpoint consistency skips partitions without rows), so such
    # folders are skipped rather than marking the whole graph incomplete.
    # Calling lists are unchanged: their order defines hotspot indices, and
    # block partitioning already skips rows of partitions without a cache.
    names = partition_names(listing)
    intact = sum(
        all((graph / "Graphs" / name / (name + suffix)).is_file()
            and (graph / "Graphs" / name / (name + suffix)).stat().st_size > 0
            for suffix in PARTITION_INTEGRITY_FILES)
        for name in names)
    skipped = len(names) - intact
    if skipped and (str(graph), skipped) not in _REPORTED_SKIPS:
        _REPORTED_SKIPS.add((str(graph), skipped))
        say(f"{skipped} of {len(names)} partitions lack "
            f"{'/'.join(PARTITION_INTEGRITY_FILES)} and are skipped")
    return intact > 0


def graph_mode(args, runner, graph, output, samples, ref):
    name, fasta = ref
    rows = [(name, fasta)] + [(n, f) for n, f in samples if n != name]
    normalized = runner.work / "cohort.list"
    write_text(normalized, "".join(f"{n}\t{f}\n" for n, f in rows),
               args.dry_run and not args.dag_dry_run)
    common = ["-r", name, "-G", graph, "-O", output, "-q", normalized,
              "-j", args.threads, "--snakemake", args.snakemake,
              "--sample-threads", min(16, args.threads), "--match-threads", min(4, args.threads),
              "--io-jobs", min(16, args.threads), "--format-processes", min(16, args.threads),
              "--svcutoff", args.svcutoff, *cohort_merge.mode_arguments(args)]
    common += workflow_slurm_options(args, "call")
    common += cli_options.forward(args, 'call')
    if args.dag_dry_run:
        common.append('--dry-run')
    from cohort_call_snakemake.run_cohort_call_pipeline import parse_args as parse_call
    from graph_build_snakemake.run_graph_pipeline import parse_args as parse_build
    if not args.construct_only:
        parse_call(list(map(str, common)))
    if args.graph_list:
        common += ["-L", absolute(args.graph_list)]
    if args.snakemake_args:
        common += ['--', *shlex.split(args.snakemake_args)]
    # With explicit construction inputs, let Snakemake check its DAG even for a completed graph.
    call_tuning = {action.dest for action in cli_options.tuning_actions('call')}
    build_tuning = set(cli_options.values(args, 'build')) - call_tuning
    build = bool(args.input_list or args.bed or args.find_novel_loci or args.alternative or build_tuning
                 or args.alignment_mode is not None or not graph_complete(graph))
    if build:
        say("Build/resume graph" if args.construct_only else "Build/resume graph before calling all cohort assemblies")
        command = ["-r", name, "-q", normalized, "-G", graph, "-j", args.threads,
                   "--snakemake", args.snakemake,
                   "--rigorous" if args.alignment_mode == "rigorous" else "--fast",
                   *workflow_slurm_options(args, "build")]
        command += cli_options.forward(args, 'build')
        if args.static_block:
            command.append("--static-block")
        if args.bed:
            command += ["-b", absolute(args.bed)]
        if args.bed_grouped:
            command += ["--bed-grouped"]
        if args.find_novel_loci:
            command += ["--find-novel-loci"]
            if args.find_novel_loci is not True:
                command.append(absolute(args.find_novel_loci))
        if args.alternative:
            command += ["--alternative", absolute(args.alternative[0])]
        if args.dag_dry_run:
            command.append('--dry-run')
        parse_build(list(map(str, command)))
        runner.script("build-graph", "graph_build_snakemake/run_graph_pipeline.py", command, force=True)
        if not args.dry_run and not graph_complete(graph):
            raise RuntimeError("Graph build did not produce complete calling inputs; inspect the build log")
    # Keep the compact package manifest synchronized with the canonical
    # <GraphFolder>.list emitted by graph construction.
    targets = graph_list_path(graph / "Graphs")
    summary_targets = graph / "summary" / "Graphs.list"
    say(f"Copy valid partition list: {targets} -> {summary_targets}")
    if not args.dry_run:
        try:
            write_text(summary_targets, targets.read_text())
        except PermissionError as error:
            raise RuntimeError(
                f"{summary_targets} differs from {targets}, but {summary_targets.parent} "
                "is a read-only view of the original package (a reconstructed graph); "
                "update the package itself or reconstruct again") from error
    if args.construct_only:
        return []
    runner.script("call-cohort", "cohort_call_snakemake/run_cohort_call_pipeline.py", common,
                  outputs=cohort_merge.output_paths(output, cohort_merge.resolve_mode(args)), force=True)
    if getattr(args, 'samples', ''):
        from cohort_call_snakemake.run_cohort_call_pipeline import read_sample_selection
        selected = {name, *read_sample_selection(args.samples)}
        rows = [(n, f) for n, f in rows if n in selected]
    return [output / "samples" / n / f"{n}.vcf" for n, _ in rows]


def reference_lengths_hash(fai):
    """Hash sorted contig-name/length pairs, ignoring FASTA bytes and FAI offsets."""
    lengths = {}
    with Path(fai).open() as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split()
            if not fields:
                continue
            try:
                name, length = fields[0], int(fields[1])
            except (IndexError, ValueError):
                raise ValueError(f"{fai}:{number}: invalid chromosome length") from None
            if length < 0 or name in lengths:
                raise ValueError(f"{fai}:{number}: negative length or duplicate chromosome {name}")
            lengths[name] = length
    if not lengths:
        raise ValueError(f"Empty reference index: {fai}")
    content = ''.join(f'{name}\t{length}\n' for name, length in sorted(lengths.items()))
    return hashlib.sha256(content.encode()).hexdigest()


def reference_cache_signature(refdir):
    """Return a cache folder's recorded signature, or None."""
    try:
        state = json.loads((Path(refdir) / 'reference_cache.json').read_text())
    except (OSError, ValueError):
        return None
    signature = state.get('signature') if isinstance(state, dict) else None
    return signature if isinstance(signature, dict) else None


def reference_cache_complete(refdir, refname):
    return all((Path(refdir) / name).is_file() and (Path(refdir) / name).stat().st_size > 0
               for name in (f'{refname}.align.txt', f'{refname}.align.txt_blocks.bed'))


def reference_cache_folders(root, refname, mode, lengths_hash):
    """The two cache folders a reference may use: NAME_rig, then NAME_<fingerprint>_rig."""
    suffix = '_fast' if mode == 'fast' else '_rig'
    return (Path(root) / f'{refname}{suffix}',
            Path(root) / f'{refname}_{lengths_hash[:12]}{suffix}')


def find_reference_cache(root, refname, mode, lengths_hash):
    """Return NAME_rig or NAME_<fingerprint>_rig under ROOT if it is a complete
    cache for this reference name, mode and contig fingerprint."""
    for folder in reference_cache_folders(root, refname, mode, lengths_hash):
        signature = reference_cache_signature(folder) if folder.is_dir() else None
        if (signature and signature.get('reference') == refname and signature.get('mode') == mode
                and signature.get('fai_lengths_sha256') == lengths_hash
                and reference_cache_complete(folder, refname)):
            return folder
    return None


def individual_reference(args, runner, graph, ref, graphroot, listing, index,
                       graph_dependencies, ordered_names, searcher):
    """Find, reuse or build the reference cache.

    --reference-caches DIR is used as given. Otherwise a complete cache with
    the same reference name, mode and contig fingerprint is looked up in
    GRAPH/references/NAME_rig, then GRAPH/references/NAME_<fingerprint>_rig;
    without one, the cache is built (or resumed) in
    OUTPUT/references/. --reference-only builds into GRAPH/references/NAME_rig,
    or NAME_<fingerprint>_rig when that name holds a different reference.
    """
    refname, reffa = ref
    template_listing = Path(index).with_suffix('')
    supplied = getattr(args, 'reference_caches', None)
    reference_only = getattr(args, 'reference_only', False)
    mode = 'fast' if args.alignment_mode == 'fast' else 'rigorous'
    suffix = '_fast' if mode == 'fast' else '_rig'
    graph_base = graph.parent if graph.name in {'summary', 'Graphs'} else graph
    graph_caches = graph_base / 'references'
    fingerprint = reference_lengths_hash(Path(str(reffa) + '.fai'))
    say(f'Reference {refname}: {reffa} (contig name/length SHA-256 {fingerprint})')
    if supplied:
        refdir = absolute(supplied)
        if not reference_only:
            say(f'Use supplied reference results without validation: {refdir}')
            return refdir / f'{refname}.align.txt', refdir / f'{refname}.align.txt_blocks.bed'
    elif reference_only:
        refdir, hashed = reference_cache_folders(graph_caches, refname, mode, fingerprint)
        signature = reference_cache_signature(refdir)
        occupied = (signature.get('fai_lengths_sha256') != fingerprint if signature
                    else reference_cache_complete(refdir, refname))
        if occupied:
            say(f'{refdir} holds a different {refname}; using {hashed}')
            refdir = hashed
    else:
        found = find_reference_cache(graph_caches, refname, mode, fingerprint)
        if found is not None:
            say(f'Use reference cache {found} (matches {refname}, {mode} mode, SHA-256 {fingerprint[:16]}...)')
            return found / f'{refname}.align.txt', found / f'{refname}.align.txt_blocks.bed'
        refdir = absolute(args.output) / 'references' / (refname + suffix)
        say(f'No matching {refname} cache in ' + ' or '.join(map(str, reference_cache_folders(graph_caches, refname, mode, fingerprint)))
            + f'; using {refdir} (built there if incomplete)')
    align = refdir / f'{refname}.align.txt'
    blocks = refdir / f'{refname}.align.txt_blocks.bed'

    # The directory is selected before reading any identity metadata. A lock
    # lets simultaneous callers share one completed reference preparation.
    if not args.dry_run:
        refdir.mkdir(parents=True, exist_ok=True)
    lock_context = nullcontext() if args.dry_run else (refdir / '.cache.lock').open('a+')
    with lock_context as lock:
        if lock is not None:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        have_align = align.is_file() and align.stat().st_size > 0
        have_blocks = blocks.is_file() and blocks.stat().st_size > 0
        lengths_hash = reference_lengths_hash(Path(str(reffa) + '.fai'))
        metadata = refdir / 'reference_cache.json'
        try:
            state = json.loads(metadata.read_text())
        except (FileNotFoundError, ValueError):
            state = {}
        old_signature = state.get('signature', {}) if isinstance(state, dict) else {}
        recorded_lengths = old_signature.get('fai_lengths_sha256') if isinstance(old_signature, dict) else None
        if (have_align or have_blocks) and recorded_lengths != lengths_hash:
            raise ValueError(f'Reference cache {refdir} has existing outputs but its FAI-length signature '
                             f'is missing or does not match {reffa}.fai. Use a separate reference name '
                             'for a different reference version, or restore the matching reference_cache.json.')
        if have_align and have_blocks:
            say(f'Reuse reference results: {refdir} (alignment, blocks and FAI lengths match)')
            return align, blocks

        alignment_options = {key: getattr(args, key) for key in ('extension', 'merge_gap', 'timeout')
                             if hasattr(args, key)}
        alignment_payload = bool(getattr(args, 'alignment_payload', False))

        def signature():
            return dict(protocol='reference-results-v3-graph-manifests', reference=refname, mode=mode,
                        fai_lengths_sha256=lengths_hash,
                        partitions_sha256=hashlib.sha256('\n'.join(ordered_names).encode()).hexdigest(),
                        graph_inputs_sha256=hashlib.sha256(json.dumps(stamps(graph_dependencies)).encode()).hexdigest(),
                        template_inputs_sha256=hashlib.sha256(json.dumps(stamps(
                            [template_listing, index]
                        )).encode()).hexdigest(),
                        alignment_options=alignment_options, alignment_payload=alignment_payload)

        expected = signature()
        valid_state = isinstance(state, dict) and isinstance(state.get('completed'), list)
        old_signature = state.get('signature', {}) if valid_state else {}
        if isinstance(old_signature, dict) and old_signature.get('protocol') == 'reference-results-v2-template-hotspots':
            # v2 and v3 use identical alignment/hotspot semantics. Only the
            # graph dependency bookkeeping changed; do not discard completed
            # scientific results just to upgrade that bookkeeping.
            bookkeeping = {'protocol', 'graph_inputs_sha256', 'template_inputs_sha256'}
            same_identity = ({key: value for key, value in old_signature.items() if key not in bookkeeping}
                             == {key: value for key, value in expected.items() if key not in bookkeeping})
            recorded_at = metadata.stat().st_mtime_ns
            if same_identity and all(row[2] is None or row[2] <= recorded_at
                                     for row in stamps(graph_dependencies)):
                state['signature'] = expected
                write_text(metadata, json.dumps(state, indent=2) + '\n', args.dry_run)
                say('Upgraded reference cache metadata; preserving completed stages')
        if (not isinstance(state, dict) or state.get('signature') != expected
                or not isinstance(state.get('completed'), list)):
            state = dict(signature=expected, completed=[])
        completed = set(state.get('completed', []))
        have_align = 'reference-align' in completed and have_align
        have_blocks = 'reference-blocks' in completed and have_blocks

        reflist = refdir / 'reference.list'
        hotspot = refdir / f'{refname}_hotspot.txt'
        stage_order = ('reference-hotspots', 'reference-align', 'reference-blocks')

        def build(stage, action):
            # Invalidate this stage and its dependants before execution; a
            # partial file from a failed job must never become a cache hit.
            completed.difference_update(stage_order[stage_order.index(stage):])
            state.update(signature=expected, completed=sorted(completed))
            write_text(metadata, json.dumps(state, indent=2) + '\n', args.dry_run)
            action()
            completed.add(stage)
            if stage in {'reference-hotspots', 'reference-blocks'}:
                expected.update(signature())
            state.update(signature=expected, completed=sorted(completed))
            write_text(metadata, json.dumps(state, indent=2) + '\n', args.dry_run)

        if not have_align:
            if 'reference-hotspots' not in completed or not hotspot.is_file():
                write_text(reflist, f'{refname}\t{reffa}\n', args.dry_run)
                build('reference-hotspots', lambda: runner.run(
                    'reference-hotspots', [searcher, '-T', template_listing, '-I', reflist,
                     '-o', str(refdir) + os.sep, '-c', 1000, '-w', 2000, '-N', args.threads],
                    inputs=[template_listing, index, reflist, reffa], outputs=[hotspot], force=True))
            options = [item for key, value in alignment_options.items()
                       for item in ('--' + key.replace('_', '-'), value)]
            build('reference-align', lambda: runner.script(
                'reference-align', 'align_partition_hotspots.py',
                ['-i', hotspot, '-q', reffa, '-L', listing, '-G', graphroot, '-s', refname,
                 '-o', align, '-t', getattr(args, 'align_threads', 0) or args.threads,
                 '--threads-per-job', getattr(args, 'threads_per_job', min(4, args.threads)),
                 '--' + mode, '--header',
                 '--alignment-payload' if alignment_payload else '--no-alignment-payload',
                 *options],
                inputs=[hotspot, reffa, listing, *graph_dependencies], outputs=[align], force=True))
        if not have_align or not have_blocks:
            build('reference-blocks', lambda: runner.script(
                'reference-blocks', 'block_partition_alignments.py',
                ['-i', align, '-G', graphroot, '-L', listing, '-o', blocks, '-j', args.threads],
                inputs=[align, listing, *graph_dependencies], outputs=[blocks], force=True))
        return align, blocks


# Per-sample stages whose results depend only on the assembly and the graph,
# not on the calling reference.
REFERENCE_FREE_STAGES = ("hotspot_search", "query_align", "query_summary", "query_blocks")


def reuse_stage_outputs(source, output, label, stage, runner, graph_inputs, dry_run):
    """Link one reference-free stage's outputs from an earlier run into OUTPUT.

    The earlier run's protocol marker (alignment mode, hotspot settings) must
    equal this run's. Returns True when this stage's outputs are the earlier
    run's files (linked now or by a previous reuse); the caller stops reusing
    later stages of the sample once one stage is computed here instead.
    """
    targets = [Path(path) for path in stage.outputs]
    try:
        sources = [source / target.relative_to(output) for target in targets]
    except ValueError:
        return False
    if not all(path.is_file() for path in sources):
        say(f"{label}: not found in {source}; computing it")
        return False
    if any(target.exists() for target in targets):
        # Already present: still the earlier run's files only if hard-linked.
        return all(target.exists() and os.path.samefile(path, target)
                   for path, target in zip(sources, targets))
    if stage.readiness_marker is not None:
        marker = source / Path(stage.readiness_marker).relative_to(output)
        expected = stage.readiness_protocol or "complete\n"
        if not marker.is_file() or marker.read_text() != expected:
            say(f"{label}: {marker} does not match this run's settings; computing it")
            return False
    if dry_run:
        say(f"Would link {label} outputs from {source}")
        return True
    for path, target in zip(sources, targets):
        target.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.link(path, target)
        except OSError:
            shutil.copy2(path, target)
    runner.adopt(label, stage.command, inputs=stage.inputs, outputs=stage.outputs,
                 graph_inputs=graph_inputs)
    say(f"Linked {label} outputs from {source}")
    return True


def individual_mode(args, runner, graph, output, samples, ref, cohort):
    refname, reffa = ref
    package = graph if (graph / "local_graphs.tsv").is_file() else graph / "summary"
    graphroot = graph / "Graphs" if (graph / "Graphs").is_dir() else graph
    canonical_listing = graph_list_path(graphroot)
    canonical_names = None
    # A summary-only package still needs reconstruction. An existing graph is
    # used as supplied: do not probe or repair individual partition files.
    if (not canonical_listing.is_file() and (package / "local_graphs.tsv").is_file()
            and (graphroot == graph or not (package / "Graphs.list").is_file())):
        reconstructed = runner.work / "reconstructed"
        graphroot = reconstructed / "Graphs"
        canonical_listing = graph_list_path(graphroot)
        say(f"Reconstruct compact graph package into {reconstructed}")
        command = ["-i", package, "-r", reffa, "--reference-haplotype", refname,
                   "-o", reconstructed, "-j", args.threads, "--resume"]
        runner.script("reconstruct", "reconstruct_local_graph_folders.py", command, force=True)
        if args.dry_run:
            if (package / "Graphs.list").is_file():
                canonical_names = partition_names(package / "Graphs.list")
            else:
                with (package / "local_graphs.tsv").open() as handle:
                    canonical_names = list(dict.fromkeys(
                        row["partition"] for row in csv.DictReader(handle, delimiter="\t")))
    elif not canonical_listing.is_file() and (package / "Graphs.list").is_file():
        canonical_listing = package / "Graphs.list"

    if canonical_names is None and canonical_listing.is_file():
        canonical_names = partition_names(canonical_listing)
    listing = absolute(args.graph_list) if args.graph_list else canonical_listing
    names = partition_names(listing) if args.graph_list else canonical_names
    if not names:
        raise ValueError(f"No graph partition list found in {graph}; supply an existing graph list with -L")
    for name in names:
        if not re.fullmatch(r"[A-Za-z0-9_.#-]+", name) or name in {".", ".."}:
            raise ValueError(f"Invalid partition name: {name}")
    if canonical_names and set(names) == set(canonical_names):
        listing, names = canonical_listing, canonical_names

    # The template list and its prebuilt index belong to the same ordered
    # partition list. Selecting a subset requires its own companion files.
    template_listing = template_list_path(
        graph_list_path(graphroot) if listing == canonical_listing else listing)
    if template_listing.is_file() and partition_names(template_listing) != names:
        template_listing = template_listing.with_name(
            template_listing.name.replace('.template.list', '.selected.template.list'))
        if template_listing.is_file() and partition_names(template_listing) != names:
            raise ValueError(f"Template list order does not match {listing}: {template_listing}")
    index = Path(str(template_listing) + ".bin")
    # Track package-level metadata for resume, not hundreds of thousands of
    # partition paths on the shared filesystem.
    graph_dependencies = [listing, template_listing, index, graphroot / "graphs.complete"]
    legacy_graph_dependencies = partition_dependency_paths(graphroot, names)
    searcher = sample_pipeline.prefer_local_executable("KmerSearcher", ROOT)
    align, blocks = individual_reference(
        args, runner, graph, ref, graphroot, listing, index, graph_dependencies,
        names, searcher,
    )
    if args.reference_only:
        say(f"Reference cache ready: {align.parent}")
        return []
    vcfs = []
    # Reference-free calls are reported on the run's alternative loci: the
    # graph's original blocks (merged when touching), not local templates.
    original_intervals = next((path for path in (
        package / "original_intervals.bed", graphroot.parent / "original_intervals.bed",
        package / "local_graphs.tsv") if path.is_file() or (args.dry_run and path.name == "local_graphs.tsv")), None)
    novel_loci = absolute(args.novel_loci) if args.novel_loci else package / "novel_loci.fa"
    loci_options = [*(("--original-intervals", str(original_intervals)) if original_intervals else ()),
                    *(("--novel-loci", str(novel_loci)) if novel_loci.is_file() else ())]
    template_sources = {name: fasta for name, fasta in cohort if fasta.is_file()}
    template_sources.update(samples)
    template_sources[refname] = reffa
    template_list = runner.work / 'template-assemblies.list'
    write_text(template_list, ''.join(f'{n}\t{f}\n' for n, f in template_sources.items()), args.dry_run)
    for number, (name, fasta) in enumerate(samples, 1):
        say(f"Sample {number}/{len(samples)}: {name}")
        options = sample_pipeline.parse_args([
            "--sample", name, "--fasta-query", str(fasta), "--fasta-reference", str(reffa),
            "--reference-sample", refname, "--reference-align", str(align), "--reference-blocks", str(blocks),
            "-G", str(graphroot), "-L", str(listing), "-O", str(output / "samples"),
            "-t", str(args.threads), "--threads-per-job", str(min(4, args.threads)),
            "--format-processes", str(min(16, args.threads)),
            *loci_options,
            *cli_options.forward(args, 'sample')])
        options.kmer_searcher = searcher
        options.template_list = str(template_listing)
        options.fast = args.alignment_mode == "fast"
        options.template_assemblies = str(template_list)
        options.svcutoff = (
            (3 * args.svcutoff) // 5
            if cohort_merge.resolve_mode(args) == 'svonly' else None
        )
        # Preparation is deliberately separate. Use the validated input unchanged.
        prepared = fasta
        options.fasta_query = str(prepared)
        queryhotspot, hotspots = sample_pipeline.build_hotspot_stages(options, prepared)
        options.hotspot_query = str(queryhotspot)
        paths, stages = sample_pipeline.build_stages(options, ROOT)
        # Reuse runs as a chain: after one reference-free stage is computed
        # here, its successors must be computed from it, not linked.
        reusing = bool(args.reuse_alignments)
        for stage in [*hotspots, *stages]:
            if stage.output_text is not None:
                write_text(stage.outputs[0], stage.output_text, args.dry_run)
            else:
                if reusing and stage.name in REFERENCE_FREE_STAGES:
                    reusing = reuse_stage_outputs(absolute(args.reuse_alignments), output, name + "-" + stage.name,
                                                  stage, runner, graph_dependencies, args.dry_run)
                runner.run(name + "-" + stage.name, stage.command,
                           inputs=stage.inputs, outputs=stage.outputs,
                           graph_inputs=graph_dependencies, legacy_graph_inputs=legacy_graph_dependencies)
                if stage.readiness_marker and not args.dry_run:
                    write_text(stage.readiness_marker, stage.readiness_protocol or "complete\n")
        prefix = output / "samples" / name / f"{name}.coverage"
        coverage = ["--vcf", paths.vcf, "--graphcigar", paths.graphcigartoreffix,
                    "--reference-fai", str(reffa) + ".fai", "--query-fai", str(prepared) + ".fai",
                    "--reference-fasta", reffa, "--query-fasta", prepared, "--sample", name,
                    "-o", prefix, "--threads", args.threads]
        if args.satellite_bed:
            coverage += ["--satellite-bed", absolute(args.satellite_bed)]
        runner.script(name + "-coverage", "compare_vcf_coverage.py", coverage,
                      inputs=[paths.vcf, paths.graphcigartoreffix, reffa, prepared,
                              *([absolute(args.satellite_bed)] if args.satellite_bed else [])],
                      outputs=[Path(str(prefix) + suffix) for suffix in (".summary.tsv", ".missing_reference.bed", ".missing_query.bed")])
        vcfs.append(paths.vcf)
    if len(vcfs) > 1 and (args.merge or args.merge_mode is not None):
        vcflist = runner.work / "vcfs.list"
        write_text(vcflist, "".join(str(p) + "\n" for p in vcfs), args.dry_run)
        mode = cohort_merge.resolve_mode(args)
        runner.script("merge", "cohort_vcf_merge.py", ["run", "--" + mode, "-I", vcflist,
                      "-O", output, "--svcutoff", args.svcutoff, "-t", args.threads,
                      *cli_options.forward(args, 'merge')],
                      inputs=[vcflist, *vcfs], outputs=cohort_merge.output_paths(output, mode))
    return vcfs


def fasta_backbone_sample(fasta):
    """Backbone sample of a combined FASTA, as GrvcfGraph infers it: the source=
    sample of the first record that is not an imported alternative (None: none)."""
    try:
        records = [line.split("\t") for line in Path(str(fasta) + ".fai").read_text().splitlines() if line]
    except FileNotFoundError:
        return None
    with open(fasta, "rb") as handle:
        for fields in records:
            offset = int(fields[2])
            start = max(0, offset - 65536)
            handle.seek(start)
            block = handle.read(offset - start).rstrip(b"\r\n")
            header = block[block.rfind(b"\n>") + 2:] if b"\n>" in block else block.lstrip(b">")
            tokens = header.decode(errors="replace").split()
            if "sequence_role=imported_alternative" in tokens:
                continue
            for token in tokens:
                if token.startswith("source="):
                    return token[len("source="):].split(":")[0]
    return None


def gfa_backbone(args, graph_root, ref):
    """The -r FASTA of the GFA export: the graph's combined backbone/catalog FASTA
    when its backbone is the reference the cohort was called against, else that
    reference's own FASTA (its templates are lifted onto it). A cohort called
    against CHM13 on a graph built with HG38 as backbone must not get the
    HG38-based reference_alternatives_novels.fa."""
    combined = graph_root / "inputs" / "reference_alternatives_novels.fa"
    if args.reference or not combined.is_file():
        return ref[1] if args.reference else combined
    sample = fasta_backbone_sample(combined)
    if sample is None or sample == ref[0]:
        return combined
    say(f"GFA backbone: {ref[1]} (the cohort was called against {ref[0]}; "
        f"{combined.name} is built on {sample})")
    return Path(ref[1])


def mc_graph(args, runner, graph, output, cohort, samples, ref):
    """Use the calling backbone and its freshly lifted fallback templates."""
    graph_root = graph.parent if graph.name == "summary" else graph
    fixed = gfa_backbone(args, graph_root, ref)
    templates = (output / 'checkpoints/local_reference_templates.fa' if args.mode == 'graph'
                 else output / 'samples' / samples[0][0] / 'local_reference_templates.fa')
    for fasta in (fixed, templates):
        if not args.dry_run and not fasta.is_file():
            raise ValueError(f"--make-graph requires the backbone/catalog and lifted calling templates: {fasta}")
    # Runs on alternative loci keep the loci that are not a template, lifted,
    # in alternative_loci.fa next to the templates.
    loci = templates.with_name("alternative_loci.fa")
    template_options = ["--local-reference-templates", templates,
                        *(["--local-reference-templates", loci] if loci.is_file() else [])]
    catalog = graph_root / "summary" / "alternatives.fasta"
    if not catalog.is_file() and (graph / "alternatives.fasta").is_file():
        catalog = graph / "alternatives.fasta"
    merge_mode = cohort_merge.resolve_mode(args)
    vcf_inputs = cohort_merge.output_paths(output, merge_mode)
    # The cohort files have no large singleton insertions: the merge publishes
    # them, with the rows nested in them, to cohort.unusesingleton.vcf, which the graph does not include
    # (the GAF walks are told about them below).
    # The C++ exporter (GrvcfGraph) writes the GFA and every sample's GAF in one
    # assembly-free run: bases come from the merged grVCFs and the FASTAs above.
    if merge_mode == 'svonly' or args.insertion_only is not None:
        raise ValueError("--make-graph/--gfa-only export every merged row; --svonly merges "
                         "and --insertion-only are not supported by the C++ exporter")
    # The newest build: install.py's copy or the one compiled in src/.
    tool = max((path for path in (ROOT / "GrvcfGraph", ROOT / "src" / "GrvcfGraph" / "GrvcfGraph")
                if path.is_file() and os.access(path, os.X_OK)), key=lambda path: path.stat().st_mtime, default=None)
    source = ROOT / "src" / "GrvcfGraph" / "GrvcfGraph.cpp"
    if tool is None and not args.dry_run:
        raise ValueError(f"GrvcfGraph is not built: run python install.py, or compile {source}")
    if tool is not None and source.is_file() and source.stat().st_mtime > tool.stat().st_mtime and not args.dry_run:
        raise ValueError(f"{tool} is older than {source}; rebuild it: python install.py, or "
                         f"c++ -O3 -march=x86-64 -mtune=generic -std=c++17 -pthread -o {tool} {source}")
    tool = tool or ROOT / "GrvcfGraph"
    settings = cli_options.values(args, 'gfa')
    unsupported = sorted(set(settings) - {'max_node_length'})
    if unsupported:
        raise ValueError("GFA settings not supported by the C++ exporter: "
                         + ", ".join("--" + name.replace("_", "-") for name in unsupported))
    gaf = output / "gaf"
    command = [tool, "-v", *vcf_inputs, "-r", fixed, "--reference-haplotype", ref[0],
               *template_options, "-o", output / "cohort.gfa", "--gaf", gaf, "-t", args.threads]
    if 'max_node_length' in settings:
        command += ["--max-node-length", settings['max_node_length']]
    # The large singleton insertions are not in the graph: their carriers'
    # GAF records break around them instead of losing the whole run.
    singleton_size = getattr(args, 'large_singleton_size', cohort_merge.LARGE_SINGLETON_SIZE)
    # (a folder merged before the rename holds it under its previous name)
    singletons = cohort_merge.published_large_singleton_path(output, singleton_size) if singleton_size else None
    old = cohort_merge.old_large_singleton_path(output, singleton_size) if singleton_size else None
    if singletons and old.is_file() and not singletons.is_file():
        # Merges before 2026-11-08 left the indel/SNP rows nested in these
        # insertions in cohort.indel.vcf / cohort.snp.vcf, which GrvcfGraph rejects.
        raise ValueError(f"{old} is the old singleton file: move the rows nested in it out of "
                         f"cohort.indel.vcf and cohort.snp.vcf into {singletons.name} "
                         "(largeSingletonFilter -i OLD -c INDEL -l SNP -x NEW), then rerun")
    if singletons and (singletons.is_file() or args.dry_run):
        command += ["--excluded-vcf", singletons]
    if getattr(args, 'gaf_threads', None):
        command += ["--gaf-threads", args.gaf_threads]
    inputs = [*vcf_inputs, fixed, templates, *([loci] if loci.is_file() else []), tool,
              *([singletons] if singletons and singletons.is_file() else [])]
    if args.mode == 'individual':
        for value in args.alternative:
            fasta = absolute(value)
            command += ['-a', fasta]
            inputs += [fasta, Path(str(fasta)+'.fai')]
    if catalog.is_file() or args.mode == "graph":
        command += ["--local-path-fasta", catalog]
        inputs.append(catalog)
    inputs += [Path(str(path) + ".fai") for path in (fixed, templates, catalog)]
    # Each sample's ##pseudoLinearMapping lines: the merge's one headers file
    # (all samples), else the per-sample VCFs' headers (merges without it).
    headers = output / cohort_merge.SAMPLE_HEADERS
    if headers.is_file():
        mapping = [headers]
    else:
        try:
            mapping = cohort_merge.input_paths(output, absolute(args.vcf_list) if args.vcf_list else None)
        except FileNotFoundError:
            if not args.dry_run:
                raise
            mapping = []
    command += ["-s", *mapping]
    inputs += mapping
    if args.slurm:
        wrapper = [sys.executable, ROOT / 'graph_build_snakemake/workflow/scripts/pipeline_inputs.py',
                   'run-slurm', '--cpus', args.threads, '--memory', args.slurm_memory or '64G',
                   '--job-name', 'LinGraph-GFA', '--log-dir', runner.work / 'slurm_logs',
                   '--time', args.slurm_time]
        for option, value in (('--account', args.slurm_account), ('--partition', args.slurm_partition)):
            if value:
                wrapper += [option, value]
        wrapper += ['--sbatch-arg=' + value for value in shlex.split(args.slurm_args)]
        command = [*wrapper, '--', *command]
    # Stage name kept from the former --MC-graph: it names checkpoints/MC-graph.json.
    runner.run('MC-graph', command, inputs=inputs, outputs=[output / 'cohort.gfa', gaf / 'gaf_stats.tsv'])


RECALL_SETTINGS = {'format_processes', 'edge_blackregion', 'max_extension', 'realignment',
                   'resolve_conflicts_by_alignment_score', 'pa_tag', 'separate_adjacent_indels',
                   'seqcompress', 'locus_dup_as_insert'}


def recall_settings(args):
    return {key: value for key, value in cli_options.values(args, 'call').items()
            if key in RECALL_SETTINGS}


def workflow_slurm_options(args, workflow):
    """Slurm options for a workflow launcher. Run-once stages get -t CPUs and
    --slurm-memory; per-sample, per-batch and per-chromosome jobs keep their own sizes."""
    if not args.slurm:
        return []
    options = ["--slurm", "--slurm-jobs", str(args.slurm_jobs or 20),
               "--slurm-time", args.slurm_time]
    if workflow == "call":
        options += ["--once-cpus", str(args.threads)]
        options += ["--once-memory", args.slurm_memory] if args.slurm_memory else []
    else:
        # Novel-locus discovery is the graph build's run-once Slurm stage.
        options += ["--novel-slurm-cpus", str(args.threads)]
        options += ["--novel-slurm-memory", args.slurm_memory] if args.slurm_memory else []
    extra = shlex.split(args.slurm_args)
    for flag, value in (("--slurm-account", args.slurm_account),
                        ("--slurm-partition", args.slurm_partition),
                        ("--slurm-args", shlex.join(extra))):
        if value:
            options.append(flag + "=" + value)
    return options


def submit(args, argv, label=None):
    output = absolute(args.output)
    work = output / "lingraph"
    # Exact option tokens are removed; values and paths are never shell-expanded.
    child = []
    tokens = iter(argv)
    for token in tokens:
        if token in {"--slurm", "-slurm"}:
            continue
        if token in {"--slurm-args", "--slurm-jobs"}:
            next(tokens)
            continue
        if token.startswith(("--slurm-args=", "--slurm-jobs=")):
            continue
        child.append(token)
    command = [sys.executable, str(ROOT / "LinGraph.py"), *child]
    script = work / (f"run.{label}.slurm.sh" if label else "run.slurm.sh")
    content = "#!/bin/bash\nset -euo pipefail\ncd " + shlex.quote(str(Path.cwd())) + "\nexec " + shlex.join(command) + "\n"
    write_text(script, content, args.dry_run)
    submit_command = ["sbatch", "--wait", "--parsable", f"--job-name=LinGraph{'-' + label if label else ''}",
                      "--nodes=1", "--ntasks=1",
                      f"--cpus-per-task={args.threads}", f"--mem={args.slurm_memory or '64G'}", f"--time={args.slurm_time}",
                      "--output=" + str(work / "slurm-%j.log")]
    if args.slurm_account:
        submit_command += ["--account=" + args.slurm_account]
    if args.slurm_partition:
        submit_command += ["--partition=" + args.slurm_partition]
    submit_command += shlex.split(args.slurm_args)
    submit_command.append(str(script))
    say("SLURM allocation: " + shlex.join(submit_command))
    if args.dry_run:
        print(content)
        return 0
    say(f"Waiting for the job; live pipeline output will be in {work}/slurm-JOBID.log")
    return subprocess.call(submit_command)


def needs_reconstruction(graph):
    """Whether individual mode will first reconstruct this graph package."""
    package = graph if (graph / "local_graphs.tsv").is_file() else graph / "summary"
    graphroot = graph / "Graphs" if (graph / "Graphs").is_dir() else graph
    return (not graph_list_path(graphroot).is_file() and (package / "local_graphs.tsv").is_file()
            and (graphroot == graph or not (package / "Graphs.list").is_file()))


def submit_per_sample(args, argv, samples, graph):
    """Individual calling with SLURM: one allocation per haplotype, at most
    --slurm-jobs at a time, each writing its own samples/NAME/ in the same
    output; then, with --merge, one allocation that reuses them and merges."""
    from concurrent.futures import ThreadPoolExecutor
    base, tokens = [], iter(argv)
    for token in tokens:
        if token in {"-I", "--input-list"}:
            next(tokens)
            continue
        if token.startswith("--input-list="):
            continue
        base.append(token)

    def call(item):
        name, fasta = item
        return submit(args, [*base, "-i", str(fasta), "--sample", name], label=name)

    pending = list(samples)
    if needs_reconstruction(graph):
        # The graph is rebuilt once, by the first haplotype's job.
        first = pending.pop(0)
        if call(first):
            raise RuntimeError(f"individual calling failed for {first[0]}; see {absolute(args.output)}/lingraph/slurm-*.log")
    with ThreadPoolExecutor(max_workers=max(1, args.slurm_jobs or 20)) as pool:
        codes = list(pool.map(call, pending))
    failed = [name for (name, _fasta), code in zip(pending, codes) if code]
    if failed:
        raise RuntimeError("individual calling failed for " + ", ".join(failed)
                           + f"; rerun to resume; see {absolute(args.output)}/lingraph/slurm-*.log")
    if args.merge or args.merge_mode is not None:
        return submit(args, argv, label="merge")
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == 'prepare':
        return subprocess.call([sys.executable, str(ROOT / 'tools/prepare_assemblies.py'), *argv[1:]])
    if argv and argv[0] == 'blockindex':
        return subprocess.call([sys.executable, str(ROOT / 'blockindex.py'), *argv[1:]])
    if argv and argv[0] == 'horalign':
        return subprocess.call([sys.executable, str(ROOT / 'horalign.py'), *argv[1:]])
    p = parser(show_advanced="--help-all" in argv)
    args = p.parse_args(argv)
    construct_only = bool(getattr(args, 'construct_only', False))
    if args.mode == 'graph':
        if construct_only:
            if args.mc_graph:
                p.error("--construct-only cannot be combined with --make-graph; GFA export requires variant calling")
            call_settings = cli_options.values(args, 'call')
            for flag in ('no_merge_realignment', 'no_shift'):
                if not call_settings.get(flag):
                    call_settings.pop(flag, None)
            if args.graph_list or args.snakemake_args or call_settings.keys() - cli_options.values(args, 'build').keys():
                p.error("calling-only settings cannot be used with --construct-only")
            if not args.output:
                args.output = args.graph
        elif not args.output:
            p.error("graph requires -O/--output unless --construct-only is supplied")
    if args.unlock is not None:
        if args.mode is not None:
            p.error("--unlock is a standalone command; omit graph/individual and run options")
        return unlock_workflows(args.unlock, args.dry_run)
    if args.mode is None:
        p.error("choose blockindex, horalign, graph or individual, or use --unlock")
    if args.mode in {'prepare', 'blockindex', 'horalign'}:
        p.error(f'put options after the command: LinGraph.py {args.mode} --help')
    if getattr(args, 'dag_dry_run', False):
        if args.merge_only or args.recall_only or args.gfa_only:
            p.error("partial runs do not use Snakemake; use --dry-run")
        args.dry_run = True
        if not graph_complete(absolute(args.graph)):
            p.error("--dag-dry-run requires an existing completed graph; use --dry-run to preview a new build")
    try:
        extra_snakemake = shlex.split(getattr(args, 'snakemake_args', ''))
    except ValueError as error:
        p.error(f"invalid --snakemake-args: {error}")
    if any(option.split('=', 1)[0] in {'--unlock', '--dry-run', '-n'} for option in extra_snakemake):
        p.error("use LinGraph --unlock or --dag-dry-run instead of passing them in --snakemake-args")
    try:
        args.slurm_args = shlex.join(shlex.split(args.slurm_args))
    except ValueError as error:
        p.error(f"invalid --slurm-args: {error}")
    if (args.slurm_args or getattr(args, 'slurm_jobs', None) is not None) and not args.slurm:
        p.error("--slurm-args and --slurm-jobs require --slurm")
    if getattr(args, 'slurm_jobs', None) is not None and args.slurm_jobs < 1:
        p.error("--slurm-jobs must be positive")
    partial = args.merge_only or getattr(args, 'recall_only', False) or args.gfa_only
    if partial and getattr(args, 'reference_caches', None):
        p.error('--reference-caches applies to individual calling, not merge/export-only runs')
    if getattr(args, 'static_block', False) and (
        args.find_novel_loci is not None or getattr(args, 'annotate_novels', False)
    ):
        p.error("--static-block cannot be combined with --find-novel-loci or --annotate-novels")
    if getattr(args, 'slurm_jobs', None) is not None and partial:
        p.error("--slurm-jobs controls the full graph workflow; partial runs use one allocation")
    if partial and (args.alignment_mode is not None or extra_snakemake):
        p.error("alignment modes and --snakemake-args apply to full runs, not partial stages")
    if partial and any(getattr(args, name, None) for name in ('bed', 'bed_grouped', 'find_novel_loci', 'graph_list')):
        p.error("construction inputs and partition selection apply to full runs, not partial stages")
    if partial:
        settings = cli_options.values(args, 'call' if args.mode == 'graph' else 'sample')
        if args.mode == 'graph':
            settings.update(cli_options.values(args, 'build'))
        # LinGraph's own --no-merge-realignment/--no-shift flags are always
        # present; only an explicit one is a setting, and it belongs to merging.
        for flag in ('no_merge_realignment', 'no_shift'):
            if not settings.get(flag):
                settings.pop(flag, None)
        allowed = (set(cli_options.values(args, 'merge')) | {'no_merge_realignment', 'no_shift'}
                   if not args.gfa_only else set())
        if getattr(args, 'recall_only', False):
            allowed |= RECALL_SETTINGS | {'samples'}
        unused = sorted(set(settings) - allowed)
        if unused:
            p.error("these settings require a different stage: " + ', '.join('--' + name.replace('_', '-') for name in unused))
    if args.vcf_list and not args.merge_only:
        p.error("--vcf-list requires --merge-only")
    if args.gfa_only:
        args.mc_graph = True
    if getattr(args, 'gaf_threads', None) is not None:
        if not args.mc_graph:
            p.error("--gaf-threads requires --make-graph or --gfa-only")
        if args.gaf_threads < 1:
            p.error("--gaf-threads must be positive")
    if args.alignment_mode == 'rigorous' and getattr(args, 'skip_blastn', False):
        p.error("--rigorous requires both aligners and cannot be combined with --skip-blastn")
    if (cli_options.values(args, 'gfa') or args.insertion_only is not None) and not args.mc_graph:
        p.error("GFA export settings require --make-graph")
    cli_options.merge_settings(args)
    if args.threads < 1:
        p.error("--threads must be positive")
    if args.svcutoff < 1 or (args.insertion_only is not None and args.insertion_only < 0):
        p.error("--svcutoff must be positive and --insertion-only nonnegative")
    if args.mode == "graph" and args.threads < 4 and not partial:
        p.error("graph mode requires at least 4 threads (existing graph-builder requirement)")
    graph, output = absolute(args.graph), absolute(args.output)
    if (graph == output or graph in output.parents or output in graph.parents) and not (construct_only and graph == output):
        p.error("-G and -O must be separate, non-nested directories")
    if getattr(args, 'recall_only', False):
        if args.slurm:
            return submit(args, argv)
        from cohort_vcf_recall import run as recall
        from cohort_call_snakemake.run_cohort_call_pipeline import read_sample_selection
        recall(output, cohort_merge.resolve_mode(args), graph=graph, reference=args.reference,
               assembly_list=args.input_list, processes=args.threads, cutoff=args.svcutoff,
               samples=read_sample_selection(args.samples) if getattr(args, 'samples', '') else None,
               caller_settings=recall_settings(args), merge_settings=cli_options.merge_settings(args),
               dry_run=args.dry_run)
        if not args.mc_graph:
            return 0
    if args.merge_only:
        if args.slurm:
            return submit(args, argv)
        cohort_merge.run(output, cohort_merge.resolve_mode(args),
                         listing=absolute(args.vcf_list) if args.vcf_list else None,
                         cutoff=args.svcutoff, dry_run=args.dry_run,
                         exact=cohort_merge.resolve_exact(args),
                         realignment=cohort_merge.resolve_realignment(args),
                         shift=cohort_merge.resolve_shift(args),
                         **cli_options.merge_settings(args))
        if not args.mc_graph:
            return 0
    if args.gfa_only and args.slurm:
        return submit(args, argv)
    if args.mode == "individual" and args.reuse_alignments and not absolute(args.reuse_alignments).is_dir():
        p.error(f"--reuse-alignments folder not found: {args.reuse_alignments}")
    if args.mode == "individual" and args.reference_only:
        if args.input or args.input_list:
            p.error("--reference-only builds a reference cache; omit -i/-I")
        if not args.reference:
            p.error("--reference-only requires -r reference.fa")
    if args.mode == "individual":
        if not (args.input or args.input_list or args.reference_only) and not partial:
            p.error("individual calling requires -i/--input or -I/--input-list")
        if not graph.is_dir():
            p.error("individual mode requires an existing graph directory or compact summary directory")
        if bool(args.input) != bool(args.sample):
            p.error("-i and --sample must be used together")
        if args.sample and not SAMPLE.fullmatch(args.sample):
            p.error("--sample must have the form SAMPLE_h1")
    else:
        if args.bed_grouped and not args.bed:
            p.error("--bed-grouped requires -b BED")
        if len(args.alternative) > 1:
            p.error("graph construction accepts one --alternative FASTA")
    for filename in [args.graph_list, *args.alternative, getattr(args, "bed", None), getattr(args, "satellite_bed", None)]:
        if filename and not absolute(filename).is_file():
            p.error(f"Input file not found: {filename}")
    saved = graph / "inputs" / "query_paths.normalized.txt"
    if graph.name == "summary" and not saved.is_file():
        saved = graph.parent / "inputs" / "query_paths.normalized.txt"
    if getattr(args, "graph_assemblies", None):
        saved = absolute(args.graph_assemblies)
        if not saved.is_file():
            p.error(f"Graph assembly list not found: {saved}")
    # Saved build-cohort paths are provenance in individual mode. A distributed
    # summary must work after those source assemblies have been removed.
    cohort = read_samples(saved, legacy=True, validate=False) if saved.is_file() else []
    # Copies prepared by an earlier --force-prepare run are deleted when it
    # finishes; its saved lists then point at their inputs again.
    cohort = restore_prepared_inputs(cohort, read_prepared_map(
        prepared_map_path(output), saved.parent / "prepared_inputs.tsv"))
    if args.mode != 'individual':
        for _name, fasta in cohort:
            check_fasta(fasta)
    if args.input_list:
        samples = read_samples(absolute(args.input_list))
    elif args.mode == "individual" and args.input:
        fasta = absolute(args.input)
        check_fasta(fasta)
        samples = [(args.sample, fasta)]
    elif args.mode == "individual" and args.reference_only:
        samples = []
    else:
        samples = cohort
    if not samples and not (args.mode == "individual" and args.reference_only):
        p.error("Supply -I cohort.list to build or resume this graph")
    ref = reference(args, cohort, samples)
    checked_samples = samples
    if args.mode == 'graph' and getattr(args, 'samples', ''):
        from cohort_call_snakemake.run_cohort_call_pipeline import read_sample_selection
        selected = read_sample_selection(args.samples)
        if not selected:
            p.error('--samples must select at least one sample')
        if len(set(selected)) != len(selected):
            p.error('--samples contains duplicate names')
        unknown = set(selected) - {ref[0], *(name for name, _fasta in samples)}
        if unknown:
            p.error('--samples contains names absent from the cohort: ' + ', '.join(sorted(unknown)))
        checked_samples = [(name, fasta) for name, fasta in samples if name in selected]
    checked = set()
    pending = []
    # Saved graph sources may use legacy contig names. Only assemblies being
    # called and the chosen reference must satisfy the new-input convention.
    for name, fasta in [*checked_samples, ref]:
        if (name, fasta) not in checked:
            try:
                check_prepared(name, fasta, preserve_contigs=(
                    construct_only and len({(n, f) for n, f in [*samples, ref]}) == 1
                ))
            except NeedsPreparation as problem:
                print(f"[LinGraph] WARNING: {problem}" + (
                          f"\n  A fixed copy is prepared in {output / PREPARED_FOLDER / name} "
                          "and used instead; the input is not modified."
                          if args.force_prepare else ""), file=sys.stderr, flush=True)
                pending.append((name, fasta))
            checked.add((name, fasta))
    if pending and not args.force_prepare:
        commands = "\n".join(
            "  " + shlex.join([sys.executable, str(ROOT / "LinGraph.py"), "prepare", "-i", str(fasta),
                               "--name", name, "-O", f"prepared_assemblies/{name}", "--contignamefix"])
            for name, fasta in pending)
        raise ValueError(
            f"{len(pending)} assemblies are not ready (see the warnings above): "
            + ", ".join(name for name, _fasta in pending) + ".\n"
            "Contig names must start with the assembly's SAMPLE#HAPLOTYPE# prefix (e.g. "
            "HG002#1#chr1) so that contig names from different assemblies can never "
            "collide (two assemblies both naming a contig chr1).\n"
            "Fix their format yourself, for example (soft-masks only unmasked assemblies, "
            "prefixes contig names, indexes):\n" + commands + "\n"
            "then point your assembly list at the prepared FASTAs "
            "(each listed in prepared_assemblies/NAME/query_paths.prepared.txt).\n"
            "Or rerun with --force-prepare to have LinGraph prepare copies in "
            f"{output / PREPARED_FOLDER}. Warning: --force-prepare duplicates every one of "
            "those assemblies on disk (whole FASTAs plus indexes) and can fill the drive; "
            "the copies are removed when the run finishes.")
    # A SLURM individual run prepares inside its job (the job reruns LinGraph).
    prepared = ({} if not pending or (args.slurm and args.mode == "individual")
                else prepare_assemblies(args, output, pending,
                                        graph if args.mode == "graph" else None))
    if pending and args.dry_run and not (args.slurm and args.mode == "individual"):
        say("Plan stops here: the rest of the plan needs the prepared copies listed above.")
        return 0
    if prepared:
        def use_prepared(rows):
            return [(name, prepared.get((name, fasta), fasta)) for name, fasta in rows]
        samples, checked_samples, cohort = (
            use_prepared(samples), use_prepared(checked_samples), use_prepared(cohort))
        ref = use_prepared([ref])[0]
    for alternative in args.alternative:
        fasta = absolute(alternative)
        check_fasta(fasta)
        if not Path(str(fasta) + ".fai").is_file():
            raise ValueError(f"Missing adjacent index {fasta}.fai; index the alternative FASTA separately before running LinGraph")
    say(f"Preparation checks passed for {len(checked)} assemblies (first sequence, adjacent index and contig-name collisions)")
    if args.slurm and args.mode == "individual":
        if len(samples) > 1:
            return submit_per_sample(args, argv, samples, graph)
        return submit(args, argv)
    runner = Runner(args)
    if not args.dry_run:
        # Finished temporary trees go to OUTPUT/garbage and are deleted in the
        # background; graph building sends its own to GRAPH/garbage.
        garbage.sweep(garbage.use_garbage(output / "garbage"))
    say(f"Mode: {args.mode}; samples: {len(samples)}; reference: {ref[0]}; CPUs: {args.threads}; execution: {'SLURM workflow jobs' if args.slurm else 'local'}")
    say(f"Graph: {graph}\nOutput: {output}")
    write_text(runner.work / "run.json", json.dumps({"arguments": vars(args), "reference": [ref[0], str(ref[1])],
               "samples": [[n, str(f)] for n, f in samples]}, indent=2) + "\n", args.dry_run)
    if partial:
        vcfs = []
    elif args.mode == "graph":
        vcfs = graph_mode(args, runner, graph, output, samples, ref)
    else:
        vcfs = individual_mode(args, runner, graph, output, samples, ref, cohort)
    if args.mc_graph:
        mc_graph(args, runner, graph, output, cohort, samples, ref)
    if getattr(args, 'dag_dry_run', False):
        say('DAG preview complete; no workflow jobs were executed.')
    else:
        say("Plan complete; no commands were executed." if args.dry_run else "Complete.")
        if (output / PREPARED_FOLDER).is_dir() and not args.dry_run:
            # The prepared copies serve this run only (a failed run keeps them
            # so its resume reuses them). Only this run's assemblies: parallel
            # haplotype jobs share the output folder.
            for name in sorted({name for name, _fasta in [*checked_samples, ref]}):
                if (output / PREPARED_FOLDER / name).is_dir():
                    garbage.discard(output / PREPARED_FOLDER / name, ignore_errors=True)
                    say(f"Removed prepared assembly: {output / PREPARED_FOLDER / name}")
            try:
                (output / PREPARED_FOLDER).rmdir()
            except OSError:
                pass
    for path in vcfs:
        say(f"Sample VCF: {path}")
    if not construct_only and (args.mode == "graph" or partial or len(vcfs) > 1) and (
            args.mode == "graph" or args.merge or args.mc_graph or args.merge_mode is not None):
        for path in cohort_merge.output_paths(output, cohort_merge.resolve_mode(args)):
            say(f"Merged VCF: {path}")
        size = getattr(args, 'large_singleton_size', cohort_merge.LARGE_SINGLETON_SIZE)
        singletons = cohort_merge.published_large_singleton_path(output, size) if size else None
        if singletons and singletons.is_file():
            say(f"Large singleton insertions and the rows nested in them (not in the cohort files or the graph): {singletons}")
    if args.mc_graph:
        say(f"GFA: {output / 'cohort.gfa'} (including the links the sample walks add)")
        say(f"GAF: {output}/gaf/SAMPLE.gaf (summary: {output}/gaf/gaf_stats.tsv)")
    if args.mode == "individual" and not args.reference_only:
        say(f"Coverage: {output}/samples/NAME/NAME.coverage.summary.tsv (plus missing-region BEDs)")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, RuntimeError) as error:
        print(f"[LinGraph] ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
    except KeyboardInterrupt:
        print("[LinGraph] Interrupted; repeat the command to resume.", file=sys.stderr)
        raise SystemExit(130)
