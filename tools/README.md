# LinGraph utilities

Trio benchmarking scripts are in [`benchmark/`](../benchmark/README.md), with
separate guides for QuickTriocheck and the Truvari wrapper.

## Prepare assembly FASTAs

Use `prepare_assemblies.py` for soft masking, optional contig-name fixing,
and indexing. It writes prepared copies in a separate output directory:

```bash
python tools/prepare_assemblies.py \
  -i assembly.fa --name HG002_h1 \
  -O prepared_assemblies --contignamefix
```

For name fixing alone, the `-n` value can use either assembly-list notation
(`HG002_h1`) or FASTA-prefix notation (`HG002#1`). The output defaults to a
new sibling FASTA, so the source is preserved:

```bash
python tools/namecontigsfix.py \
  -i assembly.fa -n HG002_h1
samtools faidx assembly.namefixed.fa
```

Use `assembly.namefixed.fa` in the assembly list. Pass `-o output.fa` to
choose another output path. The resulting contig IDs begin with
`HG002#1#` (for example, `HG002#1#chr1`).

Keep native contig names for `CHM13_h1` and `HG38_h1`; omit name fixing for
those references. LinGraph and the standalone sample caller check inputs
without modifying assemblies or indexes and stop with a preparation command
when the checks fail. See [assembly preparation](assembly_preparation.md)
for batch preparation, masking options, and dependencies.

## Merge individual grVCFs

`tools/merge_grvcfs.py` runs only LinGraph's merge step on per-sample grVCFs
and writes `cohort.sv.vcf`, `cohort.indel.vcf`, `cohort.snp.vcf` and
`cohort.samples.headers.gz` to the output folder:

```bash
python tools/merge_grvcfs.py -I vcfs.list -O merged -t 16
```

The merge runs as stages, each its own process: SV scan, SV merge per
chromosome, SV concat, SNP prepare, SNP merge per chromosome, SNP concat and
publish. Without `--slurm` they run locally one after another (chromosomes one
at a time, `-t` workers). With `--slurm` each stage is a Slurm job: run-once
stages get `-t` CPUs and `--slurm-memory` (default 64G below 100 input grVCFs,
128G from 100 on), and chromosome stages run as up to `--slurm-jobs` (default
20) jobs at once, sized like the pipeline (SV: min(16, `-t`) CPUs and 32G below
100 input grVCFs or 64G from 100 on, chr1 doubled; SNP: 32 CPUs, 64G). Finished stages and chromosomes are recorded,
so repeating a failed command reruns only what did not finish. Both modes write
the same files as the single-process merge.

```bash
python tools/merge_grvcfs.py -I vcfs.list -O merged -t 32 --slurm --slurm-jobs 20 \
    --slurm-account ACCOUNT --slurm-partition PARTITION
```

By default it writes the CIGAR version: each sample keeps its own breakpoint
(`TEMPLATEOFFSET`), size and alignment to its row's representative. With
`--exact query_paths.txt --reference-fasta reference.fa` members are realigned
against their assemblies and moved onto the representative's breakpoint;
their other bases become nested, `_F` and `_S` rows. A
`##graphvcfmergeVersion=cigar|exact` header line records which one a file is.

`cohort.samples.headers.gz` keeps every sample's `##referenceCoverage` and
`##pseudoLinearMapping` lines, which merged headers drop. The converter below
needs it to give split samples their coverage.

## Split merged grVCFs, or convert between exact and CIGAR

`tools/convert_merged_grvcf.py split` turns merged grVCFs of either version
back into one grVCF per sample; `to-cigar` turns an exact merge into a CIGAR
merge (split, then merge again without realignment); `to-exact` turns a CIGAR
merge into an exact merge (split, then merge again with `--exact`). Give all
three merged files of the cohort and the merge's reference FASTA:

```bash
python tools/convert_merged_grvcf.py split \
  -v merged/cohort.sv.vcf merged/cohort.indel.vcf merged/cohort.snp.vcf \
  -r reference.fa -o individual
python tools/convert_merged_grvcf.py to-cigar \
  -v merged/cohort.sv.vcf merged/cohort.indel.vcf merged/cohort.snp.vcf \
  -r reference.fa -O merged_cigar -t 16
python tools/convert_merged_grvcf.py to-exact \
  -v merged_cigar/cohort.sv.vcf merged_cigar/cohort.indel.vcf merged_cigar/cohort.snp.vcf \
  -r reference.fa -q query_paths.txt \
  --reference-fasta reference.fa --reference-fasta local_reference_templates.fa \
  -O merged_exact -t 16
```

`to-exact` needs the samples' assemblies (`-q`, `NAME FASTA [FAI]` per line)
and the exact merge's reference FASTAs (`--reference-fasta`, default `-r`;
add the local reference templates when the cohort used them).
`--no-realignment` merges exactly without realigning shifted members; other
`merge_grvcfs.py` options (`--slurm`, ...) are passed through. Realignment
can write some rows differently from a direct exact merge of the original
grVCFs (for example which base an insertion row's representative carries);
the samples' alleles are the same.

To add samples to a cohort: split it (or convert it to CIGAR first), then
merge the split files and the new samples' grVCFs with `merge_grvcfs.py`.

- Each call is rebuilt from its row, the nested rows the sample carries and
  its insertion SNPs. From an exact merge, a row, its `_F` pieces and the
  sample's SNPs between them become one call again; `_S` rows stay separate.
- Rebuilt samples reconstruct their assemblies exactly
  (`tools/check_vcf_lossless.py`). Split rows keep their merged row
  IDs, so merging them again keeps the row names.
- An exact merge keeps no sample breakpoint inside repeated bases. A rebuilt
  insertion takes the equivalent placement that best matches its row's
  representative; a deletion may come back at another equivalent position.
- Files written before the version line existed need `--input-version`.
- Without `cohort.samples.headers.gz` (pass another path with
  `--sample-headers`) the tool warns: the split files then have no coverage,
  so re-merged samples are `.` instead of `0` outside their own calls, and an
  `--exact` merge cannot place them.

## Convert grVCF to standard VCF

`tools/grvcf_to_vcf.py` exports a plain VCF in one streaming pass, without
reading a reference FASTA. Convert one file at a time:

```bash
python3 tools/grvcf_to_vcf.py \
  -i cohort_calls/cohort.sv.vcf \
  -o cohort_calls/cohort.sv.standard.vcf
```

Repeat for the indel and SNP files. Plain and gzip-compressed inputs are
accepted. The converter:

- Removes nested records on `I_`, `D_`, `SUB_`, or `DUP_` parents (`INS_`/`DEL_`
  in older runs), and
  records at `POS=0`, which lack a VCF anchor base.
- Converts `<INS>` with plain `INFO/SEQ` into explicit bases (`ALT=REF+SEQ`).
  Other symbolic alleles, including insertions with graph-encoded sequence,
  remain symbolic; it does not decode them during this export.
- Preserves record order, IDs, REF, QUAL, FILTER, sample names, and GT values.
  INFO retains only `SVTYPE`, `END`, `SVLEN`, and `NSUP`; FORMAT retains GT.
- Does not validate against a reference, normalize or sort alleles, calculate
  allele frequencies, or produce an unplaced-record sidecar. Non-nested
  alternative-locus coordinates remain in their original coordinate system.

This is a representative-allele export, **not a lossless assembly export**.
Keep the original grVCF and its dependencies for nested variation and graph
construction. Check the reported `written`, `nested_removed`, and
`position_zero_removed` counts before using the output downstream.

Use `.vcf.gz` output for BGZF compression (requires `bgzip`); the converter
does not create an index. `--force` replaces an existing output. The legacy
`-r` option is accepted but ignored; `-a` and `--normalize` are not supported.
Run `python3 tools/grvcf_to_vcf.py --help` for supported options.

## Rename reference chromosomes in a VCF

`tools/vcf_chromfix.py` renames reference contigs in LinGraph grVCFs and
plain VCFs. Choose exactly one mode:

```bash
# CHM13 RefSeq accessions NC_060925.1..NC_060948.1 -> chr1..chr22, chrX, chrY
python3 tools/vcf_chromfix.py -i calls.vcf.gz -o calls.chr.vcf.gz --CHM13fix
# Drop everything up to the last '#': HG19#1#chr1 -> chr1
python3 tools/vcf_chromfix.py -i calls.vcf -o calls.chr.vcf --noprefix
# Drop only this leading text; other names stay unchanged
python3 tools/vcf_chromfix.py -i calls.vcf -o calls.chr.vcf --noprefix 'HG19#1#'
# Two-column table (tab or whitespace): column 1 -> column 2
python3 tools/vcf_chromfix.py -i calls.vcf -o calls.chr.vcf --fixtable names.tsv
```

Plain and gzip-compressed inputs are accepted. An output ending in `.gz` is
gzip, not BGZF; run `bgzip` on a plain output if it needs a tabix index.
Names that the chosen mode does not match stay unchanged. The tool:

- Renames the CHROM column and `##contig` IDs.
- Applies the same renames to the reference-contig fields of LinGraph headers:
  `##alternativeLocus` ID, `##referenceCoverage` Chrom, and the
  `##pseudoLinearMapping` Reference path. In these headers, it renames only
  names declared by `##contig`, so sample source paths (`Query`,
  `SourceContig`, and alt-layer `Reference`) stay unchanged.
- Leaves nested rows (CHROM = parent ID `I_`/`D_`/`SUB_`/`DUP_`, or
  `INS_`/`DEL_` in older runs) and
  record IDs unchanged, so nested rows still point to their parents.
- Drops a `##contig` line whose renamed ID repeats an earlier one, with a
  warning.

## Count INS/DEL SVs

`tools/count_sv.sh` counts insertions and deletions of at least 50 bp
(`-m MIN` changes the threshold) in plain or gzip-compressed VCFs:

```bash
bash tools/count_sv.sh NA19240_h1/NA19240_h1.vcf NA19240_h2/NA19240_h2.vcf
```

Columns are exclusive: `INS_only` and `DEL_only` have one part at or above
the threshold, `both` has an inserted and a deleted part at or above it, and
`total = INS_only + DEL_only + 2*both`. Deleted size is
`|SVLEN|` for DEL and `END - POS` otherwise; inserted size is `SVLEN` for INS
and the length of a plain `INFO/SEQ` (or `SVINSSEQ`) otherwise. Records
without `SVLEN` use explicit REF/ALT lengths. Nested grVCF rows are skipped.

## Count merged variants per nesting level

`tools/count_variants_by_level.py` counts the rows of a cohort merge
(`cohort.{sv,indel,snp}.vcf`, plain or gzip) per nesting level and category
(`INS`, `DEL`, `indel_INS`, `indel_DEL`, `SNP`):

```bash
python tools/count_variants_by_level.py MERGE_OUTPUT -o levels.tsv
```

Level 0 rows sit on a reference chromosome; a row whose CHROM is another
row's ID (nested row or insertion SNP) is one level deeper than that row.
SV/indel rows of at least `-m` bp (default 20, the merge `--svcutoff`, by
`MAXSIZE`, else `|SVLEN|`) are `INS`/`DEL`, smaller ones `indel_INS`/`indel_DEL`.
The `<category>_bp` columns add up those sizes (the representative's inserted
or deleted bases); each SNP counts 1 bp.
Only columns 1, 3 and 8 are read (through `cut`), so wide cohorts stay fast.

## Merge time at growing cohort sizes

`tools/merge_timecost.py` reruns the merge on subsets of a cohort's grVCFs
(regex on the grVCF paths in `COHORT/inputs/mergevcf.list` and on their
samples' lines, name and assembly FASTA, in
`COHORT/inputs/query_paths.normalized.txt`), one experiment after
another, each as `tools/merge_grvcfs.py --slurm` with its default job
resources, and records the wall time of each run and each merge phase.
Default experiments: `trio` (`NA192`, 6 haplotypes), `panarabic`
(`KSA|Japan`, 28), `hgsvc3` (`hgsvc3`, 122), `hprc2` (`HPRC2`, 464), `all`
(1152); a selection with another count stops before anything runs
(`--allow-count-mismatch`, or `--experiment NAME:REGEX:COUNT` to replace them).

```bash
nohup python tools/merge_timecost.py start -C cohort_calls -O timecost -t 32 \
    --slurm-account mchaisso_100 --slurm-partition qcb > timecost.log 2>&1 &
python tools/merge_timecost.py summary -O timecost
```

`--exact` by default (`--mode cigar` for the CIGAR version), with the cohort's
query paths cut to the selected samples. `TIMECOST/NAME/` holds `merge.log`
(merge messages with elapsed time), `phases.tsv` (plan, sv-scan, snp-prepare,
chrom = all chromosome jobs, sv-concat, snp-concat, publish), `jobs.tsv`
(each Slurm job's run time, CPUs and queue wait from `sacct`), `timecost.json`
and the merge output in `merge/` (Slurm logs in `merge/slurm_logs/`);
`TIMECOST/summary.tsv` has one line per experiment. `wall_h` runs from start
to end, queue waiting included; the added-up times leave waiting out:
`job_h` (sum of job run times), `core_h` (run time x CPUs) and `queue_h`
(sum of waits), also per phase. `summary -O TIMECOST --refresh` asks `sacct`
again (e.g. if accounting lagged).

For an earlier run (e.g. the cohort pipeline's own merge), `usage` adds up
the `merge-*` jobs whose logs are in its `slurm_logs/` folder (job IDs from
the `NAME-JOBID.out/.err` names), per phase, and writes one row per job:

```bash
python tools/merge_timecost.py usage cohort_calls/slurm_logs -o old_merge.tsv
```

`history` rebuilds each experiment's totals from `sacct` alone (reruns delete
earlier folders): jobs are assigned to experiments by the folder in their
submit line, split into attempts at each `merge-sv-scan`, and only the latest
complete attempt (its `merge-publish` COMPLETED) is counted, else the latest
one, marked incomplete:

```bash
python tools/merge_timecost.py history -O timecost -S 2026-10-09
``` Repeating the command skips finished experiments and reruns failed or
interrupted ones from scratch; `--force` reruns every experiment.

## Run time of each pipeline step

`tools/slurm_step_times.py` reads a run's `slurm_logs/` (job IDs from the
`NAME-JOBID.out/.err` names) and `sacct`, and adds up each step's jobs
(`match`, `extract-samples`, `lift`, `gcigar`, `gapfill`, `vcf`, the merge
steps, ...). A unit (one sample, batch, once-step, or merge chromosome) run
more than once counts only its latest COMPLETED job; failed, cancelled,
timed-out and out-of-memory attempts are skipped (`skipped_attempts`):

```bash
python tools/slurm_step_times.py graph cohort_calls -o pipeline_steps.tsv
```

Steps are grouped into stages with subtotals: `1-preprocessing` (prepare =
`LinGraph-prepare-*`, match, extract-samples, local-templates,
lift-local-templates, alternative-loci), `2-alignment` (graph build:
kmersearch, minset, discover-novel-loci), `3-linearization` (lift, gcigar,
gapfill, vcf), `4-merge` (merge-*); `--group STEP=STAGE` moves a step, unknown
steps go to `other`. Each RUN's `slurm_logs/` and `lingraph/slurm_logs/` are
read. Steps run on the launching node (not Slurm jobs) are not counted.

`job_h` = run times added up (no queue waiting), `core_h` = run time x CPUs,
`longest_h` = slowest unit, `span_h` = first start to last end of the step;
one row per kept job in `pipeline_steps.jobs.tsv`. Merge chromosome jobs are
matched by the chromosomes their logs report done, since their numbers change
on every resume. Merge steps count only the final merge run (jobs from the
last completed `merge-cohort-scan` on); chromosome jobs of a resume that only
confirmed finished chromosomes are skipped.

## Remove large singleton insertions

`tools/largeSingletonFilter` (C++, built by `install.py`) removes insertions
(`SVTYPE=INS`) of at least `-s` bp (default 10000; `MAXSIZE`, else `|SVLEN|`)
that exactly one haplotype carries (`NSUP=1`; without `NSUP`, one sample column
with a GT other than `0`/`.`) from a merged `cohort.sv.vcf`, unless the carrier
has a PA name (its `ALLELENAME` is not `.`: the insertion was called inside one
alignment, not between alignments). Deletions and other types are kept.
Rows nested in a removed insertion (CHROM = its ID, at any depth) go with it;
`-c IN OUT` does the same in the indel file, and `-l IN OUT` in the SNP file
(its rows never hold other rows, so it is read once instead of twice). Plain or `.gz` input;
an output ending in `.gz` is gzip-compressed:

```bash
tools/largeSingletonFilter -i cohort.sv.vcf -o filtered/cohort.sv.vcf -s 10000 \
    -c cohort.indel.vcf filtered/cohort.indel.vcf \
    -l cohort.snp.vcf filtered/cohort.snp.vcf -r filtered/removed.tsv
```

`-r` lists the removed rows (ID, CHROM, POS, SVTYPE, size, carrier haplotype,
or the row they were nested in). The `##contig` lines of removed rows (an
insertion's sequence is declared as a contig) are dropped; the outputs gain a
`##largeSingletonFilter` header line with the counts.

`-x FILE` writes the removed rows themselves, as a VCF with the same header.

The pipeline does not call this tool: every merge (LinGraph, the cohort
pipeline, `cohort_vcf_merge.py`, `merge_grvcfs.py`) already publishes the
insertions and deletions of at least 10 kb with `NSUP=1` and no PA name (or at
an inferred position: chain-placed, `PACLASS=consecutivedup`, or rescued,
`PACLASS=anchorplaced`) to `cohort.unusesingleton.vcf`
instead of `cohort.sv.vcf`, while writing it (no second pass, no copy).
`cohort.sv.vcf` plus `cohort.unusesingleton.vcf` is the whole SV merge;
everything downstream, the GFA/GAF export included, reads `cohort.sv.vcf`.
`cohort.indel.vcf` and `cohort.snp.vcf` are unaffected (a one-carrier
insertion has no nested rows or insertion SNPs). `--large-singleton-size BP`
changes the size; `0` keeps them in `cohort.sv.vcf`. Tools that compare the
merge with its inputs (lossless checks, `split`) need both SV files.

The graph does not contain these rows, so the graph export passes
`cohort.unusesingleton.vcf` to `GrvcfGraph --excluded-vcf`: a carrier's GAF
record ends before each such insertion and the next starts after it
(`excluded_row` in `SAMPLE.gaf.breaks.tsv`), instead of the whole run failing on
the missing bases. Its other bases stay in the GAF.

For a merge published before this, the tool gives the same layout:

```bash
mv cohort.sv.vcf cohort.sv.full.vcf
tools/largeSingletonFilter -i cohort.sv.full.vcf -o cohort.sv.vcf -x cohort.sv.10Ksingleton.vcf
```

## Compare merged VCF variants with the GAF walks

`tools/compare_vcf_gaf_stats.py` checks, per haplotype, that the variants its
merged-VCF genotypes carry are the ones its GAF walks take: inserted bases
(INS `SVLEN` against the bases walked on variant sequences), deleted bases
(DEL `|SVLEN|` against the bases the walks jump over, minus one per SNP) and,
with the SNP VCF, SNPs. Only the merged VCFs the graph was built from and the
GrvcfGraph rGFA/GAFs are needed (no assemblies):

```bash
python tools/compare_vcf_gaf_stats.py -g cohort.gfa -a gaf/*.gaf \
    -v cohort.sv.vcf cohort.indel.vcf [cohort.snp.vcf] -o vcf_gaf_stats.tsv
```

One line per sample plus a total; `match` is `no` where the counts differ (exit
code 1). Records cut around excluded rows are read as one walk. It compares
variant content, not coverage: bases a GAF does not cover are measured by
`tools/check_gaf_lossless.py`.

## Merge two haplotype VCFs for benchmarking

`tools/BCFtoolMergeTwoHaplotypes.sh` combines one sample's two haplotype VCFs
into a site-only VCF for truvari: each is sorted and stripped of genotypes,
then their union is written with exact duplicates removed. Run it in the
output folder; it writes `HG002_h1.sites.vcf.gz`, `HG002_h2.sites.vcf.gz`
and `HG002.LinGraph.vcf.gz` (with indexes). Needs bcftools and tabix:

```bash
bash tools/BCFtoolMergeTwoHaplotypes.sh HG002_h1.vcf HG002_h2.vcf
```

See the HG002 demos on [HG19](../demo/HG002_HG19/README.md) and
[CHM13](../demo/HG002_CHM13/README.md) for full benchmarks.
