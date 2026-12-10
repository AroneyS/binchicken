---
title: Bin Chicken coassemble
---
# binchicken coassemble

Snakemake pipeline to discover coassembly sample clusters based on co-occurrence of single-copy marker genes, excluding those genes present in reference genomes (e.g. previously recovered genomes).

```bash
# Example: cluster reads into proposed coassemblies
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ...

# Example: cluster reads into proposed coassemblies based on unbinned sequences
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --genomes genome_1.fna ...

# Example: cluster reads into proposed coassemblies based on unbinned sequences and coassemble only unbinned reads
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --genomes genome_1.fna ... --assemble-unmapped

# Example: cluster reads into proposed coassemblies based on unbinned sequences from a specific taxa
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --genomes genome_1.fna ... --taxa-of-interest "p__Planctomycetota"

# Example: find relevant samples for differential coverage binning (no coassembly)
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --single-assembly

# Example: run proposed coassemblies through aviary with cluster submission
# Create snakemake profile at ~/.config/snakemake/qsub with cluster, cluster-status, cluster-cancel, etc.
# See https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --run-aviary \
  --snakemake-profile qsub --cluster-submission --local-cores 64 --cores 64

# Example: cluster reads into proposed coassemblies, combining long reads with short reads for Aviary assembly/recovery
binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... \
  --long-reads reads_1.long.fq ... --long-read-type ont

# Example: cluster reads into proposed coassemblies using long reads only, without any short reads
binchicken coassemble --long-reads reads_1.long.fq ... --long-read-type ont
```

Important options:

- Minimum and maximum cluster sizes can be specified (`--num-coassembly-samples` and `--max-coassembly-samples`, both default to 2)
- Maximum number of recovery samples for differential-abundance binning can be specified (`--max-recovery-samples`, default 20)
- Genomes can be provided and matching marker genes will be excluded (`--genomes`)
- Reads can be mapped to the matched bins with only unmapped reads being assembled (`--assemble-unmapped`).
- Long reads can be provided per sample (`--long-reads`, single-ended, one file per sample). When a long-read sample name matches a `--forward`/`--reverse` sample, the long reads are merged into that sample's marker gene profile (via SingleM) and combined with the short reads for Aviary assembly and recovery. Long-read samples without a matching short-read sample are also supported: they contribute to clustering decisions and are assembled/recovered with Aviary using long reads alone. `--forward`/`--forward-list`/`--sra` can be omitted entirely to run a coassembly using only long-read samples. The sequencing platform is set with `--long-read-type` (default `ont`).
- Long reads can also be downloaded directly from SRA/ENA (`--sra-long-reads`, run accessions, always treated as long-read-only samples since matching short/long accessions differ). To explicitly match a short-read sample to a long read, use `--short-long-read-pairs`: a TSV file with header `sample`/`long_reads` mapping a `--forward`/`--reverse`/`--sra` sample name to either a local long-read file or an SRA/ENA accession to download (independent of `--sra`/`--sra-long-reads`). This bypasses the automatic filename-based matching used by `--long-reads`.
- Assembly and recovery running options:
  - Run directly through Aviary (`--run-aviary`)
  - Run Aviary commands manually (see `coassemble/commands` in output)
  - Run coassemblies with differential-abundance-binning samples with the tool of your choice (see `coassemble/target/elusive_clusters.tsv` in output)
- The taxa of the considered sequences can be filtered to target a specific taxon (e.g. `--taxa-of-interest "p__Planctomycetota"`).
- Specific taxa can be excluded from the considered sequences (e.g. `--exclude-taxa "p__Bacillota|p__Bacteroidota"`). This is applied after `--taxa-of-interest`, so the two can be combined to target a taxon while excluding a subclade.
- Differential-abundance binning samples for single-assembly can also be found (`--single-assembly`)

Paired end reads of form \*.1.fq, \*_1.fq and \*_R1.fq, where \* represents the sample name are automatically detected and matched to their basename.
Most intermediate files can be provided to skip intermediate steps (e.g. SingleM otu tables, read sizes or genome transcripts; see `binchicken coassemble --full-help`).

## Abundance weighting (experimental)

By default, coassemblies are ranked by the number of feasibly-recovered target sequences they contain.
Instead, `--abundance-weighted` can be used to weight target sequences by their average abundance across samples.
This prioritises recovery of the most abundant lineages.
The samples for which abundances are calculated can be restricted using `--abundance-weighted-samples`.

## Coassembly ranking (experimental)

By default, coassemblies are ranked independently, so several coassemblies from different samples may all target the same lineages.
`--marginal-targets` instead ranks coassemblies greedily, scoring each by the targets not already covered by a higher-ranked coassembly.
`total_targets` then reports these newly covered targets.
`--targets-per-gbp` ranks coassemblies by targets per Gbp of reads, favouring cheaper coassemblies.
Together, they maximise the number of distinct targets covered per Gbp assembled.
Both are compatible with `--abundance-weighted`.

## Kmer preclustering

Clustering groups of more than 1000 samples quickly leads to memory issues due to combinatorics.
Kmer preclustering can be used (default if >1000 samples are provided, or use `--kmer-precluster always`) to reduce the number of combinations that are considered.
This greatly reduces memory usage and allows scaling up to at least 250k samples.
Kmer preclustering can be disabled with `--kmer-precluster never`.

## Polars idx errors

If you encounter the following error: `Polars' maximum length reached. Consider installing 'polars-u64-idx'.`
You can try reducing the `--max-sample-combinations` option (default 100).
Bin Chicken ignores target sequences found in more than this number of samples to prevent combinatorial explosions.
These targets are also less useful for distinguishing between clusters.
It is not recommended to set this value lower than the number of requested recovery samples (`--max-recovery-samples`).

# OPTIONS

# BASE INPUT ARGUMENTS

**\--forward**, **\--reads**, **\--sequences** *FORWARD* [*FORWARD* \...]

input forward/unpaired nucleotide read sequence(s). Reads will be
  sorted before matching with reverse reads unless \--no-sample-sort is
  specified.

**\--forward-list**, **\--reads-list**, **\--sequences-list** *FORWARD_LIST*

input forward/unpaired nucleotide read sequence(s) newline separated.
  Reads will be sorted before matching with reverse reads unless
  \--no-sample-sort is specified.

**\--reverse** *REVERSE* [*REVERSE* \...]

input reverse nucleotide read sequence(s). Reads will be sorted before
  matching with forward reads unless \--no-sample-sort is specified.

**\--reverse-list** *REVERSE_LIST*

input reverse nucleotide read sequence(s) newline separated. Reads
  will be sorted before matching with forward reads unless
  \--no-sample-sort is specified.

**\--no-sample-sort**

Do not sort read files by sample name before matching forward and
  reverse reads.

**\--long-reads** *LONG_READS* [*LONG_READS* \...]

input long-read nucleotide read sequence(s), one file per sample
  (single- ended). Sample name is derived from the filename. If it
  matches a \--forward/\--reverse sample name, the long reads are
  combined with that sample\'s short reads for Aviary assembly and
  recovery; otherwise the sample is treated as long-read-only.
  [default: no long reads]

**\--long-reads-list** *LONG_READS_LIST*

input long-read nucleotide read sequence(s) newline separated. See
  \--long- reads. [default: no long reads]

**\--genomes** *GENOMES* [*GENOMES* \...]

Reference genomes for read mapping

**\--genomes-list** *GENOMES_LIST*

Reference genomes for read mapping newline separated

**\--coassembly-samples** *COASSEMBLY_SAMPLES* [*COASSEMBLY_SAMPLES* \...]

Restrict coassembly to these samples. Remaining samples will still be
  used for recovery [default: use all samples]

**\--coassembly-samples-list** *COASSEMBLY_SAMPLES_LIST*

Restrict coassembly to these samples, newline separated. Remaining
  samples will still be used for recovery [default: use all samples]

**\--anchor-samples** *ANCHOR_SAMPLES* [*ANCHOR_SAMPLES* \...]

Samples to use as anchors for coassembly, all coassemblies will
  contain at least one anchor sample. [default: no restriction]

**\--anchor-samples-list** *ANCHOR_SAMPLES_LIST*

Samples to use as anchors for coassembly, all coassemblies will
  contain at least one anchor sample, newline separated. [default: no
  restriction]

**\--singlem-metapackage** *SINGLEM_METAPACKAGE*

SingleM metapackage for sequence searching. [default: use path from
  SINGLEM_METAPACKAGE_PATH env variable]

# INTERMEDIATE RESULTS INPUT ARGUMENTS

**\--sample-singlem** *SAMPLE_SINGLEM* [*SAMPLE_SINGLEM* \...]

SingleM otu tables for each sample, in the form \"[sample
  name]\_read.otu_table.tsv\". If provided, SingleM pipe sample is
  skipped

**\--sample-singlem-list** *SAMPLE_SINGLEM_LIST*

SingleM otu tables for each sample, in the form \"[sample
  name]\_read.otu_table.tsv\" newline separated. If provided, SingleM
  pipe sample is skipped

**\--sample-singlem-dir** *SAMPLE_SINGLEM_DIR*

Directory containing SingleM otu tables for each sample, in the form
  \"[sample name]\_read.otu_table.tsv\". If provided, SingleM pipe
  sample is skipped

**\--sample-query** *SAMPLE_QUERY* [*SAMPLE_QUERY* \...]

Queried SingleM otu tables for each sample against genome database, in
  the form \"[sample name]\_query.otu_table.tsv\". If provided,
  SingleM pipe and appraise are skipped

**\--sample-query-list** *SAMPLE_QUERY_LIST*

Queried SingleM otu tables for each sample against genome database, in
  the form \"[sample name]\_query.otu_table.tsv\" newline separated.
  If provided, SingleM pipe and appraise are skipped

**\--sample-query-dir** *SAMPLE_QUERY_DIR*

Directory containing Queried SingleM otu tables for each sample
  against genome database, in the form \"[sample
  name]\_query.otu_table.tsv\". If provided, SingleM pipe and appraise
  are skipped

**\--sample-read-size** *SAMPLE_READ_SIZE*

Comma separated list of sample name and size (bp). If provided, sample
  read counting is skipped

**\--genome-transcripts** *GENOME_TRANSCRIPTS* [*GENOME_TRANSCRIPTS* \...]

Genome transcripts for reference database, in the form
  \"[genome]\_protein.fna\"

**\--genome-transcripts-list** *GENOME_TRANSCRIPTS_LIST*

Genome transcripts for reference database, in the form
  \"[genome]\_protein.fna\" newline separated

**\--genome-singlem** *GENOME_SINGLEM*

Combined SingleM otu tables for genome transcripts. If provided,
  genome SingleM is skipped

# CLUSTERING OPTIONS

**\--taxa-of-interest** *TAXA_OF_INTEREST*

Only consider sequences from this GTDB taxa (e.g.
  p\_\_Planctomycetota, or

**\--exclude-taxa** *EXCLUDE_TAXA*

Exclude sequences from this GTDB taxa (e.g. p\_\_Bacillota, or

  none]

**\--appraise-sequence-identity** *APPRAISE_SEQUENCE_IDENTITY*

Minimum sequence identity for SingleM appraise against reference
  database. e.g. 96% for Species-level or 86% Genus-level [default:
  0.96]

**\--min-sequence-coverage** *MIN_SEQUENCE_COVERAGE*

Minimum combined coverage for sequence inclusion [default: 10]

**\--single-assembly**

Skip appraise to discover samples to differential abundance binning.
  Forces \--num-coassembly-samples and \--max-coassembly-samples to 1
  and sets \--max- coassembly-size to None

**\--exclude-coassemblies** *EXCLUDE_COASSEMBLIES* [*EXCLUDE_COASSEMBLIES* \...]

List of coassemblies to exclude, space separated, in the form
  \"sample_1,sample_2\"

**\--exclude-coassemblies-list** *EXCLUDE_COASSEMBLIES_LIST*

List of coassemblies to exclude, space separated, in the form
  \"sample_1,sample_2\", newline separated

**\--num-coassembly-samples** *NUM_COASSEMBLY_SAMPLES*

Number of samples per coassembly cluster [default: 2]

**\--max-coassembly-samples** *MAX_COASSEMBLY_SAMPLES*

Upper bound for number of samples per coassembly cluster [default:
  \--num- coassembly-samples]

**\--max-coassembly-size** *MAX_COASSEMBLY_SIZE*

Maximum size (Gbp) of coassembly cluster [default: 50Gbp]

**\--max-recovery-samples** *MAX_RECOVERY_SAMPLES*

Upper bound for number of related samples to use for differential
  abundance binning [default: 20]

**\--max-sample-combinations** *MAX_SAMPLE_COMBINATIONS*

Maximum number of samples per target to consider for pooled clusters
  (reduces combinatorial explosions). Set to a smaller number if you
  have a polars idx error. [default: starts at 100, reducing by 20 with
  retries]

**\--abundance-weighted**

Weight sequences by mean sample abundance when ranking clusters
  [default: False]

**\--abundance-weighted-samples** *ABUNDANCE_WEIGHTED_SAMPLES* [*ABUNDANCE_WEIGHTED_SAMPLES* \...]

Restrict sequence weighting to these samples. Remaining samples will
  still be used for coassembly [default: use all samples]

**\--abundance-weighted-samples-list** *ABUNDANCE_WEIGHTED_SAMPLES_LIST*

Restrict sequence weighting to these samples, newline separated.
  Remaining samples will still be used for coassembly [default: use all
  samples]

**\--marginal-targets**

Rank coassemblies greedily by targets not already covered by a
  higher-ranked coassembly, so that coassemblies targeting the same
  lineages are not all ranked highly. total_targets then reports these
  newly covered targets [default: False]

**\--targets-per-gbp**

Rank coassemblies by targets per Gbp of reads, rather than by total
  targets. Combine with --marginal-targets to maximise targets covered
  per Gbp assembled [default: False]

**\--kmer-precluster** {never,large,always}

Run kmer preclustering using unbinned window sequences as kmers.
  [default: large; perform preclustering when given \>1000 samples]

**\--precluster-distances** *PRECLUSTER_DISTANCES*

Distance file in the format of \`sourmash scripts pairwise\`. If
  provided, kmer sketching and clustering is skipped.

**\--precluster-size** *PRECLUSTER_SIZE*

\# of samples within each sample\'s precluster [default: 5 \*
  max-recovery- samples]

**\--file-hierarchy** {never,large,always}

Split sample outputs into subdirectories based on sample name.
  [default: large; use when given \>10000 samples]

**\--file-hierarchy-depth** *FILE_HIERARCHY_DEPTH*

Maximum depth of subdirectory hierarchy. [default: 3]

**\--file-hierarchy-chars** *FILE_HIERARCHY_CHARS*

Number of characters to use for subdirectory hierarchy. [default: 4]

**\--prodigal-meta**

Use prodigal \"-p meta\" argument (for testing)

# COASSEMBLY OPTIONS

**\--assemble-unmapped**

Only assemble reads that do not map to reference genomes

**\--sra**

Download reads from SRA (forward read argument intepreted as SRA IDs).
  Also sets \--run-qc.

**\--download-limit** *DOWNLOAD_LIMIT*

Parallel download limit [default: 3]

**\--sra-long-reads** *SRA_LONG_READS* [*SRA_LONG_READS* \...]

Download long reads from SRA/ENA (interpreted as SRA/ENA run
  accessions). Downloaded reads are treated as long-read-only samples
  (not matched to any \--forward/\--reverse/\--sra sample). See
  \--short-long-read-pairs to match long reads to a short-read sample.
  [default: no long reads downloaded]

**\--sra-long-reads-list** *SRA_LONG_READS_LIST*

Download long reads from SRA/ENA, newline separated. See
  \--sra-long-reads. [default: no long reads downloaded]

**\--short-long-read-pairs** *SHORT_LONG_READ_PAIRS*

TSV file (header: sample [tab] long_reads) explicitly matching
  short-read sample names (matching a \--forward/\--reverse or \--sra
  sample name) to long reads, bypassing the automatic filename-based
  matching used by \--long-reads. Each long_reads value may be a local
  file path or an SRA/ENA run accession to download (independent of
  \--sra/\--sra-long-reads). Matched long reads are combined with that
  sample\'s short reads, same as \--long-reads. [default: no long
  reads]

**\--run-qc**

Run Fastp QC on reads

**\--unmapping-min-appraised** *UNMAPPING_MIN_APPRAISED*

Minimum fraction of sequences binned to justify unmapping [default:
  0.1]

**\--unmapping-max-identity** *UNMAPPING_MAX_IDENTITY*

Maximum sequence identity of mapped sequences kept for coassembly
  [default: 99%]

**\--unmapping-max-alignment** *UNMAPPING_MAX_ALIGNMENT*

Maximum percent alignment of mapped sequences kept for coassembly
  [default: 99%]

**\--run-aviary**

Run Aviary commands for all identified coassemblies (unless specific
  coassemblies are chosen with \--coassemblies) [default: do not]

**\--prior-assemblies** *PRIOR_ASSEMBLIES*

Prior assemblies to use for Aviary recovery. tsv file with header:
  name [tab] assembly. Only possible with single-sample or update.
  [default: generate assemblies through Aviary assemble]

**\--cluster-submission**

Flag that cluster submission will occur through
  \`\--snakemake-profile\`. This sets the local threads of Aviary
  recover to 1, allowing parallel job submission [default: do not]

**\--immediate-submit**

Flag that immediate cluster submission will occur through
  \`\--aviary-snakemake- profile\` (i.e. without waiting for jobs to
  finish). Prevents snakemake from setting Aviary as complete, when it
  has not yet been completed.

**\--aviary-speed** {fast,comprehensive}

Run Aviary recover in \'fast\' or \'comprehensive\' mode. Fast mode
  skips slow binners and refinement steps. [default: fast]

**\--assembly-strategy** {dynamic,metaspades,megahit}

Assembly strategy to use with Aviary. [default: dynamic; attempts
  metaspades and if fails, switches to megahit]

**\--long-read-type** {ont,ont_hq,rs,sq,ccs,hifi}

Sequencing platform and technology for \--long-reads, passed to Aviary
  as \`\--long-read-type\`. [default: ont]

**\--aviary-gtdbtk-db** *AVIARY_GTDBTK_DB*

Path to GTDB-Tk database directory for Aviary. Only required if
  \--aviary-speed is set to comprehensive [default: use path from
  GTDBTK_DATA_PATH env variable]

**\--aviary-checkm2-db** *AVIARY_CHECKM2_DB*

Path to CheckM2 database directory for Aviary. [default: use path
  from CHECKM2DB env variable]

**\--aviary-metabuli-db** *AVIARY_METABULI_DB*

Path to MetaBuli database directory for Aviary, specifically for
  TaxVAMB. [default: use path from METABULI_DB_PATH env variable]

**\--aviary-snakemake-profile** *AVIARY_SNAKEMAKE_PROFILE*

Snakemake profile (see
  https://snakemake.readthedocs.io/en/v7.32.3/executing/cli.html#profiles).
  Can be used to submit rules as jobs to cluster engine (see
  https://snakemake.readthedocs.io/en/v7.32.3/executing/cluster.html).
  [default: same as \`\--snakemake-profile\`]

**\--aviary-assemble-cores** *AVIARY_ASSEMBLE_CORES*

Maximum number of cores for Aviary assemble to use. [default: 64]

**\--aviary-assemble-memory** *AVIARY_ASSEMBLE_MEMORY*

Maximum amount of memory for Aviary assemble to use (Gigabytes).
  [default: 500]

**\--aviary-recover-cores** *AVIARY_RECOVER_CORES*

Maximum number of cores for Aviary recover to use. [default: 32]

**\--aviary-recover-memory** *AVIARY_RECOVER_MEMORY*

Maximum amount of memory for Aviary recover to use (Gigabytes).
  [default: 250]

**\--aviary-extra-binners** [{maxbin,maxbin2,concoct,comebin,taxvamb,quickbin} \...]

Optional list of extra binning algorithms to run. Can be any
  combination of: maxbin, maxbin2, concoct, comebin, taxvamb, quickbin

**\--aviary-skip-binners** [{rosella,semibin,metabat1,metabat2,metabat,vamb} \...]

Optional list of binning algorithms to skip. Can be any combination
  of: rosella, semibin, metabat1, metabat2, metabat, vamb. Note that
  specifying

**\--aviary-request-gpu**

Request GPU resources for certain binners in Aviary recovery
  [default: do not].

# GENERAL OPTIONS

**\--output** *OUTPUT*

Output directory [default: .]

**\--cores** *CORES*

Maximum number of cores to use [default: 1]

**\--dryrun**, **\--dry-run**

dry run workflow

**\--snakemake-profile** *SNAKEMAKE_PROFILE*

Snakemake profile (see
  https://snakemake.readthedocs.io/en/v7.32.3/executing/cli.html#profiles).
  Can be used to submit rules as jobs to cluster engine (see
  https://snakemake.readthedocs.io/en/v7.32.3/executing/cluster.html).

**\--local-cores** *LOCAL_CORES*

Maximum number of cores to use on localrules when running in cluster
  mode [default: 1]

**\--retries** *RETRIES*

Number of times to retry a failed job [default: 3].

**\--snakemake-args** *SNAKEMAKE_ARGS*

Additional commands to be supplied to snakemake in the form of a
  space- prefixed single string e.g. \" \--quiet\"

**\--tmp-dir** *TMP_DIR*

Path to temporary directory. [default: no default]

# OTHER GENERAL OPTIONS

**\--debug**

output debug information

**\--version**

output version information and quit

**\--quiet**

only output errors

**\--full-help**

print longer help message

**\--full-help-roff**

print longer help message in ROFF (manpage) format

# EXAMPLES

cluster reads into proposed coassemblies

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \...**

cluster reads into proposed coassemblies based on unbinned sequences

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \... \--genomes genome_1.fna \...**

cluster reads into proposed coassemblies based on unbinned sequences and coassemble only unbinned reads

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \... \--genomes genome_1.fna \... \--assemble-unmapped**

cluster reads into proposed coassemblies based on unbinned sequences from a specific taxa

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \... \--genomes genome_1.fna \... \--taxa-of-interest
  \"p\_\_Planctomycetota\"**

find relevant samples for differential coverage binning (no coassembly)

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \... \--single-assembly**

run proposed coassemblies through aviary with cluster submission

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \... \--run-aviary \--snakemake-profile qsub
  \--cluster-submission \--local-cores 64 \--cores 64**

cluster reads into proposed coassemblies, combining long reads with short reads for Aviary assembly/recovery

**\$ binchicken coassemble \--forward reads_1.1.fq \... \--reverse
  reads_1.2.fq \... \--long-reads reads_1.long.fq \... \--long-read-type
  ont**

cluster reads into proposed coassemblies using long reads only, without any short reads

**\$ binchicken coassemble \--long-reads reads_1.long.fq \...
  \--long-read-type ont**
