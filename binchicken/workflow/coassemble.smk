#############
### Setup ###
#############
ruleorder: no_genomes > query_processing > update_appraise > singlem_appraise
ruleorder: mock_download_sra > download_sra
ruleorder: prior_assemble > aviary_assemble
ruleorder: provided_distances > distance_samples

import os
import polars as pl
from binchicken.binchicken import FAST_AVIARY_MODE, DYNAMIC_ASSEMBLY_STRATEGY, METASPADES_ASSEMBLY, MEGAHIT_ASSEMBLY
from binchicken.common import pixi_run, setup_log
os.umask(0o002)

output_dir = os.path.abspath("coassemble")
logs_dir = output_dir + "/logs"
benchmarks_dir = output_dir + "/benchmarks"
scripts_dir = os.path.join(os.path.dirname(os.path.abspath(workflow.snakefile)), 'scripts')

def apply_hierarchy(read):
    index = 0
    read_path = []
    for _ in range(config["file_hierarchy_depth"]):
        if index > len(read):
            break
        read_path.append(read[index:index + config["file_hierarchy_chars"]])
        index += config["file_hierarchy_chars"]
    read_path.append(read)

    return "/".join(read_path)

if config["file_hierarchy"]:
    reads_1 = {apply_hierarchy(read): r for read, r in config["reads_1"].items()}
    reads_2 = {apply_hierarchy(read): r for read, r in config["reads_2"].items()}
    long_reads = {apply_hierarchy(read): r for read, r in config.get("long_reads", {}).items()}
else:
    reads_1 = config["reads_1"]
    reads_2 = config["reads_2"]
    long_reads = config.get("long_reads", {})

mapped_reads_1 = {read: output_dir + f"/mapping/{read}_unmapped.1.fq.gz" for read in reads_1}
mapped_reads_2 = {read: output_dir + f"/mapping/{read}_unmapped.2.fq.gz" for read in reads_2}

qc_reads_1 = {read: output_dir + f"/qc/{read}_1.fastq.gz" for read in reads_1}
qc_reads_2 = {read: output_dir + f"/qc/{read}_2.fastq.gz" for read in reads_2}

def get_mem_mb(wildcards, threads, attempt):
    return 8 * 1000 * threads * attempt

def get_mem_mb_no_attempts(wildcards, threads):
    return 8 * 1000 * threads

def get_mem_mb_fixed(gb):
    """Fixed memory request, scaled by attempt."""
    def mem_func(wildcards, attempt):
        return gb * 1000 * attempt
    return mem_func

def get_mem_mb_input(multiplier, min_gb, max_gb):
    """Memory scaled by total input size, clamped to [min_gb, max_gb], then scaled by attempt.
    max_gb matches the previous threads-based request, so the largest runs are unaffected."""
    def mem_func(wildcards, input, attempt):
        return int(min(max(input.size_mb * multiplier, min_gb * 1000), max_gb * 1000)) * attempt
    return mem_func

def get_runtime(base_hours):
    def runtime_func(wildcards, attempt):
        return f"{attempt * base_hours}h"
    return runtime_func

def get_genomes(wildcards, version=None):
    version = version if version else wildcards.version
    if version == "":
        return expand(output_dir + "/pipe/{genome}_bin.otu_table.tsv", genome=config["genomes"])
    elif version == "new_":
        return expand(output_dir + "/pipe/{genome}_bin.otu_table.tsv", genome=config["new_genomes"])
    else:
        raise ValueError("Version should be empty or 'new'")

def get_genomes_list(wildcards, version=None):
    version = version if version else wildcards.version
    if version == "":
        return output_dir + f"/summarise/bins_otu_table_list.tsv"
    elif version == "new_":
        return output_dir + f"/summarise/new_bins_otu_table_list.tsv"
    else:
        raise ValueError("Version should be empty or 'new'")

def get_reads(wildcards, forward=True, version=None):
    version = version if version else wildcards.version
    if version == "" or version == "whole":
        if forward:
            return reads_1
        else:
            return reads_2
    elif version == "unmapped_":
        if forward:
            return mapped_reads_1
        else:
            return mapped_reads_2
    elif version == "qc_":
        if forward:
            return qc_reads_1
        else:
            return qc_reads_2
    else:
        raise ValueError("Version should be empty, 'whole' or 'unmapped'")

def get_cat(wildcards):
    reads = [r for r in get_reads(wildcards).values()]
    if not reads:
        return "cat"
    return "zcat" if reads[0].endswith(".gz") else "cat"

def get_cat_long():
    if not long_reads:
        return "cat"
    return "zcat" if list(long_reads.values())[0].endswith(".gz") else "cat"

def get_reads_coassembly(wildcards, forward=True, recover=False):
    checkpoint_output = checkpoints.cluster_graph.get(**wildcards).output[0]
    elusive_clusters = pl.read_csv(checkpoint_output, separator="\t")

    if recover:
        sample_names = elusive_clusters.filter(pl.col("coassembly") == wildcards.coassembly).get_column("recover_samples").to_list()[0]
    else:
        sample_names = elusive_clusters.filter(pl.col("coassembly") == wildcards.coassembly).get_column("samples").to_list()[0]

    sample_names = sample_names.split(",")

    if config["assemble_unmapped"]:
        version = "unmapped_"
    elif config["run_qc"]:
        version = "qc_"
    else:
        version = "whole"

    reads = get_reads(wildcards, forward=forward, version=version)
    return [reads[n] for n in sample_names if n in reads]

def get_long_reads_coassembly(wildcards, recover=False):
    checkpoint_output = checkpoints.cluster_graph.get(**wildcards).output[0]
    elusive_clusters = pl.read_csv(checkpoint_output, separator="\t")

    if recover:
        sample_names = elusive_clusters.filter(pl.col("coassembly") == wildcards.coassembly).get_column("recover_samples").to_list()[0]
    else:
        sample_names = elusive_clusters.filter(pl.col("coassembly") == wildcards.coassembly).get_column("samples").to_list()[0]

    sample_names = sample_names.split(",")

    return [long_reads[n] for n in sample_names if n in long_reads]

def get_longreads_param(wildcards, recover=False):
    reads = get_long_reads_coassembly(wildcards, recover=recover)
    if reads:
        return "--longreads " + " ".join(reads) + f" --long-read-type {config['long_read_type']} "
    else:
        return ""

def get_shortreads_param(wildcards, recover=False):
    reads_1 = get_reads_coassembly(wildcards, recover=recover)
    reads_2 = get_reads_coassembly(wildcards, forward=False, recover=recover)
    if reads_1:
        return "-1 " + " ".join(reads_1) + " -2 " + " ".join(reads_2) + " "
    else:
        return ""

def get_coassemblies(wildcards):
    checkpoint_output = checkpoints.cluster_graph.get().output[0]
    elusive_clusters = pl.read_csv(checkpoint_output, separator="\t")
    coassemblies = elusive_clusters.get_column("coassembly").to_list()

    return [output_dir + f"/coassemble/{c}/recover.done" for c in coassemblies]

rule all:
    input:
        output_dir + "/target/elusive_clusters.tsv",
        output_dir + "/commands/coassemble_commands.sh" if not config["run_aviary"] else [],
        output_dir + "/commands/recover_commands.sh" if not config["run_aviary"] else [],
        output_dir + "/commands/done" if config["run_aviary"] else [],
        output_dir + "/summary.tsv",
    localrule: True

rule summary:
    input:
        elusive_clusters = output_dir + "/target/elusive_clusters.tsv",
        read_size = output_dir + "/unmapped_read_size.csv" if config["assemble_unmapped"] else [],
    output:
        summary = output_dir + "/summary.tsv",
    params:
        script = scripts_dir + "/summarise_coassemblies.py",
    localrule: True
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--elusive-clusters {input.elusive_clusters} "
        "--read-size {input.read_size} "
        "--summary {output.summary} "
        "--threads {threads}"

#####################
### SingleM reads ###
#####################
rule singlem_pipe_reads:
    input:
        reads_1 = lambda wildcards: reads_1[wildcards.read],
        reads_2 = lambda wildcards: reads_2[wildcards.read],
    output:
        output_dir + "/pipe/{read}_read.otu_table.tsv"
    benchmark:
        benchmarks_dir + "/pipe/{read}_read.tsv"
    params:
        singlem_metapackage = config["singlem_metapackage"],
        sample = lambda wildcards: os.path.basename(wildcards.read),
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/pipe/{wildcards.read}_read", attempt)
    shell:
        f"{pixi_run} -e singlem "
        "singlem pipe "
        "--forward {input.reads_1} "
        "--reverse {input.reads_2} "
        "--otu-table {output}.raw "
        "--metapackage {params.singlem_metapackage} "
        "&> {resources.log_path} && "
        # Set the sample column to the bare sample name (with --file-hierarchy, {read} is a nested path)
        "sample={params.sample:q} awk 'BEGIN {{FS = OFS = \"\\t\"}} NR > 1 {{$2 = ENVIRON[\"sample\"]}} 1' "
        "{output}.raw > {output} && rm {output}.raw"

rule singlem_pipe_long_reads:
    input:
        # .get: a provided/existing table for a sample without long reads needs no input
        reads = lambda wildcards: long_reads.get(wildcards.long_read, []),
    output:
        output_dir + "/pipe_long/{long_read}_read.otu_table.tsv"
    benchmark:
        benchmarks_dir + "/pipe/{long_read}_long_read.tsv"
    params:
        singlem_metapackage = config["singlem_metapackage"],
        sample = lambda wildcards: os.path.basename(wildcards.long_read),
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/pipe/{wildcards.long_read}_long_read", attempt)
    shell:
        f"{pixi_run} -e singlem "
        "singlem pipe "
        "--forward {input.reads} "
        "--otu-table {output}.raw "
        "--metapackage {params.singlem_metapackage} "
        "&> {resources.log_path} && "
        # Set the sample column to the bare sample name (with --file-hierarchy, {long_read} is a nested path)
        "sample={params.sample:q} awk 'BEGIN {{FS = OFS = \"\\t\"}} NR > 1 {{$2 = ENVIRON[\"sample\"]}} 1' "
        "{output}.raw > {output} && rm {output}.raw"

rule combine_pipe_reads:
    input:
        short = output_dir + "/pipe/{read}_read.otu_table.tsv",
        long = output_dir + "/pipe_long/{read}_read.otu_table.tsv",
    output:
        output_dir + "/pipe/{read}_read_combined.otu_table.tsv"
    localrule: True
    run:
        otu_table_schema = {
            "gene": pl.Utf8, "sample": pl.Utf8, "sequence": pl.Utf8,
            "num_hits": pl.Int64, "coverage": pl.Float64, "taxonomy": pl.Utf8,
        }
        (
            pl.concat([
                pl.scan_csv(input.short, separator="\t", schema_overrides=otu_table_schema),
                pl.scan_csv(input.long, separator="\t", schema_overrides=otu_table_schema),
                ])
            .group_by("gene", "sample", "sequence")
            .agg(
                pl.first("taxonomy"),
                pl.sum("num_hits"),
                pl.sum("coverage"),
                )
            .select("gene", "sample", "sequence", "num_hits", "coverage", "taxonomy")
            .sink_csv(output[0], separator="\t")
        )

def get_appraise_pipe_tables():
    long_read_only = [read for read in long_reads if read not in reads_1]
    return [
        output_dir + f"/pipe/{read}_read_combined.otu_table.tsv" if read in long_reads
        else output_dir + f"/pipe/{read}_read.otu_table.tsv"
        for read in reads_1
        ] + [
        output_dir + f"/pipe_long/{read}_read.otu_table.tsv"
        for read in long_read_only
        ]

#######################
### SingleM genomes ###
#######################
rule genome_transcripts:
    input:
        lambda wildcards: config["genomes"][wildcards.genome],
    output:
        output_dir + "/transcripts/{genome}_protein.fna"
    benchmark:
        benchmarks_dir + "/transcripts/{genome}_protein.tsv"
    params:
        prodigal_meta = "-p meta" if config["prodigal_meta"] else ""
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 1),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/transcripts/{wildcards.genome}_protein", attempt)
    shell:
        f"{pixi_run} -e prodigal "
        "prodigal "
        "-i {input} "
        "-d {output} "
        "{params.prodigal_meta} "
        "&> {resources.log_path} "

# Genomes are piped through SingleM in batches, one cluster job per batch instead of one per genome.
# Batches are fixed chunks of sorted genome names, so membership is the same whenever the workflow is
# parsed (including inside cluster jobs) and reruns follow the usual rerun triggers. New genomes
# (update/iterate runs) are batched apart from the rest, so requesting only their tables never pulls in
# other genomes. Genomes with provided OTU tables (config provided_genome_otu_tables) are left out.
GENOME_BATCH_SIZE = int(config.get("genome_batch_size", 100))

def genome_otu_table(genome):
    return output_dir + f"/pipe/{genome}_bin.otu_table.tsv"

provided_genome_otu_tables = set(config.get("provided_genome_otu_tables") or [])
new_genome_names = sorted(set(config["new_genomes"]) - provided_genome_otu_tables) if config.get("new_genomes") else []
other_genome_names = sorted(set(config["genomes"]) - set(new_genome_names) - provided_genome_otu_tables) if config.get("genomes") else []
genome_batches = []
for batch_set, names in [("new", new_genome_names), ("genomes", other_genome_names)]:
    for batch_index, batch_start in enumerate(range(0, len(names), GENOME_BATCH_SIZE)):
        genome_batches.append((f"{batch_set}_{batch_index}", names[batch_start:batch_start + GENOME_BATCH_SIZE]))

for batch_name, batch_genomes in genome_batches:
    rule:
        name: f"singlem_pipe_genomes_batch_{batch_name}"
        input:
            [output_dir + f"/transcripts/{g}_protein.fna" for g in batch_genomes]
        output:
            [genome_otu_table(g) for g in batch_genomes]
        benchmark:
            benchmarks_dir + f"/pipe/genomes_batch_{batch_name}.tsv"
        params:
            singlem_metapackage = config["singlem_metapackage"],
            batch_table = output_dir + f"/pipe/genomes_batch_{batch_name}.otu_table.tsv",
            pipe_dir = output_dir + "/pipe",
        threads: 8
        resources:
            mem_mb=get_mem_mb_fixed(16),
            runtime = get_runtime(base_hours = 4),
            log_path=lambda wildcards, attempt, batch_name=batch_name: setup_log(f"{logs_dir}/pipe/genomes_batch_{batch_name}", attempt)
        shell:
            f"{pixi_run} -e singlem "
            "singlem pipe "
            "--forward {input} "
            "--otu-table {params.batch_table} "
            "--metapackage {params.singlem_metapackage} "
            "--threads {threads} "
            "&> {resources.log_path} && "
            # Split into per-genome tables (sample is the transcript basename, <genome>_protein).
            # Rows are sorted: SingleM's row order within a gene varies between runs and batch compositions
            # Tables are written to .tmp files and only moved into place once all are complete
            "for out in {output}; do head -n 1 {params.batch_table} > $out.tmp; done && "
            "LC_ALL=C awk -F '\\t' -v dir={params.pipe_dir:q} "
            "'NR > 1 {{s = $2; sub(/_protein$/, \"\", s); print > (dir \"/\" s \"_bin.otu_table.tsv.rows\")}}' "
            "{params.batch_table} && "
            "for out in {output}; do "
            "if [ -e $out.rows ]; then LC_ALL=C sort $out.rows >> $out.tmp && rm $out.rows; fi; "
            "done && "
            "for out in {output}; do mv $out.tmp $out; done && "
            "rm {params.batch_table}"

rule singlem_genomes_list:
    input:
        lambda wildcards: get_genomes(wildcards)
    output:
        output_dir + "/summarise/{version,.*}bins_otu_table_list.tsv"
    localrule: True
    run:
        with open(output[0], "w") as f:
            for genome in input:
                f.write(f"{genome}\n")

rule singlem_summarise_genomes:
    input:
        lambda wildcards: get_genomes_list(wildcards)
    output:
        output_dir + "/summarise/{version,.*}bins_summarised.otu_table.tsv"
    benchmark:
        benchmarks_dir + "/summarise/{version,.*}genomes.tsv"
    params:
        singlem_metapackage = config["singlem_metapackage"]
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/summarise/{wildcards.version}genomes", attempt)
    shell:
        f"{pixi_run} -e singlem "
        "singlem summarise "
        "--input-otu-tables-list {input} "
        "--output-otu-table {output} "
        "--exclude-off-target-hits "
        "--metapackage {params.singlem_metapackage} "
        "&> {resources.log_path}"

########################
### SingleM appraise ###
########################
rule singlem_appraise:
    input:
        reads = get_appraise_pipe_tables(),
        bins = output_dir + "/summarise/bins_summarised.otu_table.tsv",
    output:
        unbinned = temp(output_dir + "/appraise/unbinned_raw.otu_table.tsv"),
        binned = temp(output_dir + "/appraise/binned_raw.otu_table.tsv"),
    benchmark:
        benchmarks_dir + "/appraise/appraise.tsv"
    params:
        sequence_identity = config["appraise_sequence_identity"],
        singlem_metapackage = config["singlem_metapackage"],
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/appraise/appraise", attempt)
    shell:
        f"{pixi_run} -e singlem "
        "singlem appraise "
        "--metagenome-otu-tables {input.reads} "
        "--genome-otu-tables {input.bins} "
        "--metapackage {params.singlem_metapackage} "
        "--output-unaccounted-for-otu-table {output.unbinned} "
        "--output-binned-otu-table {output.binned} "
        "--imperfect "
        "--sequence-identity {params.sequence_identity} "
        "--output-found-in "
        "&> {resources.log_path}"

rule singlem_appraise_filtered:
    input:
        unbinned = output_dir + "/appraise/unbinned_raw.otu_table.tsv",
        binned = output_dir + "/appraise/binned_raw.otu_table.tsv",
    output:
        unbinned = output_dir + "/appraise/unbinned.otu_table.tsv",
        binned = output_dir + "/appraise/binned.otu_table.tsv",
    params:
        bad_package = "S3.18.EIF_2_alpha",
    localrule: True
    shell:
        "grep -v {params.bad_package} {input.unbinned} > {output.unbinned} && "
        "grep -v {params.bad_package} {input.binned} > {output.binned}"

#####################################
### Update appraise (alternative) ###
#####################################
rule update_appraise:
    input:
        unbinned = output_dir + "/appraise/unbinned_prior.otu_table.tsv",
        binned = output_dir + "/appraise/binned_prior.otu_table.tsv",
        bins = output_dir + "/summarise/new_bins_summarised.otu_table.tsv",
    output:
        unbinned = temp(output_dir + "/appraise/unbinned_raw.otu_table.tsv"),
        binned = temp(output_dir + "/appraise/binned_raw.otu_table.tsv"),
    benchmark:
        benchmarks_dir + "/appraise/appraise.tsv"
    params:
        sequence_identity = config["appraise_sequence_identity"],
        singlem_metapackage = config["singlem_metapackage"],
        new_binned = output_dir + "/appraise/binned_new.otu_table.tsv",
    threads: 64
    resources:
        mem_mb=get_mem_mb_input(multiplier=10, min_gb=16, max_gb=512),
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/appraise/appraise", attempt)
    shell:
        f"{pixi_run} -e singlem "
        "singlem appraise --stream-inputs "
        "--metagenome-otu-tables {input.unbinned} "
        "--genome-otu-tables {input.bins} "
        "--metapackage {params.singlem_metapackage} "
        "--output-unaccounted-for-otu-table {output.unbinned} "
        "--output-binned-otu-table {params.new_binned} "
        "--imperfect "
        "--sequence-identity {params.sequence_identity} "
        "--output-found-in "
        "--threads {threads} "
        "&> {resources.log_path} "
        "&& cat {input.binned} <(tail -n+2 {params.new_binned}) > {output.binned} "

###################################
### SingleM query (alternative) ###
###################################
num_reads = len(reads_1)
num_query_splits = 1 if num_reads < 101 else 100
def get_query_reads(wildcards):
    split = int(wildcards.split)
    start = split * (num_reads // num_query_splits)
    end = (split + 1) * (num_reads // num_query_splits) if split < num_query_splits - 1 else num_reads
    reads = list(reads_1.keys())[start:end]

    return expand(output_dir + "/pipe/{read}_read.otu_table.tsv", read=reads)

def get_query_queries(wildcards):
    split = int(wildcards.split)
    start = split * (num_reads // num_query_splits)
    end = (split + 1) * (num_reads // num_query_splits) if split < num_query_splits - 1 else num_reads
    reads = list(reads_1.keys())[start:end]

    return expand(output_dir + "/query/{read}_query.otu_table.tsv", read=reads)

rule query_processing_split:
    input:
        pipe_reads = get_query_reads,
        query_reads = get_query_queries,
    output:
        unbinned = temp(output_dir + "/appraise/unbinned_split_{split}.otu_table.tsv"),
        binned = temp(output_dir + "/appraise/binned_split_{split}.otu_table.tsv"),
    benchmark:
        benchmarks_dir + "/query/processing_split_{split}.tsv"
    params:
        script = scripts_dir + "/query_processing.py",
        sequence_identity = config["appraise_sequence_identity"],
        window_size = 60,
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 48),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/query/processing_split_{wildcards.split}", attempt)
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--query-reads {input.query_reads} "
        "--pipe-reads {input.pipe_reads} "
        "--binned {output.binned} "
        "--unbinned {output.unbinned} "
        "--sequence-identity {params.sequence_identity} "
        "--window-size {params.window_size} "
        "--threads {threads} "
        "--log {resources.log_path}"

rule query_processing:
    input:
        unbinned = expand(output_dir + "/appraise/unbinned_split_{split}.otu_table.tsv", split=range(num_query_splits)),
        binned = expand(output_dir + "/appraise/binned_split_{split}.otu_table.tsv", split=range(num_query_splits)),
    output:
        unbinned = temp(output_dir + "/appraise/unbinned_raw.otu_table.tsv"),
        binned = temp(output_dir + "/appraise/binned_raw.otu_table.tsv"),
    benchmark:
        benchmarks_dir + "/query/processing.tsv"
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 48),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/query/processing", attempt)
    shell:
        "echo 'Start' > {resources.log_path} && "
        "awk '(NR == 1 || FNR > 1)' {input.unbinned} > {output.unbinned} && "
        "echo 'Unbinned done' > {resources.log_path} && "
        "awk '(NR == 1 || FNR > 1)' {input.binned} > {output.binned} && "
        "echo 'Binned done' > {resources.log_path}"

################################
### No genomes (alternative) ###
################################
rule read_otu_table_list:
    input:
        reads = get_appraise_pipe_tables(),
    output:
        output_dir + "/lists/reads_otu_table_list.tsv",
    localrule: True
    run:
        with open(output[0], "w") as f:
            for read in input.reads:
                f.write(f"{read}\n")

rule remove_off_targets:
    input:
        output_dir + "/lists/reads_otu_table_list.tsv",
    output:
        output_dir + "/appraise/reads_cleaned.otu_table.tsv",
    benchmark:
        benchmarks_dir + "/appraise/remove_off_targets.tsv"
    params:
        singlem_metapackage = config["singlem_metapackage"]
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/appraise/remove_off_targets", attempt)
    shell:
        f"{pixi_run} -e singlem "
        "singlem summarise "
        "--input-otu-tables-list {input} "
        "--output-otu-table {output} "
        "--exclude-off-target-hits "
        "--metapackage {params.singlem_metapackage} "
        "&> {resources.log_path}"

rule no_genomes:
    input:
        reads = output_dir + "/appraise/reads_cleaned.otu_table.tsv",
    output:
        unbinned = temp(output_dir + "/appraise/unbinned_raw.otu_table.tsv") if config["no_genomes"] else [],
        binned = temp(output_dir + "/appraise/binned_raw.otu_table.tsv") if config["no_genomes"] else [],
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/appraise/appraise", attempt)
    params:
        script = scripts_dir + "/no_genomes.py",
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--reads {input.reads} "
        "--binned {output.binned} "
        "--unbinned {output.unbinned} "
        "--threads {threads} "
        "&> {resources.log_path}"

######################
### Target elusive ###
######################
rule get_reads_list:
    input:
        reads_1 = lambda wildcards: get_reads(wildcards).values(),
        reads_2 = lambda wildcards: get_reads(wildcards, forward=False).values()
    output:
        reads_1 = output_dir + "/lists/{version,.*}reads_1_list.tsv",
        reads_2 = output_dir + "/lists/{version,.*}reads_2_list.tsv",
    localrule: True
    run:
        with open(output.reads_1, "w") as f:
            for read in input.reads_1:
                f.write(f"{read}\n")
        with open(output.reads_2, "w") as f:
            for read in input.reads_2:
                f.write(f"{read}\n")

rule get_count_samples_list:
    output:
        output_dir + "/lists/{version,.*}count_samples_list.tsv",
    params:
        names = list(config["reads_1"].keys()),
    localrule: True
    run:
        with open(output[0], "w") as f:
            for read in params.names:
                f.write(f"{read}\n")

if long_reads:
    # Long reads exist somewhere in this run, so read_size.csv (consumed ancient()
    # by checkpoint cluster_graph) needs short+long bytes summed per sample.
    # count_bp_reads is restricted to the "unmapped_"/"qc_" versions (short-read-only
    # concepts with no long-read equivalent); the plain/"" version is produced by
    # count_bp_short_reads under a different filename, freeing "read_size.csv" up to
    # be combine_read_size's output instead, so pre-existing coassemble outputs with
    # an already-present read_size.csv (predating this feature) are never rebuilt.
    rule count_bp_reads:
        input:
            reads_1 = output_dir + "/lists/{version}reads_1_list.tsv",
            reads_2 = output_dir + "/lists/{version}reads_2_list.tsv",
            samples = output_dir + "/lists/{version}count_samples_list.tsv",
        output:
            output_dir + "/{version,.+}read_size.csv"
        params:
            cat = get_cat,
        threads: 8
        resources:
            mem_mb=get_mem_mb_fixed(8),
            runtime = get_runtime(base_hours = 24),
        shell:
            f"{pixi_run} -e general "
            "parallel --halt now,fail=1 -k -j {threads} "
            "set -o pipefail ';' "
            "echo -n {{1}}, '&&' "
            "{params.cat} {{2}} {{3}} '|' sed -n 2~4p '|' tr -d '\"\n\"' '|' wc -c "
            ":::: {input.samples} ::::+ {input.reads_1} ::::+ {input.reads_2} "
            "> {output}"

    rule count_bp_short_reads:
        input:
            reads_1 = output_dir + "/lists/reads_1_list.tsv",
            reads_2 = output_dir + "/lists/reads_2_list.tsv",
            samples = output_dir + "/lists/count_samples_list.tsv",
        output:
            output_dir + "/short_read_size.csv"
        params:
            cat = "zcat" if reads_1 and list(reads_1.values())[0].endswith(".gz") else "cat",
        threads: 8
        resources:
            mem_mb=get_mem_mb_fixed(8),
            runtime = get_runtime(base_hours = 24),
        shell:
            f"{pixi_run} -e general "
            "parallel --halt now,fail=1 -k -j {threads} "
            "set -o pipefail ';' "
            "echo -n {{1}}, '&&' "
            "{params.cat} {{2}} {{3}} '|' sed -n 2~4p '|' tr -d '\"\n\"' '|' wc -c "
            ":::: {input.samples} ::::+ {input.reads_1} ::::+ {input.reads_2} "
            "> {output}"

    rule get_long_reads_count_list:
        output:
            long_reads = output_dir + "/lists/long_reads_count_list.tsv",
            samples = output_dir + "/lists/long_reads_count_samples_list.tsv",
        params:
            long_reads = list(long_reads.values()),
            samples = list(long_reads.keys()),
        localrule: True
        run:
            with open(output.long_reads, "w") as f:
                for read in params.long_reads:
                    f.write(f"{read}\n")
            with open(output.samples, "w") as f:
                for sample in params.samples:
                    f.write(f"{sample}\n")

    rule count_bp_long_reads:
        input:
            long_reads = output_dir + "/lists/long_reads_count_list.tsv",
            samples = output_dir + "/lists/long_reads_count_samples_list.tsv",
        output:
            output_dir + "/long_read_size.csv"
        params:
            cat = get_cat_long(),
        threads: 8
        resources:
            mem_mb=get_mem_mb_fixed(8),
            runtime = get_runtime(base_hours = 24),
        shell:
            f"{pixi_run} -e general "
            "parallel --halt now,fail=1 -k -j {threads} "
            "set -o pipefail ';' "
            "echo -n {{1}}, '&&' "
            "{params.cat} {{2}} '|' sed -n 2~4p '|' tr -d '\"\n\"' '|' wc -c "
            ":::: {input.samples} ::::+ {input.long_reads} "
            "> {output}"

    rule combine_read_size:
        input:
            short_reads = output_dir + "/short_read_size.csv",
            long_reads = output_dir + "/long_read_size.csv",
        output:
            output_dir + "/read_size.csv"
        localrule: True
        run:
            # Samples with both short and long reads (matched) appear in both inputs;
            # their sizes are summed rather than added as separate rows.
            sizes = {}
            for path in [input.short_reads, input.long_reads]:
                with open(path) as f:
                    for line in f:
                        line = line.strip()
                        if not line:
                            continue
                        sample, size = line.split(",")
                        sizes[sample] = sizes.get(sample, 0) + int(size)
            with open(output[0], "w") as f:
                for sample, size in sizes.items():
                    f.write(f"{sample},{size}\n")
else:
    # No long reads anywhere in this run: keep the original, single-rule behaviour
    # so the DAG (and existing outputs/fixtures) are completely unchanged.
    rule count_bp_reads:
        input:
            reads_1 = output_dir + "/lists/{version}reads_1_list.tsv",
            reads_2 = output_dir + "/lists/{version}reads_2_list.tsv",
            samples = output_dir + "/lists/{version}count_samples_list.tsv",
        output:
            output_dir + "/{version,.*}read_size.csv"
        params:
            cat = get_cat,
        threads: 8
        resources:
            mem_mb=get_mem_mb_fixed(8),
            runtime = get_runtime(base_hours = 24),
        shell:
            f"{pixi_run} -e general "
            "parallel --halt now,fail=1 -k -j {threads} "
            "set -o pipefail ';' "
            "echo -n {{1}}, '&&' "
            "{params.cat} {{2}} {{3}} '|' sed -n 2~4p '|' tr -d '\"\n\"' '|' wc -c "
            ":::: {input.samples} ::::+ {input.reads_1} ::::+ {input.reads_2} "
            "> {output}"

rule get_abundance_weighted_samples_list:
    output:
        output_dir + "/lists/abundance_weighted_samples_list.tsv",
    params:
        samples = config["abundance_weighted_samples"],
    localrule: True
    run:
        with open(output[0], "w") as f:
            for sample in params.samples:
                f.write(f"{sample}\n")

rule abundance_weighting:
    input:
        unbinned = output_dir + "/appraise/unbinned.otu_table.tsv",
        binned = output_dir + "/appraise/binned.otu_table.tsv",
        samples = output_dir + "/lists/abundance_weighted_samples_list.tsv",
    output:
        weighted = output_dir + "/appraise/weighted.otu_table.tsv"
    threads: 64
    params:
        script = scripts_dir + "/abundance_weighting.py",
    resources:
        mem_mb=get_mem_mb_input(multiplier=10, min_gb=16, max_gb=512),
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/appraise/abundance_weighting", attempt)
    benchmark:
        benchmarks_dir + "/appraise/abundance_weighting.tsv"
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--unbinned {input.unbinned} "
        "--binned {input.binned} "
        "--weighted {output.weighted} "
        "--samples {input.samples} "
        "--threads {threads} "
        "--log {resources.log_path}"

rule sketch_samples:
    input:
        unbinned = output_dir + "/appraise/unbinned.otu_table.tsv",
    output:
        sketch = output_dir + "/sketch/samples.sig"
    params:
        script = scripts_dir + "/sketch_samples.py",
        taxa_of_interest = config["taxa_of_interest"],
        exclude_taxa = config["exclude_taxa"],
    threads: 64
    benchmark:
        benchmarks_dir + "/precluster/sketching.tsv"
    resources:
        mem_mb=get_mem_mb_input(multiplier=10, min_gb=16, max_gb=512),
        runtime = get_runtime(base_hours = 96),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/precluster/sketching", attempt)
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--unbinned {input.unbinned} "
        "--sketch {output.sketch} "
        "--taxa-of-interest {params.taxa_of_interest:q} "
        "--exclude-taxa {params.exclude_taxa:q} "
        "--threads {threads} "
        "--log {resources.log_path}"

rule provided_distances:
    input:
        unbinned = output_dir + "/appraise/unbinned.otu_table.tsv",
    output:
        distance = output_dir + "/sketch/samples.csv" if config["precluster_distances"] else [],
    params:
        precluster_distances = config["precluster_distances"],
    threads: 1
    localrule: True
    shell:
        "cp {params.precluster_distances} {output.distance}"

rule distance_samples:
    input:
        sketch = output_dir + "/sketch/samples.sig",
    output:
        distance = output_dir + "/sketch/samples.csv"
    threads: 128
    resources:
        mem_mb=get_mem_mb_input(multiplier=10, min_gb=16, max_gb=1024),
        runtime = get_runtime(base_hours = 48),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/precluster/distance", attempt)
    benchmark:
        benchmarks_dir + "/precluster/distance.tsv"
    shell:
        f"{pixi_run} -e default "
        "sourmash scripts pairwise "
        "{input.sketch} "
        "-o {output.distance} "
        "-k 60 "
        "-s 1 "
        "-t 0.1 "
        "-c {threads} "
        "&> {resources.log_path} "

rule filter_distances:
    input:
        distance = output_dir + "/sketch/samples.csv",
    output:
        distance = output_dir + "/sketch/samples_filtered.csv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 12),
    params:
        min_distance = 0.1,
    shell:
        "awk 'BEGIN{{FS=OFS=\",\"}} $7 >= {params.min_distance}' "
        "{input.distance} > {output.distance}"

rule get_samples_list:
    output:
        output_dir + "/lists/samples_list.tsv",
    params:
        names = list(config["reads_1"].keys()) + [read for read in config.get("long_reads", {}).keys() if read not in config["reads_1"]],
    localrule: True
    run:
        with open(output[0], "w") as f:
            for read in params.names:
                f.write(f"{read}\n")

rule get_anchor_samples_list:
    output:
        output_dir + "/lists/anchor_samples_list.tsv",
    params:
        anchor_samples = config["anchor_samples"],
    localrule: True
    run:
        with open(output[0], "w") as f:
            for sample in params.anchor_samples:
                f.write(f"{sample}\n")

rule target_elusive:
    input:
        unbinned = output_dir + "/appraise/unbinned.otu_table.tsv",
        distances = output_dir + "/sketch/samples_filtered.csv" if config["kmer_precluster"] else [],
        samples = output_dir + "/lists/samples_list.tsv",
        anchor_samples = output_dir + "/lists/anchor_samples_list.tsv" if config["anchor_samples"] else [],
    output:
        output_edges = output_dir + "/target/elusive_edges.tsv",
        output_targets = output_dir + "/target/targets.tsv",
    params:
        script = scripts_dir + "/target_elusive.py",
        min_coassembly_coverage = config["min_coassembly_coverage"],
        max_coassembly_samples = config["max_coassembly_samples"],
        taxa_of_interest = config["taxa_of_interest"],
        exclude_taxa = config["exclude_taxa"],
        precluster_size = config["precluster_size"],
    threads: 64
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/target/target_elusive", attempt)
    benchmark:
        benchmarks_dir + "/target/target_elusive.tsv"
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--unbinned {input.unbinned} "
        "--distances {input.distances} "
        "--output-targets {output.output_targets} "
        "--output-edges {output.output_edges} "
        "--samples {input.samples} "
        "--anchor-samples {input.anchor_samples} "
        "--min-coassembly-coverage {params.min_coassembly_coverage} "
        "--max-coassembly-samples {params.max_coassembly_samples} "
        "--taxa-of-interest {params.taxa_of_interest:q} "
        "--exclude-taxa {params.exclude_taxa:q} "
        "--precluster-size {params.precluster_size} "
        "--threads {threads} "
        "--log {resources.log_path}"

rule target_weighting:
    input:
        targets = output_dir + "/target/targets.tsv",
        weighting = output_dir + "/appraise/weighted.otu_table.tsv" if config["abundance_weighted"] else [],
    output:
        targets_weighted = output_dir + "/target/targets_weighted.tsv",
    threads: 64
    params:
        script = scripts_dir + "/target_weighting.py",
    benchmark:
        benchmarks_dir + "/target/target_weighting.tsv"
    resources:
        mem_mb=get_mem_mb_input(multiplier=10, min_gb=16, max_gb=512),
        runtime = get_runtime(base_hours = 24),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/target/target_weighting", attempt)
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--targets {input.targets} "
        "--weighting {input.weighting} "
        "--targets-weighted {output.targets_weighted} "
        "--threads {threads} "
        "--log {resources.log_path}"

rule get_coassembly_samples:
    output:
        coassembly_samples = output_dir + "/lists/coassembly_samples_list.tsv",
    params:
        coassembly_samples = config["coassembly_samples"],
    localrule: True
    run:
        with open(output[0], "w") as f:
            for sample in params.coassembly_samples:
                f.write(f"{sample}\n")

rule get_exclude_coassemblies:
    output:
        exclude_coassemblies = output_dir + "/lists/exclude_coassemblies_list.tsv",
    params:
        exclude_coassemblies = config["exclude_coassemblies"],
    localrule: True
    run:
        with open(output[0], "w") as f:
            for coassembly in params.exclude_coassemblies:
                f.write(f"{coassembly}\n")

checkpoint cluster_graph:
    input:
        elusive_edges = output_dir + "/target/elusive_edges.tsv",
        read_size = ancient(output_dir + "/read_size.csv"),
        targets_weighted = output_dir + "/target/targets_weighted.tsv" if config["abundance_weighted"] else [],
        anchor_samples = output_dir + "/lists/anchor_samples_list.tsv" if config["anchor_samples"] else [],
        coassembly_samples = output_dir + "/lists/coassembly_samples_list.tsv" if config["coassembly_samples"] else [],
        exclude_coassemblies = output_dir + "/lists/exclude_coassemblies_list.tsv" if config["exclude_coassemblies"] else [],
    output:
        elusive_clusters = output_dir + "/target/elusive_clusters.tsv"
    params:
        script = scripts_dir + "/cluster_graph.py",
        max_coassembly_size = config["max_coassembly_size"] if config["max_coassembly_size"] else [],
        num_coassembly_samples = config["num_coassembly_samples"],
        max_coassembly_samples = config["max_coassembly_samples"],
        max_recovery_samples = config["max_recovery_samples"],
        single_assembly = config["single_assembly"],
        marginal_targets = config.get("marginal_targets", False),
        targets_per_gbp = config.get("targets_per_gbp", False),
    threads: 64
    resources:
        mem_mb=get_mem_mb_no_attempts,
        runtime = get_runtime(base_hours = 48),
        max_sample_combinations = lambda wildcards, attempt: config["max_sample_combinations"] if config["max_sample_combinations"] else 125 - attempt * 25,
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/target/cluster_graph", attempt)
    benchmark:
        benchmarks_dir + "/target/cluster_graph.tsv"
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--elusive-edges {input.elusive_edges} "
        "--read-size {input.read_size} "
        "--targets-weighted {input.targets_weighted} "
        "--elusive-clusters {output.elusive_clusters} "
        "--max-coassembly-size {params.max_coassembly_size} "
        "--max-coassembly-samples {params.max_coassembly_samples} "
        "--num-coassembly-samples {params.num_coassembly_samples} "
        "--max-recovery-samples {params.max_recovery_samples} "
        "--max-samples-combinations {resources.max_sample_combinations} "
        "--coassembly-samples {input.coassembly_samples} "
        "--exclude-coassemblies {input.exclude_coassemblies} "
        "--single-assembly {params.single_assembly} "
        "--anchor-samples {input.anchor_samples} "
        "--marginal-targets {params.marginal_targets} "
        "--targets-per-gbp {params.targets_per_gbp} "
        "--threads {threads} "
        "--log {resources.log_path}"

#######################
### SRA downloading ###
#######################
rule download_read:
    output:
        done = output_dir + "/sra/{read}.done",
    params:
        dir = output_dir + "/sra",
        name = "{read}",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 16),
        downloading = 1,
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/sra/kingfisher_{wildcards.read}", attempt)
    shell:
        "cd {params.dir} && "
        "rm -f {params.name}*.fastq.gz && "
        f"{pixi_run} -e kingfisher "
        "kingfisher get "
        "-r {params.name} "
        "-f fastq.gz "
        "-m ena-ftp prefetch ena-ascp aws-http aws-cp "
        "-t {threads} "
        "--download_threads {threads} "
        "&> {resources.log_path} "
        "&& touch {output.done}"

rule download_sra:
    input:
        expand(output_dir + "/sra/{read}.done", read=config["sra"]) if config["sra"] else [],
    output:
        output_dir + "/sra/all_done"
    localrule: True
    shell:
        "touch {output}"

rule mock_download_sra:
    output:
        directory(output_dir + "/sra") if config["mock_sra"] else []
    threads: 8
    params:
        sra_u = workflow.basedir + "/../../test/data/sra/" + config["sra"][0] + ".fastq.gz" if config["sra"] else "",
        sra_f = " ".join([workflow.basedir + "/../../test/data/sra/" + s + "_1.fastq.gz" for s in config["sra"][1:]]) if config["sra"] else "",
        sra_r = " ".join([workflow.basedir + "/../../test/data/sra/" + s + "_2.fastq.gz" for s in config["sra"][1:]]) if config["sra"] else "",
    localrule: True
    resources:
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/sra/kingfisher", attempt)
    shell:
        f"{pixi_run} -e kingfisher "
        "mkdir -p {output} && "
        "cp {params.sra_u} {params.sra_f} {params.sra_r} {output} "
        "&> {resources.log_path} "
        "&& sleep 1"

#####################################
### Map reads to matching genomes ###
#####################################
rule qc_reads:
    input:
        reads_1 = lambda wildcards: reads_1[wildcards.read],
        reads_2 = lambda wildcards: reads_2[wildcards.read],
    output:
        reads_1 = output_dir + "/qc/{read}_1.fastq.gz",
        reads_2 = output_dir + "/qc/{read}_2.fastq.gz",
        json = output_dir + "/qc/{read}.json",
        html = output_dir + "/qc/{read}.html",
    params:
        quality_cutoff = 15,
        unqualified_percent_limit = 40,
        min_length = 70,
    threads: 16
    resources:
        mem_mb=get_mem_mb_fixed(16),
        runtime = get_runtime(base_hours = 4),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/mapping/{wildcards.read}_qc", attempt)
    benchmark:
        benchmarks_dir + "/mapping/{read}_qc.tsv"
    shell:
        f"{pixi_run} -e fastp "
        "fastp "
        "-i {input.reads_1} "
        "-I {input.reads_2} "
        "-o {output.reads_1} "
        "-O {output.reads_2} "
        "-j {output.json} "
        "-h {output.html} "
        "-w {threads} "
        "-q {params.quality_cutoff} "
        "-u {params.unqualified_percent_limit} "
        "-l {params.min_length} "
        "&> {resources.log_path}"

rule get_genomes_named_list:
    output:
        output_dir + "/lists/genomes_named_list.tsv",
    params:
        genomes = config["genomes"],
    localrule: True
    run:
        with open(output[0], "w") as f:
            for genome, path in params.genomes.items():
                f.write(f"{genome}\t{path}\n")

rule collect_genomes:
    input:
        appraise_binned = output_dir + "/appraise/binned.otu_table.tsv",
        appraise_unbinned = output_dir + "/appraise/unbinned.otu_table.tsv",
        genomes = output_dir + "/lists/genomes_named_list.tsv",
    output:
        temp(output_dir + "/mapping/{read}_reference.fna"),
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 24),
    params:
        script = scripts_dir + "/collect_reference_bins.py",
        # With --file-hierarchy, {read} is a nested path; appraise tables hold the bare sample name
        sample = lambda wildcards: os.path.basename(wildcards.read),
        min_appraised = config["unmapping_min_appraised"],
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--appraise-binned {input.appraise_binned} "
        "--appraise-unbinned {input.appraise_unbinned} "
        "--genomes {input.genomes} "
        "--sample {params.sample} "
        "--min-appraised {params.min_appraised} "
        "--read {wildcards.read} "
        "--output {output}"

rule map_reads:
    input:
        reads_1 = lambda wildcards: reads_1[wildcards.read] if not config["run_qc"] else output_dir + "/qc/{read}_1.fastq.gz",
        reads_2 = lambda wildcards: reads_2[wildcards.read] if not config["run_qc"] else output_dir + "/qc/{read}_2.fastq.gz",
        genomes = output_dir + "/mapping/{read}_reference.fna",
    output:
        dir = temp(directory(output_dir + "/mapping/{read}_coverm")),
    threads: 32
    resources:
        mem_mb=get_mem_mb_fixed(64),
        runtime = get_runtime(base_hours = 12),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/mapping/{wildcards.read}_coverm", attempt)
    benchmark:
        benchmarks_dir + "/mapping/{read}_coverm.tsv"
    shell:
        f"{pixi_run} -e coverm "
        "coverm make "
        "-r {input.genomes} "
        "-1 {input.reads_1} "
        "-2 {input.reads_2} "
        "-o {output.dir} "
        "-t {threads} "
        "--mapper minimap2-sr "
        "&> {resources.log_path} "

rule filter_bam_files:
    input:
        output_dir + "/mapping/{read}_coverm",
    output:
        temp(output_dir + "/mapping/{read}_unmapped.bam"),
    params:
        genomes = lambda wildcards: os.path.basename(wildcards.read) + "_reference.fna",
        reads_1 = lambda wildcards: os.path.basename(reads_1[wildcards.read]) if not config["run_qc"] else os.path.basename(wildcards.read) + "_1.fastq.gz",
        sequence_identity = config["unmapping_max_identity"],
        alignment_percent = config["unmapping_max_alignment"],
    threads: 8
    resources:
        mem_mb=get_mem_mb_fixed(8),
        runtime = get_runtime(base_hours = 4),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/mapping/{wildcards.read}_filter", attempt)
    benchmark:
        benchmarks_dir + "/mapping/{read}_filter.tsv"
    shell:
        f"{pixi_run} -e coverm "
        "coverm filter "
        "-b {input}/{params.genomes}.{params.reads_1}.bam "
        "-o {output} "
        "--inverse "
        "--min-read-percent-identity-pair {params.sequence_identity} "
        "--min-read-aligned-percent-pair {params.alignment_percent} "
        "--proper-pairs-only "
        "--threads {threads} "
        "&> {resources.log_path}"

rule bam_to_fastq:
    input:
        output_dir + "/mapping/{read}_unmapped.bam",
    output:
        reads_1 = output_dir + "/mapping/{read}_unmapped.1.fq.gz",
        reads_2 = output_dir + "/mapping/{read}_unmapped.2.fq.gz",
    threads: 8
    resources:
        mem_mb=get_mem_mb_fixed(8),
        runtime = get_runtime(base_hours = 4),
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/mapping/{wildcards.read}_fastq", attempt)
    shell:
        f"{pixi_run} -e coverm "
        "samtools fastq "
        "-@ $(({threads} - 1)) "
        "{input} "
        "-1 {output.reads_1} "
        "-2 {output.reads_2} "
        "-0 /dev/null "
        "-s /dev/null "
        "-n "
        "&> {resources.log_path} "

rule finish_mapping:
    input:
        mapped_reads_1.values(),
        mapped_reads_2.values(),
    output:
        output_dir + "/mapping/done"
    localrule: True
    shell:
        "touch {output}"

rule finish_qc:
    input:
        qc_reads_1.values(),
        qc_reads_2.values(),
    output:
        output_dir + "/qc/done"
    localrule: True
    shell:
        "touch {output}"

##############################
### Create Aviary commands ###
##############################
rule get_reads_named_list:
    output:
        reads_1 = output_dir + "/lists/{version,.*}reads_1_named_list.tsv",
        reads_2 = output_dir + "/lists/{version,.*}reads_2_named_list.tsv",
    params:
        reads_1 = lambda wildcards: get_reads(wildcards),
        reads_2 = lambda wildcards: get_reads(wildcards, forward=False),
    localrule: True
    run:
        with open(output.reads_1, "w") as f:
            for sample, read in params.reads_1.items():
                f.write(f"{sample}\t{read}\n")
        with open(output.reads_2, "w") as f:
            for sample, read in params.reads_2.items():
                f.write(f"{sample}\t{read}\n")

rule get_long_reads_named_list:
    output:
        long_reads = output_dir + "/lists/long_reads_named_list.tsv",
    params:
        long_reads = long_reads,
    localrule: True
    run:
        with open(output.long_reads, "w") as f:
            for sample, read in params.long_reads.items():
                f.write(f"{sample}\t{read}\n")

rule aviary_commands:
    input:
        output_dir + "/mapping/done" if config["assemble_unmapped"] else output_dir + "/qc/done" if config["run_qc"] else [],
        elusive_clusters = output_dir + "/target/elusive_clusters.tsv",
        reads_1 = lambda wildcards: output_dir + "/lists/unmapped_reads_1_named_list.tsv" if config["assemble_unmapped"] else output_dir + "/lists/qc_reads_1_named_list.tsv" if config["run_qc"] else output_dir + "/lists/reads_1_named_list.tsv",
        reads_2 = lambda wildcards: output_dir + "/lists/unmapped_reads_2_named_list.tsv" if config["assemble_unmapped"] else output_dir + "/lists/qc_reads_2_named_list.tsv" if config["run_qc"] else output_dir + "/lists/reads_2_named_list.tsv",
        long_reads = output_dir + "/lists/long_reads_named_list.tsv",
    output:
        coassemble_commands = output_dir + "/commands/coassemble_commands.sh",
        recover_commands = output_dir + "/commands/recover_commands.sh"
    threads: 8
    params:
        script = scripts_dir + "/aviary_commands.py",
        dir = output_dir,
        assemble_memory = config["aviary_assemble_memory"],
        assemble_threads = config["aviary_assemble_threads"],
        recover_memory = config["aviary_recover_memory"],
        recover_threads = config["aviary_recover_threads"],
        speed = config["aviary_speed"],
        long_read_type = config["long_read_type"],
    localrule: True
    resources:
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/aviary_commands", attempt)
    shell:
        f"{pixi_run} -e default "
        "python3 {params.script} "
        "--elusive-clusters {input.elusive_clusters} "
        "--coassemble-commands {output.coassemble_commands} "
        "--recover-commands {output.recover_commands} "
        "--reads-1 {input.reads_1} "
        "--reads-2 {input.reads_2} "
        "--long-reads {input.long_reads} "
        "--long-read-type {params.long_read_type} "
        "--dir {params.dir} "
        "--assemble-threads {params.assemble_threads} "
        "--assemble-memory {params.assemble_memory} "
        "--recover-threads {params.recover_threads} "
        "--recover-memory {params.recover_memory} "
        "--speed {params.speed} "
        "--threads {threads} "
        "--log {resources.log_path}"

#########################################
### Run Aviary commands (alternative) ###
#########################################
def get_assemble_threads(wildcards, attempt):
    if config["assembly_strategy"] == DYNAMIC_ASSEMBLY_STRATEGY:
        # Attempt 1 with 32, 2 with 64, then 32 with Megahit
        current_threads = 64 if attempt == 2 else 32
    elif config["assembly_strategy"] == METASPADES_ASSEMBLY:
        current_threads = 32 * attempt
    elif config["assembly_strategy"] == MEGAHIT_ASSEMBLY:
        current_threads = 32 * attempt

    threads = min(int(config["aviary_assemble_threads"]), current_threads)

    return threads

def get_assemble_memory(wildcards, attempt, unit="GB"):
    if config["assembly_strategy"] == DYNAMIC_ASSEMBLY_STRATEGY:
        # Attempt 1 with 250GB, 2 with 500GB, then 250GB with Megahit
        current_mem = 500 if attempt == 2 else 250
    elif config["assembly_strategy"] == METASPADES_ASSEMBLY:
        current_mem = 250 * attempt
    elif config["assembly_strategy"] == MEGAHIT_ASSEMBLY:
        current_mem = 250 * attempt

    mem = min(int(config["aviary_assemble_memory"]), current_mem)
    mult = 1000 if unit == "MB" else 1

    return mem * mult

def get_assemble_assembler(wildcards, attempt):
    if config["assembly_strategy"] == DYNAMIC_ASSEMBLY_STRATEGY:
        # Attempt 1/2 with Metaspades, then Megahit
        return "" if attempt < 3 else "--use-megahit"
    elif config["assembly_strategy"] == METASPADES_ASSEMBLY:
        return ""
    elif config["assembly_strategy"] == MEGAHIT_ASSEMBLY:
        return "--use-megahit"

rule prior_assemble:
    output:
        dir = directory(output_dir + "/coassemble/{coassembly}/assemble") if config["prior_assemblies"] else [],
        assembly = output_dir + "/coassemble/{coassembly}/assemble/assembly/final_contigs.fasta" if config["prior_assemblies"] else [],
    params:
        prior_assembly = lambda wildcards: config["prior_assemblies"][wildcards.coassembly],
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = get_runtime(base_hours = 4),
    shell:
        "mkdir -p {output.dir} && "
        "cp {params.prior_assembly} {output.assembly}"

rule aviary_assemble:
    input:
        output_dir + "/mapping/done" if config["assemble_unmapped"] else output_dir + "/qc/done" if config["run_qc"] else [],
        elusive_clusters = output_dir + "/target/elusive_clusters.tsv",
    output:
        dir = directory(output_dir + "/coassemble/{coassembly}/assemble"),
        assembly = output_dir + "/coassemble/{coassembly}/assemble/assembly/final_contigs.fasta",
    params:
        shortreads = lambda wildcards: get_shortreads_param(wildcards),
        longreads = lambda wildcards: get_longreads_param(wildcards),
        dryrun = "--build" if config["build"] else "--dryrun" if config["aviary_dryrun"] else "",
        drymkdir = "&& mkdir -p "+output_dir+"/coassemble/{coassembly}/assemble/assembly" if config["aviary_dryrun"] else "",
        drytouch = "&& touch "+output_dir+"/coassemble/{coassembly}/assemble/assembly/final_contigs.fasta" if config["aviary_dryrun"] else "",
        tmpdir = f"TMPDIR={config['tmpdir']}" if config["tmpdir"] else "",
    threads: lambda wildcards, attempt: get_assemble_threads(wildcards, attempt)
    resources:
        mem_mb = lambda wildcards, attempt: get_assemble_memory(wildcards, attempt, unit="MB"),
        mem_gb = get_assemble_memory,
        runtime = get_runtime(base_hours = 96),
        assembler = get_assemble_assembler,
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/aviary/{wildcards.coassembly}_assemble", attempt)
    shell:
        "export GTDBTK_DATA_PATH=. && "
        "export CHECKM2DB=. && "
        "export EGGNOG_DATA_DIR=. && "
        "export METABULI_DB_PATH=. && "
        "export SINGLEM_METAPACKAGE_PATH=. && "
        "export CONDA_ENV_PATH=. && "
        f"{pixi_run} -e aviary "
        "{params.tmpdir} "
        "aviary assemble "
        "--coassemble "
        "{params.shortreads}"
        "{params.longreads}"
        "--output {output.dir} "
        "-n {threads} "
        "-t {threads} "
        "-m {resources.mem_gb} "
        "--skip-qc "
        "{resources.assembler} "
        "{params.dryrun} "
        "&> {resources.log_path} "
        "{params.drymkdir} "
        "{params.drytouch} "

rule aviary_recover:
    input:
        assembly = output_dir + "/coassemble/{coassembly}/assemble/assembly/final_contigs.fasta",
        elusive_clusters = output_dir + "/target/elusive_clusters.tsv" if not config["prior_assemblies"] else [],
    output:
        output_dir + "/coassemble/{coassembly}/recover.done",
    params:
        output = output_dir + "/coassemble/{coassembly}/recover",
        shortreads = lambda wildcards: get_shortreads_param(wildcards, recover=True),
        longreads = lambda wildcards: get_longreads_param(wildcards, recover=True),
        dryrun = "--build" if config["build"] else "--dryrun" if config["aviary_dryrun"] else "",
        gtdbtk = config["aviary_gtdbtk"] if config["aviary_gtdbtk"] else ".",
        checkm2 = config["aviary_checkm2"],
        metabuli = config["aviary_metabuli"] if config["aviary_metabuli"] else ".",
        singlem_metapackage = config["singlem_metapackage"],
        fast = "--binning-only --refinery-max-iterations 0" if config["aviary_speed"] == FAST_AVIARY_MODE else "",
        extra_binners = "--extra-binners " + " ".join(config["aviary_extra_binners"]) if config["aviary_extra_binners"] else "",
        skip_binners = "--skip-binners " + " ".join(config["aviary_skip_binners"]) if config["aviary_skip_binners"] else "",
        request_gpu = "--request-gpu" if config["aviary_request_gpu"] else "",
        snakemake_profile = f"--snakemake-profile {config['aviary_snakemake_profile']}" if config["aviary_snakemake_profile"] else "",
        retries = f"--cluster-retries {config['retries']}" if config["retries"] else "",
        tmpdir = f"TMPDIR={config['tmpdir']}" if config["tmpdir"] else "",
        threads = int(config["aviary_recover_threads"])
    localrule: True
    threads:
        1 if config["cluster_submission"] else int(config["aviary_recover_threads"])
    resources:
        mem_mb = int(config["aviary_recover_memory"])*1000,
        mem_gb = int(config["aviary_recover_memory"]),
        runtime = "168h",
        log_path=lambda wildcards, attempt: setup_log(f"{logs_dir}/aviary/{wildcards.coassembly}_recover", attempt)
    shell:
        "export CONDA_ENV_PATH=. && "
        f"{pixi_run} -e aviary "
        "{params.tmpdir} "
        "aviary recover "
        "--assembly {input.assembly} "
        "{params.shortreads}"
        "{params.longreads}"
        "--output {params.output} "
        "--checkm2-db-path {params.checkm2} "
        "{params.fast} "
        "{params.extra_binners} "
        "{params.skip_binners} "
        "{params.request_gpu} "
        "-n {params.threads} "
        "-t {params.threads} "
        "-m {resources.mem_gb} "
        "--skip-qc "
        "--gtdb-path {params.gtdbtk} "
        "--singlem-metapackage-path {params.singlem_metapackage} "
        "--checkm2-db-path {params.checkm2} "
        "--metabuli-db-path {params.metabuli} "
        "--eggnog-db-path . "
        "{params.snakemake_profile} "
        "{params.retries} "
        "{params.dryrun} "
        "&> {resources.log_path} "
        "&& touch {output} "

rule aviary_combine:
    input:
        get_coassemblies,
        elusive_clusters = output_dir + "/target/elusive_clusters.tsv",
        mapping = output_dir + "/mapping/done" if config["assemble_unmapped"] else [],
    output:
        output_dir + "/commands/done",
    localrule: True
    shell:
        "touch {output} "
