#!/usr/bin/env python3

from .__init__ import __version__
__author__ = "Samuel Aroney"

import os
import sys
import logging
import subprocess
import extern
import importlib.resources
import bird_tool_utils as btu
import polars as pl
import polars.selectors as cs
from polars.exceptions import NoDataError
from snakemake.common.configfile import load_configfile
from ruamel.yaml import YAML
import copy
import shutil
from binchicken.common import fasta_to_name, pixi_run, pixi_install, workflow_identifier, BIN_INFO_COLUMNS, CHECKM2_QUALITY_COLUMNS, ELUSIVE_EDGES_COLUMNS, ELUSIVE_CLUSTERS_COLUMNS
import re
import json
import threading

FAST_AVIARY_MODE = "fast"
COMPREHENSIVE_AVIARY_MODE = "comprehensive"
DYNAMIC_ASSEMBLY_STRATEGY = "dynamic"
METASPADES_ASSEMBLY = "metaspades"
MEGAHIT_ASSEMBLY = "megahit"
LONG_READ_TYPE_ONT = "ont"
LONG_READ_TYPES = ["ont", "ont_hq", "rs", "sq", "ccs", "hifi"]
PRECLUSTER_NEVER_MODE = "never"
PRECLUSTER_SIZE_DEP_MODE = "large"
PRECLUSTER_ALWAYS_MODE = "always"
HIERARCHY_NEVER_MODE = "never"
HIERARCHY_SIZE_DEP_MODE = "large"
HIERARCHY_SIZE_CUTOFF = 10000
HIERARCHY_ALWAYS_MODE = "always"

def build_reads_list(forward, reverse, no_sample_sort=False):
    if reverse:
        if len(forward) != len(reverse):
            raise Exception("Number of forward and reverse reads must be equal")
        forward_reads = {}
        reverse_reads = {}
        samples = zip(forward, reverse) if no_sample_sort else zip(sorted(forward), sorted(reverse))
        for forward, reverse in samples:
            joint_name = os.path.commonprefix(
                [os.path.basename(forward), os.path.basename(reverse)]
                )
            joint_name = joint_name.rstrip(r"_R|_|\.")

            if joint_name in forward_reads:
                raise Exception(f"Duplicate basename: {joint_name}")

            forward_reads[joint_name] = os.path.abspath(forward)
            reverse_reads[joint_name] = os.path.abspath(reverse)
    else:
        forward_reads = {}
        for read in forward:
            name = fasta_to_name(read)
            if name in forward_reads:
                raise Exception(f"Duplicate basename: {name}")
            forward_reads[name] = os.path.abspath(read)
        reverse_reads = None

    return forward_reads, reverse_reads

def make_config(template, output_dir, config_items):
    config_path = os.path.join(output_dir, "config.yaml")

    yaml = YAML()
    yaml.version = (1, 1)
    yaml.default_flow_style = False

    with importlib.resources.as_file(template) as f:
        config = yaml.load(f)

    for key, value in config_items.items():
        if value is not None:
            config[key] = value

    config = {"Bin_chicken_version": __version__, **config}

    with open(config_path, 'w') as f:
        yaml.dump(config, f)
    logging.info(f"Config file written to: {config_path}")

    return config_path

def load_config(config_path):
    yaml = YAML()
    yaml.version = (1, 1)
    yaml.default_flow_style = False

    with open(config_path) as f:
        config = yaml.load(f)

    return config

def copy_input(input, output, suppress=False):
    os.makedirs(os.path.dirname(output), exist_ok=True)

    if not suppress:
        logging.debug(f"Symbolic-linking input file {input} to {output}")

    try:
        os.symlink(input, output)
    except FileExistsError:
        os.remove(output)
        os.symlink(input, output)

def read_list(path):
    with open(path) as f:
        contents = [line.strip() for line in f]
    if not contents:
        raise Exception(f"Empty list at {path}")
    return contents

def parse_snakemake_errors(text: str):
    """Extract failed rule names from Snakemake output.

    Since Snakemake no longer reliably prints "log:" lines, we only
    capture the erroring rule names here; log discovery happens via the
    workflow's resources:log_path layout on disk.
    """
    rules = []
    for raw in text.splitlines():
        m = re.search(r"Error in rule (\S+):", raw)
        if m:
            rules.append(m.group(1))
    # Preserve order but dedupe
    seen = set()
    unique_rules = []
    for r in rules:
        if r not in seen:
            unique_rules.append(r)
            seen.add(r)
    return unique_rules

# Upper bound on how many log files a single failure dumps to stderr.
MAX_LOGS_TO_DUMP = 5

def parse_snakemake_external_jobids(text: str):
    """Map failed rule names to the external (cluster) job ids Snakemake reported.

    Under a cluster profile Snakemake prints, a few lines below "Error in rule X:",
    an "external_jobid:" line. For rules with no log of their own that job id is the
    only pointer to what actually went wrong, so surface it in the failure message.
    """
    jobids = {}
    current_rule = None
    for raw in text.splitlines():
        m_rule = re.search(r"Error in rule (\S+):", raw)
        if m_rule:
            current_rule = m_rule.group(1)
            continue
        if current_rule:
            m_job = re.search(r"external_jobid:\s*(\S+)", raw)
            if m_job:
                seen_for_rule = jobids.setdefault(current_rule, [])
                if m_job.group(1) not in seen_for_rule:
                    seen_for_rule.append(m_job.group(1))
                current_rule = None
    return jobids

def logs_dir_root_for_workflow(output_dir: str, workflow: str) -> str:
    wf_base = os.path.splitext(os.path.basename(workflow))[0]
    return os.path.join(output_dir, wf_base, "logs")

def find_logs_for_rule(rule_name: str, workflow: str, output_dir: str, wid: str | None = None):
    """Discover log files for a rule by parsing its resources:log_path in the Snakefile.

    Parameters
    - rule_name: Snakemake rule name
    - workflow: Snakefile name (e.g., 'coassemble.smk')
    - output_dir: snakemake working directory used by run_workflow
    - wid: workflow identifier subdirectory; defaults to binchicken.common.workflow_identifier

    Returns
    - None if the rule was located in the Snakefile but declares no `log_path`
      resource. Such a rule has no log of its own, and callers must report that
      rather than fall back to a broad search, which would return every other
      rule's logs and blame them on this rule.
    - otherwise a (possibly empty) list of log paths, newest wid and highest
      attempt first. Empty means the rule does declare a `log_path` but no files
      exist yet.
    """
    import glob

    wid = wid or workflow_identifier
    logs_root = logs_dir_root_for_workflow(output_dir, workflow)

    # Read the Snakefile before looking at disk: whether a rule declares a log_path is a
    # property of the workflow, not of whatever logs happen to exist.
    snakefile_path = os.path.join(os.path.dirname(__file__), "workflow", workflow)
    try:
        with open(snakefile_path, "r", encoding="utf-8", errors="replace") as sf:
            snake_txt = sf.read()
    except Exception:
        # Fallback to any logs for this workflow invocation if Snakefile unreadable
        snake_txt = ""

    patterns = []
    rule_found = False
    declares_log_path = False
    if snake_txt:
        # Extract the block for the rule
        block_re = re.compile(rf"(?ms)^rule\s+{re.escape(rule_name)}\s*:\s*(.*?)\n(?=rule\s+\w+:|$)")
        m_block = block_re.search(snake_txt)
        if m_block:
            rule_found = True
            block = m_block.group(1)
            # Find setup_log(f"{logs_dir}/...", attempt)
            m_log = re.search(r"log_path\s*=\s*lambda[^:]*:\s*setup_log\((.+?),\s*attempt\)", block, re.S)
            if m_log:
                declares_log_path = True
                arg = m_log.group(1)
                m_f = re.search(r"f[\"'](.+?)[\"']", arg, re.S)
                if m_f:
                    content = m_f.group(1)
                    # Replace placeholders
                    # {logs_dir} -> logs_root
                    content = content.replace("{logs_dir}", logs_root)
                    # Replace wildcards with glob star
                    content = re.sub(r"\{wildcards\.[^}]+\}", "*", content)
                    # Normalize duplicate slashes
                    content = re.sub(r"/+", "/", content)
                    # Build glob pattern to attempts; don't rely on exact wid as the
                    # Snakefile may import at a slightly different time. Prefer any wid.
                    patterns.append(os.path.join(content, "*", "attempt*.log"))

    # A rule that declares no log_path has no log to find. Say so distinctly instead of
    # falling through to the broad glob below, which matches every rule's logs and would
    # be reported as if they belonged to this rule.
    if rule_found and not declares_log_path:
        return None

    if not os.path.isdir(logs_root):
        return []

    # Fallback only when the rule could not be located, or its log_path could not be
    # parsed: there a broad search is the best guess available.
    if not patterns:
        # Fallback: search for any rule logs under logs_root
        patterns.append(os.path.join(logs_root, "**", "attempt*.log"))

    files = set()
    for pat in patterns:
        for f in glob.glob(pat, recursive=True):
            if os.path.isfile(f):
                files.add(os.path.abspath(f))

    # Prefer higher attempt numbers and newer wid directories. Keep deterministic order.
    def attempt_num(p):
        m = re.search(r"attempt(\d+)\.log$", os.path.basename(p))
        return int(m.group(1)) if m else -1
    def wid_dir_key(p):
        # parent dir name is the wid (e.g., 20250101_123456); lexical sort works
        return os.path.basename(os.path.dirname(p))

    return sorted(files, key=lambda p: (wid_dir_key(p), attempt_num(p)), reverse=True)

def run_workflow(config, workflow, output_dir, cores=16, dryrun=False,
                 profile=None, local_cores=1, retries=None,
                 snakemake_args=""):
    load_configfile(config)

    cmd = (
        "snakemake --snakefile {snakefile} --configfile '{config}' --directory {output_dir} "
        "{jobs} --rerun-triggers mtime --rerun-incomplete --keep-going --nolock "
        "{snakemake_args} "
        "{profile} {local} {retries} "
        "{dryrun} "
    ).format(
        pixi_run=pixi_run,
        snakefile=os.path.join(os.path.dirname(__file__), "workflow", workflow),
        config=config,
        output_dir=output_dir,
        jobs=f"--cores {cores}" if cores is not None else "--cores 1",
        profile="" if not profile else f"--profile {profile}",
        local=f"--local-cores {local_cores}",
        retries="" if (retries is None) else f"--retries {retries}",
        dryrun="--dryrun" if dryrun else "",
        snakemake_args=snakemake_args,
    )

    logging.info(f"Executing: {cmd}")
    # Stream stdout and stderr separately in real time while buffering for parsing
    combined_output = []
    out_buffer = []
    err_buffer = []
    proc = subprocess.Popen(
        cmd,
        shell=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1,
    )

    def _pump(stream, writer, buf):
        try:
            for line in stream:
                writer.write(line)
                writer.flush()
                buf.append(line)
                combined_output.append(line)
        finally:
            try:
                stream.close()
            except Exception:
                pass

    threads = []
    if proc.stdout is not None:
        t_out = threading.Thread(target=_pump, args=(proc.stdout, sys.stdout, out_buffer))
        t_out.daemon = True
        t_out.start()
        threads.append(t_out)
    if proc.stderr is not None:
        t_err = threading.Thread(target=_pump, args=(proc.stderr, sys.stderr, err_buffer))
        t_err.daemon = True
        t_err.start()
        threads.append(t_err)

    for t in threads:
        t.join()
    proc.wait()

    if proc.returncode == 0:
        return

    # On failure, parse errors and surface helpful diagnostics
    output_text = "".join(combined_output)
    failed_rules = parse_snakemake_errors(output_text)

    if not failed_rules:
        logging.error("Snakemake failed, but no rule-specific errors were parsed. See output above.")
        sys.exit(1)

    external_jobids = parse_snakemake_external_jobids(output_text)

    unique_logs = []
    seen = set()
    for rule in failed_rules:
        logs = find_logs_for_rule(rule, workflow, output_dir, workflow_identifier)
        if logs is None:
            # Rule declares no log_path, so there is nothing of its own to show.
            jobids = external_jobids.get(rule)
            pointer = (
                f" Snakemake reported external job id(s): {', '.join(jobids)}; check the "
                "scheduler log for those jobs."
                if jobids else
                " Check the snakemake output above for details."
            )
            logging.error(
                f"[{workflow_identifier}] Rule failed: {rule}; this rule declares no log_path, "
                f"so it has no log of its own.{pointer}"
            )
        elif logs:
            for lp in logs:
                logging.error(f"[{workflow_identifier}] Rule failed: {rule}; log: {lp}")
                if lp not in seen:
                    unique_logs.append(lp)
                    seen.add(lp)
        else:
            logs_root = logs_dir_root_for_workflow(output_dir, workflow)
            logging.error(f"[{workflow_identifier}] Rule failed: {rule}; no log files found under {logs_root}")

    # Dump log files to stderr. Cap this: dumping many logs buries the actual failure,
    # which is what made a real 155-sample failure unreadable (see BUG.md).
    if len(unique_logs) > MAX_LOGS_TO_DUMP:
        skipped = len(unique_logs) - MAX_LOGS_TO_DUMP
        sys.stderr.write(
            f"\n===== {len(unique_logs)} logs matched; dumping the first {MAX_LOGS_TO_DUMP}, "
            f"omitting {skipped}. Remaining paths were listed above. =====\n"
        )
        sys.stderr.flush()
    for lp in unique_logs[:MAX_LOGS_TO_DUMP]:
        try:
            with open(lp, "r", encoding="utf-8", errors="replace") as fh:
                sys.stderr.write(f"\n===== BEGIN LOG ({workflow_identifier}): {lp} =====\n")
                sys.stderr.write(fh.read())
                sys.stderr.write(f"\n===== END LOG ({workflow_identifier}): {lp} =====\n")
        except FileNotFoundError:
            sys.stderr.write(f"\n===== LOG NOT FOUND ({workflow_identifier}): {lp} =====\n")
        except Exception as e:
            sys.stderr.write(f"\n===== ERROR READING LOG ({workflow_identifier}) {lp}: {e} =====\n")
        sys.stderr.flush()

    sys.exit(1)

def download_sra(args):
    config_items = {
        "sra": args.forward,
        "reads_1": {},
        "reads_2": {},
        "snakemake_profile": args.snakemake_profile,
        "retries": args.retries,
        "tmpdir": args.tmp_dir,
    }

    config_path = make_config(
        importlib.resources.files("binchicken.config").joinpath("template_coassemble.yaml"),
        args.output,
        config_items
        )

    if "mock_sra=True" in args.snakemake_args:
        target_rule = "mock_download_sra --resources downloading=1"
    else:
        target_rule = f"download_sra --resources downloading={args.download_limit}"

    run_workflow(
        config = config_path,
        workflow = "coassemble.smk",
        output_dir = args.output,
        cores = args.cores,
        dryrun = args.dryrun,
        profile = args.snakemake_profile,
        local_cores = args.local_cores,
        retries = args.retries,
        snakemake_args = target_rule + " " + args.snakemake_args if args.snakemake_args else target_rule,
    )

    sra_dir = args.output + "/coassemble/sra/"
    SRA_SUFFIX = ".fastq.gz"
    expected_forward = [sra_dir + f + "_1" + SRA_SUFFIX for f in args.forward]
    expected_reverse = [sra_dir + f + "_2" + SRA_SUFFIX for f in args.forward]

    # Fix single file outputs if interleaved or error if unpaired
    if os.path.isfile(sra_dir + "single_ended.tsv"):
        with open(sra_dir + "single_ended.tsv") as f:
            single_ended = {line.split("\t")[0]: line.split("\t")[1].strip() for line in f.readlines()[1:]}
    else:
        single_ended = {}

    if not single_ended and not args.dryrun and args.sra != "build":
        for sra_name, f, r in zip(args.forward, expected_forward, expected_reverse):
            if os.path.isfile(f) & os.path.isfile(r):
                continue

            if os.path.isfile(f) | os.path.isfile(r):
                raise Exception(f"Mismatched downloads with {f} and {r}")

            # Built from the accession: replacing "_1" in the path would also hit directory names
            u = sra_dir + sra_name + SRA_SUFFIX
            if not os.path.isfile(u):
                raise Exception(f"Missing downloads: {f} and {r}")

            logging.info(f"Checking single-file download for interleaved: {u}")
            cmd = (
                "python {script} "
                "--input {input} "
                "--start-check-pairs {start_check_pairs} "
                "--end-check-pairs {end_check_pairs} "
                ).format(
                    script = importlib.resources.files("binchicken.workflow.scripts").joinpath("is_interleaved.py"),
                    input = u,
                    start_check_pairs = 5,
                    end_check_pairs = 5,
                )
            output = extern.run(cmd).strip().split("\t")

            if output[0] != "True":
                sra_name = os.path.basename(u).replace(SRA_SUFFIX, "")
                single_ended[sra_name] = output[1]
                logging.warning(f"Download {u} was not interleaved: {output[1]}")
                continue

            logging.info(f"Download {u} was interleaved: {output[1]}")
            logging.info(f"Deinterleaving {u}")
            cmd = (
                "gunzip -c {input} | "
                "paste - - - - - - - - | "
                "tee >(cut -f 1-4 | tr '\t' '\n' | pigz --best --processes {threads} > {output_f}) "
                "| cut -f 5-8 | tr '\t' '\n' | pigz --best --processes {threads} > {output_r}"
            ).format(
                input = u,
                output_f = f,
                output_r = r,
                threads = max(1, args.cores // 2),
            )
            extern.run(cmd)

    if single_ended:
        with open(sra_dir + "single_ended.tsv", "w") as f:
            f.write("sra\treason\n")
            for sra, reason in single_ended.items():
                f.write(f"{sra}\t{reason}\n")

        try:
            elusive_clusters_path = os.path.join(args.output, "coassemble", "target", "elusive_clusters.tsv")
            elusive_clusters = (
                pl.read_csv(elusive_clusters_path, separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
                .with_columns(
                    single_ended = pl.lit(list(single_ended)),
                    single_ended_samples =
                        pl.col("samples")
                        .str.split(",")
                        .list.eval(pl.element().is_in(single_ended.keys()))
                        .list.any(),
                    single_ended_recover_samples =
                        pl.col("recover_samples")
                        .str.split(",")
                        .list.eval(pl.element().is_in(single_ended.keys()))
                        .list.any(),
                    )
                .with_columns(
                    pl.col("recover_samples").str.split(",").list.set_difference("single_ended").list.join(","),
                )
            )

            single_ended_sample_coassemblies = (
                elusive_clusters
                .filter(pl.col("single_ended_samples"))
                .get_column("coassembly")
                .to_list()
            )
            for coassembly in single_ended_sample_coassemblies:
                logging.warning(f"Single-ended reads detected in assembly samples for coassembly: {coassembly}, skipping.")

            single_ended_recover_coassemblies = (
                elusive_clusters
                .filter(~pl.col("single_ended_samples"))
                .filter(pl.col("single_ended_recover_samples"))
                .get_column("coassembly")
                .to_list()
            )
            for coassembly in single_ended_recover_coassemblies:
                logging.warning(f"Single-ended reads detected in recovery samples for coassembly: {coassembly}. Removing those samples from recovery.")

            if elusive_clusters.filter(~pl.col("single_ended_samples")).height == 0:
                raise Exception("Single-ended reads detected. All coassemblies contain these reads.")

            os.remove(elusive_clusters_path)
            (
                elusive_clusters
                .filter(~pl.col("single_ended_samples"))
                .select(~cs.starts_with("single_ended"))
                .write_csv(elusive_clusters_path, separator="\t")
            )
        except FileNotFoundError:
            raise Exception("Single-ended reads detected. Remove from input SRA and try again.")

    # Need to convince Snakemake that the SRA data predates the completed outputs
    # Otherwise it will rerun all the rules with reason "updated input files"
    # Using Jan 1 2000 as pre-date
    sra_dir = args.output + "/coassemble/sra/"
    os.makedirs(sra_dir, exist_ok=True)
    for sra in [f + s for f in args.forward for s in ["_1", "_2"] if f not in single_ended]:
        subprocess.check_call(f"touch -t 200001011200 {sra_dir + sra + SRA_SUFFIX}", shell=True)

    forward = sorted([sra_dir + f for f in os.listdir(sra_dir) if f.endswith("_1" + SRA_SUFFIX)])
    reverse = sorted([sra_dir + f for f in os.listdir(sra_dir) if f.endswith("_2" + SRA_SUFFIX)])

    return forward, reverse

def download_long_sra(accessions, args):
    """Download long-read SRA/ENA run accessions (always single-ended, so none of the
    paired/interleave-detection logic in download_sra applies). Returns {accession: path}.
    """
    SRA_SUFFIX = ".fastq.gz"

    config_items = {
        "sra": accessions,
        "reads_1": {},
        "reads_2": {},
        "snakemake_profile": args.snakemake_profile,
        "retries": args.retries,
        "tmpdir": args.tmp_dir,
    }

    config_path = make_config(
        importlib.resources.files("binchicken.config").joinpath("template_coassemble.yaml"),
        args.output,
        config_items
        )

    if "mock_sra=True" in args.snakemake_args:
        # mock_download_sra's output is the shared sra/ directory itself (not per-accession),
        # and forcing it to rerun makes Snakemake rebuild that whole directory, wiping out
        # whatever a prior download_sra()/download_long_sra() call in this same output
        # directory (e.g. --sra for short reads) already placed there. Bypass the rule and
        # copy the mock fixtures directly instead, mirroring mock_download_sra's own logic.
        sra_dir = os.path.join(args.output, "coassemble", "sra")
        os.makedirs(sra_dir, exist_ok=True)
        mock_sra_dir = os.path.join(os.path.dirname(__file__), "..", "test", "data", "sra")
        if not args.dryrun:
            for accession in accessions:
                shutil.copy(
                    os.path.join(mock_sra_dir, f"{accession}.fastq.gz"),
                    os.path.join(sra_dir, f"{accession}.fastq.gz"),
                )
    else:
        # Target each accession's own .done file directly rather than the generic
        # download_sra rule, whose output (sra/all_done) is a single fixed marker shared
        # across calls -- targeting it would make this call a no-op if download_sra() (or
        # a prior download_long_sra() call) already ran once in this same output directory.
        targets = " ".join(f"{args.output}/coassemble/sra/{accession}.done" for accession in accessions)
        target_rule = f"{targets} --resources downloading={args.download_limit}"

        run_workflow(
            config = config_path,
            workflow = "coassemble.smk",
            output_dir = args.output,
            cores = args.cores,
            dryrun = args.dryrun,
            profile = args.snakemake_profile,
            local_cores = args.local_cores,
            retries = args.retries,
            snakemake_args = target_rule + " " + args.snakemake_args if args.snakemake_args else target_rule,
        )

    sra_dir = args.output + "/coassemble/sra/"
    downloaded = {accession: sra_dir + accession + SRA_SUFFIX for accession in accessions}

    if not args.dryrun:
        for accession, path in downloaded.items():
            if not os.path.isfile(path):
                raise Exception(f"Missing long-read download: {path}")
            # Pre-date, as in download_sra, so Snakemake doesn't see it as a fresh input
            subprocess.check_call(f"touch -t 200001011200 {path}", shell=True)

    return downloaded

def set_standard_args(args):
    args.singlem_metapackage = None
    args.sample_singlem = None
    args.sample_singlem_list = None
    args.sample_singlem_dir = None
    args.sample_query = None
    args.sample_query_list = None
    args.sample_query_dir = None
    args.sample_read_size = None
    args.sra_long_reads = None
    args.sra_long_reads_list = None
    args.short_long_read_pairs = None
    args.genome_transcripts = None
    args.genome_transcripts_list = None
    args.genome_singlem = None
    args.taxa_of_interest = None
    args.exclude_taxa = None
    args.appraise_sequence_identity = 1
    args.min_sequence_coverage = 1
    args.single_assembly = False
    args.no_genomes = False
    args.new_genomes = False
    args.exclude_coassemblies = None
    args.exclude_coassemblies_list = None
    args.num_coassembly_samples = 1
    args.max_coassembly_samples = None
    args.max_coassembly_size = None
    args.max_recovery_samples = 1
    args.max_sample_combinations = 100
    args.abundance_weighted = False
    args.abundance_weighted_samples_list = None
    args.abundance_weighted_samples = []
    args.marginal_targets = False
    args.targets_per_gbp = False
    args.kmer_precluster = PRECLUSTER_NEVER_MODE
    args.precluster_distances = None
    args.precluster_size = 100
    args.file_hierarchy = HIERARCHY_NEVER_MODE
    args.file_hierarchy_depth = 1
    args.file_hierarchy_chars = 1
    args.prodigal_meta = False

    return(args)

def evaluate_bins(aviary_outputs, checkm_version, min_completeness, max_contamination, iteration=None):
    logging.info(f"Evaluating bins using CheckM{str(checkm_version)} with completeness >= {str(min_completeness)} and contamination <= {str(max_contamination)}")
    recovered_bins = {
        os.path.basename(coassembly.rstrip("/")): 
            os.path.abspath(os.path.join(coassembly, "recover", "bins", "final_bins"))
            for coassembly in aviary_outputs
        }
    checkm_out_dict = {
        os.path.basename(coassembly.rstrip("/")): 
            os.path.abspath(os.path.join(coassembly, "recover", "bins", "checkm_minimal.tsv"))
            for coassembly in aviary_outputs
        }

    if checkm_version == 1:
        raise ValueError("CheckM1 is no longer supported. Please use CheckM2 for evaluation.")
    elif checkm_version == 2:
        completeness_col = "Completeness"
        contamination_col = "Contamination"
    elif checkm_version == "build":
        logging.info("Mock bins for Bin Chicken build")
        return {"iteration_0-coassembly_0-0": os.path.join(aviary_outputs[0], "iteration_0-coassembly_0-0.fna")}
    else:
        raise ValueError("Invalid CheckM version")

    coassembly_bins = {}
    for coassembly in checkm_out_dict:
        checkm_out = pl.read_csv(checkm_out_dict[coassembly], separator="\t")
        passed_bins = checkm_out.filter(
            (pl.col(completeness_col) >= min_completeness) & (pl.col(contamination_col) <= max_contamination),
        ).get_column("Name"
        ).to_list()
        coassembly_bins[coassembly] = passed_bins

    if iteration:
        return {"-".join(["iteration_" + iteration, c, str(i)]): os.path.join(recovered_bins[c], b + ".fna") for c in coassembly_bins for i, b in enumerate(coassembly_bins[c])}
    else:
        return {"-".join([c, str(i)]): os.path.join(recovered_bins[c], b + ".fna") for c in coassembly_bins for i, b in enumerate(coassembly_bins[c])}

def select_bins_from_recovered(recovered_bins_dir, min_completeness, max_contamination):
    quality_report_path = os.path.join(recovered_bins_dir, "quality_report.tsv")
    try:
        df = (
            pl.read_csv(quality_report_path, separator="\t", schema_overrides=CHECKM2_QUALITY_COLUMNS)
            .with_columns(
                pl.col("Completeness").cast(pl.Float64, strict=False),
                pl.col("Contamination").cast(pl.Float64, strict=False),
            )
        )
    except Exception as e:
        logging.warning(f"No recovered_bins metadata found at {recovered_bins_dir}: {e}")
        return {}

    if df.is_empty():
        logging.warning(f"No bins passing completeness/contamination cutoffs found at {recovered_bins_dir}")
        return {}

    passing_genomes = (
        df
        .filter(pl.col("Completeness") >= float(min_completeness))
        .filter(pl.col("Contamination") <= float(max_contamination))
        .get_column("Name")
        .to_list()
    )

    bins = {}
    for name in passing_genomes:
        bins[name] = os.path.abspath(os.path.join(recovered_bins_dir, "bins", name + ".fna"))

    return bins

def check_prior_assemblies(prior_assemblies, inputs):
    mismatched_groups = (
        prior_assemblies
        .join(pl.DataFrame({"name": inputs}), on="name", how="full", suffix="_input")
    )

    missing_assemblies = mismatched_groups.filter(pl.col("name").is_null())
    extra_assemblies = mismatched_groups.filter(pl.col("name_input").is_null())
    if missing_assemblies.height > 0:
        missing_assemblies = " ".join(missing_assemblies.sort("name_input").get_column("name_input").to_list())
        raise ValueError(f"Samples/coassemblies missing assemblies in prior assemblies: {missing_assemblies}")
    elif extra_assemblies.height > 0:
        extra_assemblies = " ".join(extra_assemblies.sort("name").get_column("name").to_list())
        raise ValueError(f"Extra assemblies not matching any samples/coassemblies in prior assemblies: {extra_assemblies}")

    return {row[0]: os.path.abspath(row[1]) for row in prior_assemblies.iter_rows()}

def extract_recovered_bins(elusive_clusters_path, recovered_bins_dir, bin_prov_path, final_bin_info_path, checkm2_quality_path, coassembly_dir, iteration=None):
    logging.info("Extracting recovered bins...")
    expected_coassemblies = (
        pl.read_csv(elusive_clusters_path, separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
        .get_column("coassembly")
        .unique()
        .to_list()
    )

    bin_infos = []
    for coassembly in sorted(expected_coassemblies):
        bins_dir = os.path.join(coassembly_dir, coassembly, "recover", "bins")
        if not os.path.isdir(bins_dir):
            logging.warning(f"No Aviary outputs found for {coassembly}; expected at {bins_dir}")
            continue

        bin_info_path = os.path.join(bins_dir, "bin_info.tsv")
        if not os.path.isfile(bin_info_path):
            logging.warning(f"No Aviary bin_info.tsv found for {coassembly}; expected at {bin_info_path}")
            continue
        try:
            name_prefix = f"binchicken_it{iteration}_{coassembly}." if iteration else f"binchicken_{coassembly}."
            bin_info = (
                pl.read_csv(bin_info_path, separator="\t", schema_overrides=BIN_INFO_COLUMNS)
                .with_row_index("index")
                .with_columns(
                    binner = pl.col("Name").str.extract(r"(^[^_.]+_)").str.replace(r"_", ""),
                    bin_source = pl.concat_str(pl.lit(bins_dir + "/final_bins/"), pl.col("Name"), pl.lit(".fna")),
                    new_name = pl.concat_str(pl.lit(name_prefix), (pl.col("index") + 1).cast(pl.Utf8))
                )
            )
        except Exception as e:
            logging.warning(f"Failed to read Aviary bin_info.tsv for {coassembly} at {bin_info_path}: {e}")
            continue

        if bin_info.height == 0:
            logging.warning(f"No bins found in Aviary bin_info.tsv for {coassembly} at {bin_info_path}")
            continue

        bin_infos.append(bin_info)

    if bin_infos:
        recovered_bins = pl.concat(bin_infos)
        os.makedirs(os.path.join(recovered_bins_dir, "bins"), exist_ok=True)
        recovered = (
            recovered_bins
            .with_columns(
                bin_dest = pl.concat_str(pl.lit(recovered_bins_dir + "/bins/"), pl.col("new_name"), pl.lit(".fna")),
                )
            .with_columns(
                copied = pl.struct(["bin_source", "bin_dest"]).map_elements(lambda x: copy_input(x["bin_source"], x["bin_dest"]), return_dtype=pl.Utf8),
                )
        )

        (
            recovered
            .select("Name", "bin_source", "new_name", "binner")
            .write_csv(bin_prov_path, separator="\t")
        )

        (
            recovered
            .drop("Name")
            .rename({"new_name": "Name"})
            .select(BIN_INFO_COLUMNS.keys())
            .write_csv(final_bin_info_path, separator="\t")
        )

        (
            recovered
            .drop("Name")
            .rename({"new_name": "Name"})
            .select(CHECKM2_QUALITY_COLUMNS.keys())
            .write_csv(checkm2_quality_path, separator="\t")
        )

        logging.info(f"Recovered {recovered_bins.height} bins to {recovered_bins_dir}")
    else:
        logging.info("No recovered bins found to extract.")

def coassemble(args, iteration=None):
    logging.info("Loading sample info")
    if args.sra:
        args.forward, args.reverse = download_sra(args)
        args.run_qc = True
    if args.forward_list:
        args.forward = read_list(args.forward_list)
    if args.reverse_list:
        args.reverse = read_list(args.reverse_list)
    if args.forward:
        forward_reads, reverse_reads = build_reads_list(args.forward, args.reverse, args.no_sample_sort)
    else:
        forward_reads, reverse_reads = {}, {}

    if args.long_reads_list:
        args.long_reads = read_list(args.long_reads_list)
    if args.long_reads:
        long_reads, _ = build_reads_list(args.long_reads, None, args.no_sample_sort)
        unmatched_long_reads = [s for s in long_reads if s not in forward_reads]
        if unmatched_long_reads:
            logging.info(f"Long reads sample name(s) do not match any forward/reverse sample, treating as long-read-only sample(s): {', '.join(sorted(unmatched_long_reads))}")
    else:
        long_reads = {}

    if args.sra_long_reads_list:
        args.sra_long_reads = read_list(args.sra_long_reads_list)
    if args.sra_long_reads:
        # Always long-read-only: Illumina/Nanopore runs of one physical sample always have
        # different SRA/ENA accessions, so no attempt is made to match these by name.
        long_reads.update(download_long_sra(args.sra_long_reads, args))

    if args.short_long_read_pairs:
        pairs = []
        with open(args.short_long_read_pairs) as f:
            next(f)  # header
            for line in f:
                if not line.strip():
                    continue
                sample, value = line.rstrip("\n").split("\t")
                pairs.append((sample, value))

        # Each value may be a local file path or an SRA/ENA accession to download,
        # regardless of whether --sra/--sra-long-reads were used.
        to_download = [value for _, value in pairs if not os.path.isfile(value)]
        downloaded = download_long_sra(to_download, args) if to_download else {}

        for sample, value in pairs:
            # Explicit pairing bypasses the filename-derived matching above entirely.
            long_reads[sample] = os.path.abspath(value) if os.path.isfile(value) else downloaded[value]

    if args.sample_singlem_list:
        args.sample_singlem = read_list(args.sample_singlem_list)
    if args.sample_singlem:
        for table in args.sample_singlem:
            copy_input(
                os.path.abspath(table),
                os.path.join(args.output, "coassemble", "pipe", os.path.basename(table))
            )
    if args.sample_singlem_dir:
        copy_input(
            os.path.abspath(args.sample_singlem_dir),
            os.path.join(args.output, "coassemble", "pipe")
        )
    if args.sample_query_list:
        args.sample_query = read_list(args.sample_query_list)
    if args.sample_query:
        for table in args.sample_query:
            copy_input(
                os.path.abspath(table),
                os.path.join(args.output, "coassemble", "query", os.path.basename(table))
            )
    if args.sample_query_dir:
        copy_input(
            os.path.abspath(args.sample_query_dir),
            os.path.join(args.output, "coassemble", "query")
        )
    if args.sample_read_size:
        copy_input(
            os.path.abspath(args.sample_read_size),
            os.path.join(args.output, "coassemble", "read_size.csv"),
        )

    if args.coassembly_samples_list:
        args.coassembly_samples = read_list(args.coassembly_samples_list)

    if args.anchor_samples_list:
        args.anchor_samples = read_list(args.anchor_samples_list)

    if args.exclude_coassemblies_list:
        args.exclude_coassemblies = read_list(args.exclude_coassemblies_list)

    if args.abundance_weighted_samples_list:
        args.abundance_weighted_samples = read_list(args.abundance_weighted_samples_list)

    logging.info("Loading genome info")
    if args.genomes_list:
        args.genomes = read_list(args.genomes_list)
    if args.genomes:
        genomes = {
            os.path.splitext(os.path.basename(genome))[0]: os.path.abspath(genome) for genome in args.genomes
            }
    if args.genome_transcripts_list:
        args.genome_transcripts = read_list(args.genome_transcripts_list)
    if args.genome_transcripts:
        for tr in args.genome_transcripts:
            copy_input(
                os.path.abspath(tr),
                os.path.join(args.output, "coassemble", "transcripts", os.path.basename(tr)),
                suppress=True,
            )
    if args.genome_singlem:
        copy_input(
            os.path.abspath(args.genome_singlem),
            os.path.join(args.output, "coassemble", "summarise", "bins_summarised.otu_table.tsv")
        )
    if args.singlem_metapackage:
        metapackage = os.path.abspath(args.singlem_metapackage)
    else:
        try:
            metapackage = os.environ['SINGLEM_METAPACKAGE_PATH']
        except KeyError:
            metapackage = None

    try:
        args.new_genomes
    except AttributeError:
        args.new_genomes = None

    # Load other info
    if args.single_assembly:
        args.num_coassembly_samples = 1
        args.max_coassembly_samples = 1
        args.max_coassembly_size = None

    if args.kmer_precluster == PRECLUSTER_NEVER_MODE:
        kmer_precluster = False
    elif args.kmer_precluster == PRECLUSTER_SIZE_DEP_MODE:
        if len(forward_reads) > 1000:
            kmer_precluster = True
        else:
            kmer_precluster = False
    elif args.kmer_precluster == PRECLUSTER_ALWAYS_MODE:
        kmer_precluster = True
    else:
        raise ValueError(f"Invalid kmer precluster mode: {args.kmer_precluster}")

    if args.file_hierarchy == HIERARCHY_NEVER_MODE:
        file_hierarchy = False
    elif args.file_hierarchy == HIERARCHY_SIZE_DEP_MODE:
        if len(forward_reads) >= HIERARCHY_SIZE_CUTOFF:
            file_hierarchy = True
        else:
            file_hierarchy = False
    elif args.file_hierarchy == HIERARCHY_ALWAYS_MODE:
        file_hierarchy = True
    else:
        raise ValueError(f"Invalid file hierarchy mode: {args.file_hierarchy}")

    if not args.precluster_size:
        args.precluster_size = args.max_recovery_samples * 5

    if args.prior_assemblies:
        if args.single_assembly:
            logging.info("Preparing prior assemblies")
            prior_assemblies = pl.read_csv(args.prior_assemblies, separator="\t")

            input_samples = args.coassembly_samples if args.coassembly_samples else forward_reads.keys()
            prior_assemblies = check_prior_assemblies(prior_assemblies, input_samples)
        else:
            prior_assemblies = args.prior_assemblies

    try:
        build_status = args.build
    except AttributeError:
        build_status = False

    config_items = {
        # General config
        "reads_1": forward_reads,
        "reads_2": reverse_reads,
        "long_reads": long_reads,
        "long_read_type": args.long_read_type,
        "genomes": genomes if args.genomes else None,
        "provided_genome_otu_tables": getattr(args, "provided_genome_otu_tables", None),
        "singlem_metapackage": metapackage,
        "coassembly_samples": args.coassembly_samples,
        "anchor_samples": args.anchor_samples,
        # Clustering config
        "taxa_of_interest": args.taxa_of_interest if args.taxa_of_interest else None,
        "exclude_taxa": args.exclude_taxa if args.exclude_taxa else None,
        "appraise_sequence_identity": args.appraise_sequence_identity / 100 if args.appraise_sequence_identity > 1 else args.appraise_sequence_identity,
        "min_coassembly_coverage": args.min_sequence_coverage,
        "single_assembly": args.single_assembly,
        "no_genomes": args.no_genomes,
        "new_genomes": args.new_genomes,
        "exclude_coassemblies": args.exclude_coassemblies,
        "num_coassembly_samples": args.num_coassembly_samples,
        "max_coassembly_samples": args.max_coassembly_samples if args.max_coassembly_samples else args.num_coassembly_samples,
        "max_coassembly_size": None if args.max_coassembly_size == "None" else args.max_coassembly_size,
        "max_recovery_samples": args.max_recovery_samples,
        "max_sample_combinations": args.max_sample_combinations if args.max_sample_combinations else None,
        "abundance_weighted": args.abundance_weighted,
        "abundance_weighted_samples": args.abundance_weighted_samples,
        "marginal_targets": args.marginal_targets,
        "targets_per_gbp": args.targets_per_gbp,
        "kmer_precluster": kmer_precluster,
        "precluster_distances": args.precluster_distances,
        "precluster_size": args.precluster_size,
        "file_hierarchy": file_hierarchy,
        "file_hierarchy_depth": args.file_hierarchy_depth,
        "file_hierarchy_chars": args.file_hierarchy_chars,
        "prodigal_meta": args.prodigal_meta,
        # Coassembly config
        "assemble_unmapped": args.assemble_unmapped,
        "run_qc": args.run_qc,
        "unmapping_min_appraised": args.unmapping_min_appraised,
        "unmapping_max_identity": args.unmapping_max_identity,
        "unmapping_max_alignment": args.unmapping_max_alignment,
        "aviary_speed": args.aviary_speed,
        "assembly_strategy": args.assembly_strategy,
        "run_aviary": args.run_aviary,
        "prior_assemblies": prior_assemblies if args.prior_assemblies else {},
        "cluster_submission": args.cluster_submission,
        "aviary_gtdbtk": args.aviary_gtdbtk_db,
        "aviary_checkm2": args.aviary_checkm2_db,
        "aviary_metabuli": args.aviary_metabuli_db,
        "aviary_assemble_threads": args.aviary_assemble_cores,
        "aviary_assemble_memory": args.aviary_assemble_memory,
        "aviary_recover_threads": args.aviary_recover_cores,
        "aviary_recover_memory": args.aviary_recover_memory,
        "aviary_extra_binners": args.aviary_extra_binners,
        "aviary_skip_binners": args.aviary_skip_binners,
        "aviary_request_gpu": args.aviary_request_gpu,
        "snakemake_profile": args.snakemake_profile,
        "aviary_snakemake_profile": args.aviary_snakemake_profile,
        "retries": args.retries,
        "tmpdir": args.tmp_dir,
        "build": build_status,
    }

    config_path = make_config(
        importlib.resources.files("binchicken.config").joinpath("template_coassemble.yaml"),
        args.output,
        config_items
        )

    run_workflow(
        config = config_path,
        workflow = "coassemble.smk",
        output_dir = args.output,
        cores = args.cores,
        dryrun = args.dryrun,
        profile = args.snakemake_profile,
        local_cores = args.local_cores,
        retries = args.retries,
        snakemake_args = args.snakemake_args,
    )

    elusive_clusters_path = os.path.join(args.output, "coassemble", "target", "elusive_clusters.tsv")
    skip_bin_linking = False
    if args.immediate_submit and args.run_aviary and not args.dryrun:
        if os.path.exists(elusive_clusters_path):
            try:
                coassemblies = (
                    pl.read_csv(elusive_clusters_path, separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
                    .get_column("coassembly")
                    .unique()
                    .to_list()
                )
            except (FileNotFoundError, NoDataError):
                coassemblies = []

            if coassemblies:
                coassembly_dir = os.path.join(args.output, "coassemble", "coassemble")
                incomplete_coassemblies = [
                    c for c in coassemblies
                    if not os.path.exists(os.path.join(coassembly_dir, c, "recover", "bins", "bin_info.tsv"))
                ]
                if incomplete_coassemblies:
                    commands_done_path = os.path.join(args.output, "coassemble", "commands", "done")
                    if os.path.exists(commands_done_path):
                        os.remove(commands_done_path)
                    for coassembly in incomplete_coassemblies:
                        recover_done_path = os.path.join(coassembly_dir, coassembly, "recover.done")
                        if os.path.exists(recover_done_path):
                            os.remove(recover_done_path)
                    skip_bin_linking = True
                    logging.warning(f"Aviary bin_info.tsv not yet available in recover outputs: {incomplete_coassemblies}.")

    elusive_edges_path = os.path.join(args.output, "coassemble", "target", "elusive_edges.tsv")
    try:
        edge_samples = (
            pl.read_csv(elusive_edges_path, separator="\t", schema_overrides=ELUSIVE_EDGES_COLUMNS)
            .select(pl.col("samples").str.split(","))
            .explode("samples")
            .unique()
            .get_column("samples")
            .to_list()
        )
        unused_samples = [s for s in forward_reads.keys() if s not in edge_samples]
        if unused_samples:
            unused_samples_file = os.path.join(args.output, "coassemble", "target", "unused_samples.tsv")
            with open(unused_samples_file, "w") as f:
                f.write("\n".join(unused_samples))
            logging.warning(f"{len(unused_samples)} samples had no targets with sufficient combined coverage for coassembly prediction")
            logging.warning(f"These are recorded at {unused_samples_file}")
    except (FileNotFoundError, NoDataError):
        pass

    recovered_bins_dir = os.path.join(args.output, "recovered")
    bin_prov_path = os.path.join(recovered_bins_dir, "bin_provenance.tsv")
    final_bin_info_path = os.path.join(recovered_bins_dir, "bin_info.tsv")
    checkm2_quality_path = os.path.join(recovered_bins_dir, "quality_report.tsv")
    coassembly_dir = os.path.join(args.output, "coassemble", "coassemble")
    if args.run_aviary and not args.dryrun and os.path.exists(elusive_clusters_path) and not skip_bin_linking:
        extract_recovered_bins(elusive_clusters_path, recovered_bins_dir, bin_prov_path, final_bin_info_path, checkm2_quality_path, coassembly_dir, iteration)

    logging.info("---- Bin Chicken coassemble ----------------------------------------------------")
    logging.info(f"Bin Chicken coassemble complete.")
    if os.path.exists(elusive_clusters_path):
        elusive_clusters = pl.read_csv(elusive_clusters_path, separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
        sizes = ", ".join([f"{c} {s}-sample" for s,c in elusive_clusters.group_by("length").count().iter_rows()])
        logging.info(f"Identified {elusive_clusters.height} coassemblies, including {sizes}.")
    logging.info(f"Cluster summary at {os.path.join(args.output, 'coassemble', 'summary.tsv')}")
    logging.info(f"More details at {elusive_clusters_path}")
    if args.run_aviary:
        if args.dryrun:
            logging.info(f"Aviary outputs will be at {os.path.join(args.output, 'coassemble', 'coassemble')}")
        elif skip_bin_linking:
            logging.info(f"Some Aviary recovery jobs are incomplete. Likely due to `--immediate-submit`. Rerun binchicken coassemble when cluster jobs are finished.")
        else:
            logging.info(f"Bins recovered by Aviary are at {recovered_bins_dir}")
            logging.info(f"Bin provenance (source paths) at {bin_prov_path}")
            logging.info(f"Compiled bin info at {final_bin_info_path}")
            logging.info(f"CheckM2 quality summary at {checkm2_quality_path}")
            logging.info(f"Aviary outputs at {os.path.join(args.output, 'coassemble', 'coassemble')}")
    else:
        logging.info(f"Aviary commands for coassembly and recovery in shell scripts at {os.path.join(args.output, 'coassemble', 'commands')}")

def evaluate(args):
    logging.info("Loading Bin Chicken coassemble info")
    if args.coassemble_output:
        coassemble_dir = os.path.abspath(args.coassemble_output)
        coassemble_target_dir = os.path.join(coassemble_dir, "target")
        coassemble_appraise_dir = os.path.join(coassemble_dir, "appraise")

        args.coassemble_targets = os.path.join(coassemble_target_dir, "targets.tsv")
        args.coassemble_binned = os.path.join(coassemble_appraise_dir, "binned.otu_table.tsv")
        args.coassemble_elusive_edges = os.path.join(coassemble_target_dir, "elusive_edges.tsv")
        args.coassemble_elusive_clusters = os.path.join(coassemble_target_dir, "elusive_clusters.tsv")
        args.coassemble_summary = os.path.join(coassemble_dir, "summary.tsv")

    if args.new_genomes_list:
        args.new_genomes = read_list(args.new_genomes_list)

    # Prefer consolidated recovered_bins when available under prior coassemble_output
    bins = None
    if args.coassemble_output:
        prior_recovered = os.path.join(args.coassemble_output, "..", "recovered")
        if os.path.isdir(prior_recovered):
            logging.info("Using recovered dir from prior coassemble run")
            # Apply the same completeness/contamination thresholds as for --aviary-outputs
            bins = select_bins_from_recovered(prior_recovered, args.min_completeness, args.max_contamination)

    if bins is None or bins == {}:
        if args.aviary_outputs:
            bins = evaluate_bins(args.aviary_outputs, args.checkm_version, args.min_completeness, args.max_contamination)
        elif args.new_genomes:
            bins = {"-".join([args.coassembly_run, os.path.splitext(os.path.basename(g))[0]]): os.path.abspath(g) for g in args.new_genomes}
        else:
            raise Exception("Programming error: no bins to evaluate")

    if args.singlem_metapackage:
        metapackage = os.path.abspath(args.singlem_metapackage)
    else:
        metapackage = os.environ['SINGLEM_METAPACKAGE_PATH']

    if args.cluster:
        cluster_ani = args.cluster_ani / 100 if args.cluster_ani > 1 else args.cluster_ani
        if args.genomes_list:
            args.genomes = read_list(args.genomes_list)
        original_bins = [os.path.abspath(genome) for genome in args.genomes]
    else:
        cluster_ani = None
        original_bins = None

    config_items = {
        "targets": args.coassemble_targets,
        "binned": args.coassemble_binned,
        "elusive_edges": args.coassemble_elusive_edges,
        "elusive_clusters": args.coassemble_elusive_clusters,
        "coassemble_summary": args.coassemble_summary,
        "singlem_metapackage": metapackage,
        "recovered_bins": bins,
        "checkm_version": args.checkm_version,
        "min_completeness": args.min_completeness,
        "max_contamination": args.max_contamination,
        "cluster": cluster_ani,
        "original_bins": original_bins,
        "prodigal_meta": args.prodigal_meta,
        "snakemake_profile": args.snakemake_profile,
        "retries": args.retries,
        "tmpdir": args.tmp_dir,
    }

    config_path = make_config(
        importlib.resources.files("binchicken.config").joinpath("template_evaluate.yaml"),
        args.output,
        config_items,
    )

    run_workflow(
        config = config_path,
        workflow = "evaluate.smk",
        output_dir = args.output,
        cores = args.cores,
        dryrun = args.dryrun,
        profile = args.snakemake_profile,
        local_cores = args.local_cores,
        retries = args.retries,
        snakemake_args = args.snakemake_args,
    )

    logging.info("---- Bin Chicken evaluate ------------------------------------------------------")
    logging.info(f"Bin Chicken evaluate complete.")
    logging.info(f"Coassembly evaluation summary at {os.path.join(args.output, 'evaluate', 'evaluate', 'summary_stats.tsv')}")
    logging.info(f"Genome recovery breakdown by phyla at {os.path.join(args.output, 'evaluate', 'evaluate', 'plots', 'combined', 'phylum_recovered.png')}")

def update(args):
    if not ((args.genomes or args.genomes_list) and (args.forward or args.forward_list)):
        logging.info("Loading inputs from old config")
        config_path = os.path.join(args.coassemble_output, "..", "config.yaml")
        old_config = load_config(config_path)

        if not (args.genomes or args.genomes_list):
            try:
                args.genomes = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config["genomes"].items()]
                args.no_genomes = False
            except TypeError:
                args.no_genomes = True

        if not (args.forward or args.forward_list):
            if args.sra:
                args.forward = [k for k,_ in old_config["reads_1"].items()]
                args.reverse = [k for k,_ in old_config["reads_2"].items()]
            else:
                args.forward = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config["reads_1"].items()]
                args.reverse = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config["reads_2"].items()]

        if not (args.long_reads or args.long_reads_list):
            args.long_reads = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config.get("long_reads", {}).items()]

    logging.info("Loading Bin Chicken coassemble info")
    if args.coassemble_output:
        coassemble_dir = os.path.abspath(args.coassemble_output)
        coassemble_target_dir = os.path.join(coassemble_dir, "target")
        coassemble_appraise_dir = os.path.join(coassemble_dir, "appraise")

        args.coassemble_unbinned = os.path.join(coassemble_appraise_dir, "unbinned.otu_table.tsv")
        args.coassemble_binned = os.path.join(coassemble_appraise_dir, "binned.otu_table.tsv")
        args.coassemble_targets = os.path.join(coassemble_target_dir, "targets.tsv")
        args.coassemble_elusive_edges = os.path.join(coassemble_target_dir, "elusive_edges.tsv")
        args.coassemble_elusive_clusters = os.path.join(coassemble_target_dir, "elusive_clusters.tsv")
        args.sample_read_size = os.path.join(coassemble_dir, "read_size.csv")

        if args.run_qc:
            coassemble_qc = os.path.join(coassemble_dir, "qc")
            if os.path.exists(coassemble_qc):
                copy_input(
                    coassemble_qc,
                    os.path.join(args.output, "coassemble", "qc")
                )

    copy_input(
        os.path.abspath(args.coassemble_unbinned),
        os.path.join(args.output, "coassemble", "appraise", "unbinned.otu_table.tsv")
    )
    copy_input(
        os.path.abspath(args.coassemble_binned),
        os.path.join(args.output, "coassemble", "appraise", "binned.otu_table.tsv")
    )
    copy_input(
        os.path.abspath(args.coassemble_elusive_edges),
        os.path.join(args.output, "coassemble", "target", "elusive_edges.tsv")
    )
    copy_input(
        os.path.abspath(args.coassemble_targets),
        os.path.join(args.output, "coassemble", "target", "targets.tsv")
    )

    if args.coassemblies_list:
        args.coassemblies = read_list(args.coassemblies_list)

    if args.coassemble_elusive_clusters and not args.coassemblies:
        copy_input(
            os.path.abspath(args.coassemble_elusive_clusters),
            os.path.join(args.output, "coassemble", "target", "elusive_clusters.tsv")
        )
    elif args.coassemble_elusive_clusters and args.coassemblies:
        elusive_clusters = pl.read_csv(os.path.abspath(args.coassemble_elusive_clusters), separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
        elusive_clusters = elusive_clusters.filter(pl.col("coassembly").is_in(args.coassemblies))

        os.makedirs(os.path.join(args.output, "coassemble", "target"), exist_ok=True)
        # remove file before writing
        elusive_clusters_path = os.path.join(args.output, "coassemble", "target", "elusive_clusters.tsv")
        try:
            os.remove(elusive_clusters_path)
        except FileNotFoundError:
            pass
        elusive_clusters.write_csv(elusive_clusters_path, separator="\t")

    if args.sra and args.coassemble_elusive_clusters:
        if not args.coassemblies:
            elusive_clusters = pl.read_csv(os.path.abspath(args.coassemble_elusive_clusters), separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)

        sra_samples = (
            elusive_clusters
            .select(pl.col("recover_samples").str.split(","))
            .explode("recover_samples")
            .unique()
            .get_column("recover_samples")
            .to_list()
        )
        args.forward = [f for f in args.forward if f in sra_samples]
        args.reverse = args.forward

    if args.prior_assemblies:
        if args.coassemble_elusive_clusters:
            if not args.coassemblies:
                elusive_clusters = pl.read_csv(os.path.abspath(args.coassemble_elusive_clusters), separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)

            logging.info("Preparing prior assemblies")
            prior_assemblies = pl.read_csv(args.prior_assemblies, separator="\t")
            input_coassemblies = args.coassemblies if args.coassemblies else elusive_clusters.get_column("coassembly").to_list()

            prior_assemblies = check_prior_assemblies(prior_assemblies, input_coassemblies)
            args.prior_assemblies = prior_assemblies
        else:
            raise ValueError("Prior assemblies require elusive clusters")

    if hasattr(args, "sample_read_size") and args.sample_read_size:
        sample_read_size = args.sample_read_size
    else:
        sample_read_size = None

    if args.sra:
        args.forward, args.reverse = download_sra(args)
        args.run_qc = True
        args.sra = False

    if args.run_aviary:
        args.snakemake_args = "aviary_combine summary --rerun-triggers mtime " + args.snakemake_args if args.snakemake_args else "aviary_combine summary --rerun-triggers mtime"
    else:
        args.snakemake_args = "aviary_commands summary --rerun-triggers mtime " + args.snakemake_args if args.snakemake_args else "aviary_commands summary --rerun-triggers mtime"

    args = set_standard_args(args)
    args.sample_read_size = sample_read_size
    coassemble(args)

    logging.info("---- Bin Chicken update --------------------------------------------------------")
    logging.info(f"Bin Chicken update complete.")
    if not args.run_aviary:
        logging.info(f"Aviary commands for coassembly and recovery in shell scripts at {os.path.join(args.output, 'coassemble', 'commands')}")

def generate_genome_singlem(orig_args, new_genomes):
    args = copy.deepcopy(orig_args)
    args = set_standard_args(args)
    args.singlem_metapackage = orig_args.singlem_metapackage
    args.prodigal_meta = orig_args.prodigal_meta
    args.genomes = new_genomes + ["mock_genome"]
    # Its OTU table is copied in below, so the workflow must not try to generate it
    args.provided_genome_otu_tables = ["mock_genome"]

    args.output = os.path.join(orig_args.output, "mock")
    if not os.path.exists(args.output):
        os.makedirs(args.output)

    copy_input(
        os.path.abspath(orig_args.genome_singlem),
        os.path.join(args.output, "coassemble", "pipe", "mock_genome_bin.otu_table.tsv")
        )

    bins_summarised_path = os.path.join(args.output, "coassemble", "summarise", "bins_summarised.otu_table.tsv")
    if args.snakemake_args:
        args.snakemake_args = f" {bins_summarised_path} --rerun-triggers mtime " + args.snakemake_args
    else:
        args.snakemake_args = f"{bins_summarised_path} --rerun-triggers mtime "

    coassemble(args)

    return os.path.join(args.output, "coassemble", "summarise", "bins_summarised.otu_table.tsv")

def combine_genome_singlem(genome_singlem, new_genome_singlem, path):
    with open(path, "w") as f:
        with open(genome_singlem) as g:
            f.write(g.read())

        with open(new_genome_singlem) as g:
            g.readline()
            f.write(g.read())

def iterate(args):
    if not ((args.genomes or args.genomes_list) and (args.forward or args.forward_list)):
        logging.info("Loading inputs from old config")
        config_path = os.path.join(args.coassemble_output, "..", "config.yaml")
        old_config = None
        try:
            old_config = load_config(config_path)
        except FileNotFoundError:
            logging.warning(f"Previous config not found at {config_path}; proceeding without loading prior inputs")

        if old_config is not None:
            if not (args.genomes or args.genomes_list):
                if old_config["no_genomes"]:
                    args.genomes = []
                else:
                    args.genomes = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config["genomes"].items()]
                args.no_genomes = False
            if not (args.forward or args.forward_list):
                args.forward = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config["reads_1"].items()]
                args.reverse = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config["reads_2"].items()]
            if not (args.long_reads or args.long_reads_list):
                args.long_reads = [os.path.normpath(os.path.join(args.coassemble_output, "..", v)) for _,v in old_config.get("long_reads", {}).items()]

    if not args.aviary_outputs and not (args.new_genomes or args.new_genomes_list):
        aviary_output_path = os.path.join(args.coassemble_output, "coassemble")
        logging.info(f"Iterating on coassemblies from {aviary_output_path}")

        if os.path.isdir(aviary_output_path):
            coassemblies_run = os.listdir(aviary_output_path)
            args.aviary_outputs = [
                os.path.join(aviary_output_path, f) for f in coassemblies_run
                if not os.path.isfile(os.path.join(aviary_output_path, f))
            ]
        else:
            raise ValueError(f"Aviary outputs directories not found at {aviary_output_path}.\nEither these must be present, or new genomes must be provided with --new_genomes or --new_genomes_list")
    else:
        coassemblies_run = []

    if not args.sample_read_size:
        try:
            if args.coassemble_output:
                args.sample_read_size = os.path.join(args.coassemble_output, "read_size.csv")
        except (FileNotFoundError, NoDataError):
            pass

    logging.info("Evaluating new bins")
    if args.new_genomes_list:
        args.new_genomes = read_list(args.new_genomes_list)

    bins = None
    # Prefer bins consolidated in the prior coassemble run's recovered dir when available
    if args.coassemble_output:
        prior_recovered = os.path.join(args.coassemble_output, "..", "recovered")
        if os.path.isdir(prior_recovered):
            recovered_bins = select_bins_from_recovered(prior_recovered, args.min_completeness, args.max_contamination)
            if recovered_bins:
                logging.info("Using recovered folder from prior coassemble run")
                bins = recovered_bins
                new_genomes = list(bins.values())
                args.new_genomes = bins
            else:
                logging.warning(f"No usable bins in {prior_recovered}; falling back to Aviary outputs or --new-genomes")

    if bins is None and args.aviary_outputs:
        bins = evaluate_bins(args.aviary_outputs, args.checkm_version, args.min_completeness, args.max_contamination, args.iteration)
        # Link selected bins from the previous iteration into previous_bins (kept separate from this run's recovered dir)
        for bin in bins:
            copy_input(
                os.path.abspath(bins[bin]),
                os.path.join(args.output, "previous_bins", bin + ".fna")
            )
        new_genomes = [os.path.join(args.output, "previous_bins", bin + ".fna") for bin in bins]
        args.new_genomes = {os.path.splitext(os.path.basename(g))[0]: os.path.abspath(g) for g in new_genomes}

    if bins is None and args.new_genomes:
        # User provided new genomes directly
        bins = {os.path.splitext(os.path.basename(g))[0]: os.path.abspath(g) for g in args.new_genomes}
        new_genomes = list(bins.values())
        args.new_genomes = bins

    if bins is None or bins == {}:
        raise Exception("Programming error: no bins to evaluate")

    with open(os.path.join(args.output, "previous_bin_provenance.tsv"), "w") as f:
        f.writelines("\n".join(["\t".join([os.path.abspath(bins[bin]), bin + ".fna"]) for bin in bins]))

    if args.coassemble_output:
        logging.info("Processing previous Bin Chicken coassemble run")
        coassemble_appraise_dir = os.path.join(os.path.abspath(args.coassemble_output), "appraise")
        args.coassemble_unbinned = os.path.join(coassemble_appraise_dir, "unbinned.otu_table.tsv")
        args.coassemble_binned = os.path.join(coassemble_appraise_dir, "binned.otu_table.tsv")

        if args.exclude_coassemblies:
            additional_exclude_coassemblies = args.exclude_coassemblies
        else:
            additional_exclude_coassemblies = []

        elusive_clusters_path = os.path.join(args.coassemble_output, "target", "elusive_clusters.tsv")
        if os.path.isfile(elusive_clusters_path) and coassemblies_run:
            new_exclude_coassemblies = (
                pl.read_csv(elusive_clusters_path, separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
                .filter(pl.col("coassembly").is_in(coassemblies_run))
                .get_column("samples")
                .to_list()
            )
        else:
            new_exclude_coassemblies = []

        cumulative_path = os.path.join(args.coassemble_output, "target", "cumulative_coassemblies.tsv")
        if os.path.isfile(cumulative_path):
            with open(cumulative_path) as f:
                cumulative_exclude = f.read().splitlines()
        else:
            cumulative_exclude = []

        args.exclude_coassemblies = cumulative_exclude + new_exclude_coassemblies + additional_exclude_coassemblies

    try:
        args.coassemble_unbinned
    except AttributeError:
        args.coassemble_unbinned = None

    try:
        args.coassemble_binned
    except AttributeError:
        args.coassemble_binned = None

    prior_otu_tables = bool(args.coassemble_binned) & bool(args.coassemble_unbinned)

    if not prior_otu_tables and args.genome_singlem and not args.new_genome_singlem:
        args.genome_singlem = generate_genome_singlem(args, new_genomes)
    elif not prior_otu_tables and args.genome_singlem and args.new_genome_singlem:
        combined_genome_singlem = os.path.join(args.output, "coassemble", "pipe", "genome_singlem.otu_table.tsv")
        os.makedirs(os.path.dirname(combined_genome_singlem), exist_ok=True)
        combine_genome_singlem(args.genome_singlem, args.new_genome_singlem, combined_genome_singlem)
        args.genome_singlem = combined_genome_singlem
    elif args.new_genome_singlem:
        copy_input(
            os.path.abspath(args.new_genome_singlem),
            os.path.join(args.output, "coassemble", "summarise", "new_bins_summarised.otu_table.tsv")
        )

    if args.coassemble_unbinned and args.coassemble_binned:
        copy_input(
            os.path.abspath(args.coassemble_unbinned),
            os.path.join(args.output, "coassemble", "appraise", "unbinned_prior.otu_table.tsv")
        )
        copy_input(
            os.path.abspath(args.coassemble_binned),
            os.path.join(args.output, "coassemble", "appraise", "binned_prior.otu_table.tsv")
        )

    if args.genomes_list:
        args.genomes = read_list(args.genomes_list)
        args.genomes_list = None
    args.genomes += new_genomes

    coassemble(args, iteration=args.iteration)

    if args.exclude_coassemblies:
        cumulative_coassemblies = args.exclude_coassemblies
    else:
        cumulative_coassemblies = []

    target_path = os.path.join(args.output, "coassemble", "target")
    os.makedirs(target_path, exist_ok=True)
    with open(os.path.join(target_path, "cumulative_coassemblies.tsv"), "w") as f:
        f.write("\n".join(cumulative_coassemblies) + "\n")

    if args.elusive_clusters and not args.dryrun:
        new_cluster = pl.read_csv(os.path.join(target_path, "elusive_clusters.tsv"), separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
        for cluster in args.elusive_clusters:
            old_cluster = pl.read_csv(cluster, separator="\t", schema_overrides=ELUSIVE_CLUSTERS_COLUMNS)
            comb_cluster = new_cluster.join(old_cluster, on="samples", how="inner")

            if comb_cluster.height > 0:
                _ = comb_cluster.select(
                    pl.col("coassembly").map_elements(lambda x: logging.warning(f"{x} has been previously suggested"))
                    )
    elif not args.exclude_coassemblies:
        logging.warning("Suggested coassemblies may match those from previous iterations. To check, use `--elusive-clusters`.")
        logging.warning("To exclude, provide previous run with `--coassemble-output` or use `--exclude-coassembles`.")

    logging.info("---- Bin Chicken iterate -------------------------------------------------------")
    logging.info(f"Bin Chicken iterate complete.")
    logging.info(f"Cluster summary at {os.path.join(args.output, 'coassemble', 'summary.tsv')}")
    logging.info(f"More details at {os.path.join(args.output, 'coassemble', 'target', 'elusive_clusters.tsv')}")
    if args.run_aviary:
        logging.info(f"Aviary outputs at {os.path.join(args.output, 'coassemble', 'coassemble')}")
    else:
        logging.info(f"Aviary commands for coassembly and recovery in shell scripts at {os.path.join(args.output, 'coassemble', 'commands')}")

def set_env_state_variables(prefix, variables):
    """Merge variables into the env_vars of a conda/pixi environment's conda-meta/state file.

    This is the file `conda env config vars set` writes, and both conda and pixi apply its
    env_vars on activation, so conda itself is not needed. Returns False if prefix is not an
    environment (no conda-meta directory)."""
    meta_dir = os.path.join(prefix, "conda-meta")
    if not os.path.isdir(meta_dir):
        return False

    state_path = os.path.join(meta_dir, "state")
    state = {}
    if os.path.exists(state_path):
        with open(state_path) as f:
            content = f.read().strip()
        if content:
            state = json.loads(content)
    state.setdefault("env_vars", {}).update(variables)

    tmp_path = state_path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(state, f)
    os.replace(tmp_path, state_path)
    return True

def configure_variables(variables):
    """Set environment variables for this process, Bin Chicken's default pixi environment and
    the environment Bin Chicken was run from (conda or pixi, via CONDA_PREFIX)."""
    if not variables:
        return
    os.environ.update(variables)

    default_prefix = extern.run(f"{pixi_run} -e default printenv CONDA_PREFIX").strip().splitlines()[-1]
    if not set_env_state_variables(default_prefix, variables):
        raise ValueError(f"Bin Chicken's default pixi environment was not found at {default_prefix}")

    outer_prefix = os.environ.get("CONDA_PREFIX")
    if not outer_prefix:
        logging.warning(f"No active conda/pixi environment (CONDA_PREFIX unset), so {', '.join(variables)} were not set in the outer environment. These may need to be set manually.")
    elif os.path.realpath(outer_prefix) != os.path.realpath(default_prefix):
        if not set_env_state_variables(outer_prefix, variables):
            logging.warning(f"CONDA_PREFIX {outer_prefix} is not a conda/pixi environment, so {', '.join(variables)} were not set in the outer environment. These may need to be set manually.")

def build(args):
    output_dir = os.path.join(args.output, "build")
    shutil.rmtree(output_dir, ignore_errors=True)
    os.makedirs(output_dir, exist_ok=True)

    # Create pixi environments first: env variables are stored in the default environment,
    # and database downloads run in them with `pixi run --as-is`
    extern.run(pixi_install)

    # Setup env variables
    variables = {}
    if args.set_tmp_dir:
        variables["TMPDIR"] = args.set_tmp_dir

    if args.singlem_metapackage:
        variables["SINGLEM_METAPACKAGE_PATH"] = args.singlem_metapackage

    if args.gtdbtk_db:
        variables["GTDBTK_DATA_PATH"] = args.gtdbtk_db

    if args.checkm2_db:
        variables["CHECKM2DB"] = args.checkm2_db

    if args.metabuli_db:
        variables["METABULI_DB_PATH"] = args.metabuli_db

    configure_variables(variables)

    if not args.skip_aviary_envs:
        logging.info(f"Creating Aviary environments")
        gpu_arg = "--gpu" if args.build_gpu else ""
        extern.run(f"{pixi_run} -e aviary aviary build {gpu_arg}")

    # Download databases
    if args.download_databases:
        download_config = {
            "singlem_metapackage": False,
            "checkm2_db": False,
            "gtdbtk_db": False,
            "metabuli_db": False,
            "tmpdir": None,
        }

        if args.set_tmp_dir:
            download_config["tmpdir"] = args.set_tmp_dir

        if args.singlem_metapackage and not os.path.exists(args.singlem_metapackage):
            download_config["singlem_metapackage"] = args.singlem_metapackage

        if args.checkm2_db and not os.path.exists(args.checkm2_db):
            download_config["checkm2_db"] = args.checkm2_db

        if args.gtdbtk_db and not os.path.exists(args.gtdbtk_db):
            download_config["gtdbtk_db"] = args.gtdbtk_db

        if args.metabuli_db and not os.path.exists(args.metabuli_db):
            logging.error("Metabuli download not yet implemented")
            raise NotImplementedError("Metabuli download not yet implemented")

        if not any([v for k,v in download_config.items() if k != "tmpdir"]):
            logging.info("All databases already present")
        else:
            logging.info("Downloading databases")
            yaml = YAML()
            yaml.version = (1, 1)
            yaml.default_flow_style = False

            download_config_file = os.path.join(output_dir, "download_config.yaml")
            with open(download_config_file, 'w') as f:
                yaml.dump(download_config, f)

            run_workflow(
                config = download_config_file,
                workflow = "download.smk",
                output_dir = os.path.abspath(os.path.join(output_dir, "download")),
                cores = args.cores,
                dryrun = args.dryrun,
                profile = args.snakemake_profile,
                local_cores = args.local_cores,
                retries = args.retries,
                snakemake_args = args.snakemake_args,
            )

    logging.info("---- Bin Chicken build ---------------------------------------------------------")
    logging.info(f"Bin Chicken build complete.")

def main():
    main_parser = btu.BirdArgparser(program="Bin Chicken", version = __version__, program_invocation="binchicken",
        examples = {
            "coassemble": [
                btu.Example(
                    "cluster reads into proposed coassemblies",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ..."
                ),
                btu.Example(
                    "cluster reads into proposed coassemblies based on unbinned sequences",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --genomes genome_1.fna ..."
                ),
                btu.Example(
                    "cluster reads into proposed coassemblies based on unbinned sequences and coassemble only unbinned reads",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --genomes genome_1.fna ... --assemble-unmapped"
                ),
                btu.Example(
                    "cluster reads into proposed coassemblies based on unbinned sequences from a specific taxa",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --genomes genome_1.fna ... --taxa-of-interest \"p__Planctomycetota\""
                ),
                btu.Example(
                    "find relevant samples for differential coverage binning (no coassembly)",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --single-assembly"
                ),
                btu.Example(
                    "run proposed coassemblies through aviary with cluster submission",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --run-aviary "
                    "--snakemake-profile qsub --cluster-submission --local-cores 64 --cores 64"
                ),
                btu.Example(
                    "cluster reads into proposed coassemblies, combining long reads with short reads for Aviary assembly/recovery",
                    "binchicken coassemble --forward reads_1.1.fq ... --reverse reads_1.2.fq ... "
                    "--long-reads reads_1.long.fq ... --long-read-type ont"
                ),
                btu.Example(
                    "cluster reads into proposed coassemblies using long reads only, without any short reads",
                    "binchicken coassemble --long-reads reads_1.long.fq ... --long-read-type ont"
                ),
            ],
            "single": [
                btu.Example(
                    "find relevant samples for differential coverage binning (no coassembly)",
                    "binchicken single --forward reads_1.1.fq ... --reverse reads_1.2.fq ..."
                ),
                btu.Example(
                    "run proposed assemblies through aviary with cluster submission",
                    "binchicken single --forward reads_1.1.fq ... --reverse reads_1.2.fq ... --run-aviary "
                    "--snakemake-profile qsub --cluster-submission --local-cores 64 --cores 64"
                ),
            ],
            "evaluate": [
                btu.Example(
                    "evaluate a completed coassembly",
                    "binchicken evaluate --coassemble-output coassemble_dir --aviary-outputs coassembly_0_dir ..."
                ),
                btu.Example(
                    "evaluate a completed coassembly by providing genomes directly",
                    "binchicken evaluate --coassemble-output coassemble_dir --new-genomes genome_1.fna ... --coassembly-run coassembly_0"
                ),
            ],
            "update": [
                btu.Example(
                    "update previous run to run specific coassemblies",
                    "binchicken update --coassemble-output coassemble_dir --run-aviary --coassemblies coassembly_0 ..."
                ),
                btu.Example(
                    "update previous run to perform unmapping",
                    "binchicken update --coassemble-output coassemble_dir --assemble-unmapped"
                ),
                btu.Example(
                    "update previous run to download SRA reads",
                    "binchicken update --coassemble-output coassemble_dir --sra"
                ),
                btu.Example(
                    "update previous run to download SRA reads, perform unmapping and run specific coassemblies",
                    "binchicken update --coassemble-output coassemble_dir --sra --assemble-unmapped --run-aviary --coassemblies coassembly_0 ..."
                ),
            ],
            "iterate": [
                btu.Example(
                    "rerun coassemble, adding new bins to database",
                    "binchicken iterate --coassemble-output coassemble_dir"
                ),
                btu.Example(
                    "rerun coassemble, adding new bins to database, providing genomes directly",
                    "binchicken iterate --coassemble-output coassemble_dir --new-genomes new_genome_1.fna"
                ),
            ],
            "build": [
                btu.Example(
                    "create dependency environments",
                    "binchicken build"
                ),
                btu.Example(
                    "create dependency environments and setup environment variables for databases",
                    "binchicken build --singlem-metapackage metapackage --checkm2-db CheckM2 --gtdbtk-db GTDBtk"
                ),
                btu.Example(
                    "create dependency environments and download databases",
                    "binchicken build --singlem-metapackage metapackage --checkm2-db CheckM2 --download-databases"
                ),
            ],
        }
        )

    ###########################################################################
    def add_general_snakemake_options(argument_group):
        argument_group.add_argument("--output", help="Output directory [default: .]", default="./")
        cores_default = 1
        argument_group.add_argument("--cores", type=int, help=f"Maximum number of cores to use [default: {cores_default}]", default=cores_default)
        argument_group.add_argument("--dryrun", "--dry-run", action="store_true", help="dry run workflow")
        argument_group.add_argument("--snakemake-profile", default="",
                                    help="Snakemake profile (see https://snakemake.readthedocs.io/en/v7.32.3/executing/cli.html#profiles).\n"
                                         "Can be used to submit rules as jobs to cluster engine (see https://snakemake.readthedocs.io/en/v7.32.3/executing/cluster.html).")
        local_cores_default = 1
        argument_group.add_argument("--local-cores", type=int, help=f"Maximum number of cores to use on localrules when running in cluster mode [default: {local_cores_default}]", default=local_cores_default)
        retries_default = 3
        argument_group.add_argument("--retries", help=f"Number of times to retry a failed job [default: {retries_default}].", default=retries_default)
        argument_group.add_argument("--snakemake-args", help="Additional commands to be supplied to snakemake in the form of a space-prefixed single string e.g. \" --quiet\"", default="")
        argument_group.add_argument("--tmp-dir", help="Path to temporary directory. [default: no default]")

    def add_base_arguments(argument_group):
        argument_group.add_argument("--forward", "--reads", "--sequences", nargs='+', help="input forward/unpaired nucleotide read sequence(s). Reads will be sorted before matching with reverse reads unless --no-sample-sort is specified.")
        argument_group.add_argument("--forward-list", "--reads-list", "--sequences-list", help="input forward/unpaired nucleotide read sequence(s) newline separated. Reads will be sorted before matching with reverse reads unless --no-sample-sort is specified.")
        argument_group.add_argument("--reverse", nargs='+', help="input reverse nucleotide read sequence(s). Reads will be sorted before matching with forward reads unless --no-sample-sort is specified.")
        argument_group.add_argument("--reverse-list", help="input reverse nucleotide read sequence(s) newline separated. Reads will be sorted before matching with forward reads unless --no-sample-sort is specified.")
        argument_group.add_argument("--no-sample-sort", action="store_true", help="Do not sort read files by sample name before matching forward and reverse reads.")
        argument_group.add_argument("--long-reads", nargs='+', help="input long-read nucleotide read sequence(s), one file per sample (single-ended). Sample name is derived from the filename. If it matches a --forward/--reverse sample name, the long reads are combined with that sample's short reads for Aviary assembly and recovery; otherwise the sample is treated as long-read-only. [default: no long reads]")
        argument_group.add_argument("--long-reads-list", help="input long-read nucleotide read sequence(s) newline separated. See --long-reads. [default: no long reads]")
        argument_group.add_argument("--genomes", nargs='+', help="Reference genomes for read mapping")
        argument_group.add_argument("--genomes-list", help="Reference genomes for read mapping newline separated")
        argument_group.add_argument("--coassembly-samples", nargs='+', help="Restrict coassembly to these samples. Remaining samples will still be used for recovery [default: use all samples]", default=[])
        argument_group.add_argument("--coassembly-samples-list", help="Restrict coassembly to these samples, newline separated. Remaining samples will still be used for recovery [default: use all samples]", default=[])
        argument_group.add_argument("--anchor-samples", nargs='+', help="Samples to use as anchors for coassembly, all coassemblies will contain at least one anchor sample. [default: no restriction]", default=[])
        argument_group.add_argument("--anchor-samples-list", help="Samples to use as anchors for coassembly, all coassemblies will contain at least one anchor sample, newline separated. [default: no restriction]", default=[])

    def add_evaluation_options(argument_group):
        checkm_version_default = 2
        argument_group.add_argument("--checkm-version", type=int, help=f"CheckM version to use to quality cutoffs [default: {checkm_version_default}]", default=checkm_version_default)
        min_completeness_default = 70
        argument_group.add_argument("--min-completeness", type=int, help=f"Include bins with at least this minimum completeness [default: {min_completeness_default}]", default=min_completeness_default)
        max_contamination_default = 10
        argument_group.add_argument("--max-contamination", type=int, help=f"Include bins with at most this maximum contamination [default: {max_contamination_default}]", default=max_contamination_default)

    def add_aviary_options(argument_group):
        argument_group.add_argument("--run-aviary", action="store_true", help="Run Aviary commands for all identified coassemblies (unless specific coassemblies are chosen with --coassemblies) [default: do not]")
        argument_group.add_argument("--prior-assemblies", help="Prior assemblies to use for Aviary recovery. tsv file with header: name [tab] assembly. Only possible with single-sample or update. [default: generate assemblies through Aviary assemble]")
        argument_group.add_argument("--cluster-submission", action="store_true", help="Flag that cluster submission will occur through `--snakemake-profile`. This sets the local threads of Aviary recover to 1, allowing parallel job submission [default: do not]")
        argument_group.add_argument("--immediate-submit", action="store_true", help="Flag that immediate cluster submission will occur through `--aviary-snakemake-profile` (i.e. without waiting for jobs to finish). Prevents snakemake from setting Aviary as complete, when it has not yet been completed.")
        default_aviary_speed = FAST_AVIARY_MODE
        argument_group.add_argument("--aviary-speed", help=f"Run Aviary recover in 'fast' or 'comprehensive' mode. Fast mode skips slow binners and refinement steps. [default: {default_aviary_speed}]",
                                    default=default_aviary_speed, choices=[FAST_AVIARY_MODE, COMPREHENSIVE_AVIARY_MODE])
        default_assembly_strategy = DYNAMIC_ASSEMBLY_STRATEGY
        argument_group.add_argument("--assembly-strategy", help=f"Assembly strategy to use with Aviary. [default: {default_assembly_strategy}; attempts metaspades and if fails, switches to megahit]",
                                    default=default_assembly_strategy, choices=[DYNAMIC_ASSEMBLY_STRATEGY, METASPADES_ASSEMBLY, MEGAHIT_ASSEMBLY])
        default_long_read_type = LONG_READ_TYPE_ONT
        argument_group.add_argument("--long-read-type", help=f"Sequencing platform and technology for --long-reads, passed to Aviary as `--long-read-type`. [default: {default_long_read_type}]",
                                    default=default_long_read_type, choices=LONG_READ_TYPES)
        argument_group.add_argument("--aviary-gtdbtk-db", help=f"Path to GTDB-Tk database directory for Aviary. Only required if --aviary-speed is set to {COMPREHENSIVE_AVIARY_MODE} [default: use path from GTDBTK_DATA_PATH env variable]")
        argument_group.add_argument("--aviary-checkm2-db", help="Path to CheckM2 database directory for Aviary. [default: use path from CHECKM2DB env variable]")
        argument_group.add_argument("--aviary-metabuli-db", help="Path to MetaBuli database directory for Aviary, specifically for TaxVAMB. [default: use path from METABULI_DB_PATH env variable]")
        argument_group.add_argument("--aviary-snakemake-profile", default="",
                                    help="Snakemake profile (see https://snakemake.readthedocs.io/en/v7.32.3/executing/cli.html#profiles).\n"
                                         "Can be used to submit rules as jobs to cluster engine (see https://snakemake.readthedocs.io/en/v7.32.3/executing/cluster.html).\n"
                                         "[default: same as `--snakemake-profile`]")
        aviary_assemble_default_cores = 64
        argument_group.add_argument("--aviary-assemble-cores", type=int, help=f"Maximum number of cores for Aviary assemble to use. [default: {aviary_assemble_default_cores}]",
                                    default=aviary_assemble_default_cores)
        aviary_assemble_default_memory = 500
        argument_group.add_argument("--aviary-assemble-memory", type=int, help=f"Maximum amount of memory for Aviary assemble to use (Gigabytes). [default: {aviary_assemble_default_memory}]",
                                    default=aviary_assemble_default_memory)
        aviary_recover_default_cores = 32
        argument_group.add_argument("--aviary-recover-cores", type=int, help=f"Maximum number of cores for Aviary recover to use. [default: {aviary_recover_default_cores}]",
                                    default=aviary_recover_default_cores)
        aviary_recover_default_memory = 250
        argument_group.add_argument("--aviary-recover-memory", type=int, help=f"Maximum amount of memory for Aviary recover to use (Gigabytes). [default: {aviary_recover_default_memory}]",
                                    default=aviary_recover_default_memory)
        argument_group.add_argument("--aviary-extra-binners", nargs='*', choices=["maxbin", "maxbin2", "concoct", "comebin", "taxvamb", "quickbin"], help="Optional list of extra binning algorithms to run. Can be any combination of: maxbin, maxbin2, concoct, comebin, taxvamb, quickbin")
        argument_group.add_argument("--aviary-skip-binners", nargs='*', choices=["rosella", "semibin", "metabat1", "metabat2", "metabat", "vamb"], help="Optional list of binning algorithms to skip. Can be any combination of: rosella, semibin, metabat1, metabat2, metabat, vamb. Note that specifying 'metabat' will skip both MetaBAT1 and MetaBAT2.")
        argument_group.add_argument("--aviary-request-gpu", action="store_true", help="Request GPU resources for certain binners in Aviary recovery [default: do not].")

    def add_main_coassemble_output_arguments(argument_group):
        argument_group.add_argument("--coassemble-output", help="Output dir from coassemble subcommand")
        argument_group.add_argument("--coassemble-unbinned", help="SingleM appraise unbinned output from Bin Chicken coassemble (alternative to --coassemble-output)")
        argument_group.add_argument("--coassemble-binned", help="SingleM appraise binned output from Bin Chicken coassemble (alternative to --coassemble-output)")

    def add_coassemble_output_arguments(argument_group):
        add_main_coassemble_output_arguments(argument_group)
        argument_group.add_argument("--coassemble-targets", help="Target sequences output from Bin Chicken coassemble (alternative to --coassemble-output)")
        argument_group.add_argument("--coassemble-elusive-edges", help="Elusive edges output from Bin Chicken coassemble (alternative to --coassemble-output)")
        argument_group.add_argument("--coassemble-elusive-clusters", help="Elusive clusters output from Bin Chicken coassemble (alternative to --coassemble-output)")
        argument_group.add_argument("--coassemble-summary", help="Summary output from Bin Chicken coassemble (alternative to --coassemble-output)")

    ###########################################################################

    coassemble_parser = main_parser.new_subparser("coassemble", "Coassemble reads clustered by unbinned single-copy marker genes")

    def add_coassemble_arguments(parser):
        # Base arguments
        coassemble_base = parser.add_argument_group("Base input arguments")
        add_base_arguments(coassemble_base)
        coassemble_base.add_argument("--singlem-metapackage", help="SingleM metapackage for sequence searching. [default: use path from SINGLEM_METAPACKAGE_PATH env variable]")
        # Midpoint arguments
        coassemble_midpoint = parser.add_argument_group("Intermediate results input arguments")
        coassemble_midpoint.add_argument("--sample-singlem", nargs='+', help="SingleM otu tables for each sample, in the form \"[sample name]_read.otu_table.tsv\". If provided, SingleM pipe sample is skipped")
        coassemble_midpoint.add_argument("--sample-singlem-list", help="SingleM otu tables for each sample, in the form \"[sample name]_read.otu_table.tsv\" newline separated. If provided, SingleM pipe sample is skipped")
        coassemble_midpoint.add_argument("--sample-singlem-dir", help="Directory containing SingleM otu tables for each sample, in the form \"[sample name]_read.otu_table.tsv\". If provided, SingleM pipe sample is skipped")
        coassemble_midpoint.add_argument("--sample-query", nargs='+', help="Queried SingleM otu tables for each sample against genome database, in the form \"[sample name]_query.otu_table.tsv\". If provided, SingleM pipe and appraise are skipped")
        coassemble_midpoint.add_argument("--sample-query-list", help="Queried SingleM otu tables for each sample against genome database, in the form \"[sample name]_query.otu_table.tsv\" newline separated. If provided, SingleM pipe and appraise are skipped")
        coassemble_midpoint.add_argument("--sample-query-dir", help="Directory containing Queried SingleM otu tables for each sample against genome database, in the form \"[sample name]_query.otu_table.tsv\". If provided, SingleM pipe and appraise are skipped")
        coassemble_midpoint.add_argument("--sample-read-size", help="Comma separated list of sample name and size (bp). If provided, sample read counting is skipped")
        coassemble_midpoint.add_argument("--genome-transcripts", nargs='+', help="Genome transcripts for reference database, in the form \"[genome]_protein.fna\"")
        coassemble_midpoint.add_argument("--genome-transcripts-list", help="Genome transcripts for reference database, in the form \"[genome]_protein.fna\" newline separated")
        coassemble_midpoint.add_argument("--genome-singlem", help="Combined SingleM otu tables for genome transcripts. If provided, genome SingleM is skipped")
        # Clustering options
        coassemble_clustering = parser.add_argument_group("Clustering options")
        coassemble_clustering.add_argument("--taxa-of-interest", help="Only consider sequences from this GTDB taxa (e.g. p__Planctomycetota, or 'p__Bacillota|p__Bacteroidota') [default: all]")
        coassemble_clustering.add_argument("--exclude-taxa", help="Exclude sequences from this GTDB taxa (e.g. p__Bacillota, or 'p__Bacillota|p__Bacteroidota'). Applied after --taxa-of-interest [default: none]")
        appraise_sequence_identity_default = 0.96
        coassemble_clustering.add_argument("--appraise-sequence-identity", type=int, help=f"Minimum sequence identity for SingleM appraise against reference database. e.g. 96% for Species-level or 86% Genus-level [default: {appraise_sequence_identity_default}]", default=appraise_sequence_identity_default)
        min_sequence_coverage_default = 10
        coassemble_clustering.add_argument("--min-sequence-coverage", type=int, help=f"Minimum combined coverage for sequence inclusion [default: {min_sequence_coverage_default}]", default=min_sequence_coverage_default)
        coassemble_clustering.add_argument("--single-assembly", action="store_true", help="Skip appraise to discover samples to differential abundance binning. Forces --num-coassembly-samples and --max-coassembly-samples to 1 and sets --max-coassembly-size to None")
        coassemble_clustering.add_argument("--exclude-coassemblies", nargs='+', help="List of coassemblies to exclude, space separated, in the form \"sample_1,sample_2\"")
        coassemble_clustering.add_argument("--exclude-coassemblies-list", help="List of coassemblies to exclude, space separated, in the form \"sample_1,sample_2\", newline separated")
        num_coassembly_samples_default = 2
        coassemble_clustering.add_argument("--num-coassembly-samples", type=int, help=f"Number of samples per coassembly cluster [default: {num_coassembly_samples_default}]", default=num_coassembly_samples_default)
        max_coassembly_samples_default = None
        coassemble_clustering.add_argument("--max-coassembly-samples", type=int, help="Upper bound for number of samples per coassembly cluster [default: --num-coassembly-samples]", default=max_coassembly_samples_default)
        max_coassembly_size_default = 50
        coassemble_clustering.add_argument("--max-coassembly-size", help=f"Maximum size (Gbp) of coassembly cluster [default: {max_coassembly_size_default}Gbp]", default=max_coassembly_size_default)
        coassemble_clustering.add_argument("--max-recovery-samples", type=int, help="Upper bound for number of related samples to use for differential abundance binning [default: 20]", default=20)
        coassemble_clustering.add_argument("--max-sample-combinations", type=int, help="Maximum number of samples per target to consider for pooled clusters (reduces combinatorial explosions). Set to a smaller number if you have a polars idx error. [default: starts at 100, reducing by 20 with retries]", default=None)
        coassemble_clustering.add_argument("--abundance-weighted", action="store_true", help="Weight sequences by mean sample abundance when ranking clusters [default: False]")
        coassemble_clustering.add_argument("--abundance-weighted-samples", nargs='+', help="Restrict sequence weighting to these samples. Remaining samples will still be used for coassembly [default: use all samples]", default=[])
        coassemble_clustering.add_argument("--abundance-weighted-samples-list", help="Restrict sequence weighting to these samples, newline separated. Remaining samples will still be used for coassembly [default: use all samples]", default=[])
        coassemble_clustering.add_argument("--marginal-targets", action="store_true", help="Rank coassemblies greedily by targets not already covered by a higher-ranked coassembly, so that coassemblies targeting the same lineages are not all ranked highly. total_targets then reports these newly covered targets [default: False]")
        coassemble_clustering.add_argument("--targets-per-gbp", action="store_true", help="Rank coassemblies by targets per Gbp of reads, rather than by total targets. Combine with --marginal-targets to maximise targets covered per Gbp assembled [default: False]")
        coassemble_clustering.add_argument("--kmer-precluster", help="Run kmer preclustering using unbinned window sequences as kmers. [default: large; perform preclustering when given >1000 samples]",
                                    default=PRECLUSTER_SIZE_DEP_MODE, choices=[PRECLUSTER_NEVER_MODE, PRECLUSTER_SIZE_DEP_MODE, PRECLUSTER_ALWAYS_MODE])
        coassemble_clustering.add_argument("--precluster-distances", help="Distance file in the format of `sourmash scripts pairwise`. If provided, kmer sketching and clustering is skipped.")
        coassemble_clustering.add_argument("--precluster-size", type=int, help="# of samples within each sample's precluster [default: 5 * max-recovery-samples]")
        coassemble_clustering.add_argument("--file-hierarchy", help=f"Split sample outputs into subdirectories based on sample name. [default: large; use when given >{HIERARCHY_SIZE_CUTOFF} samples]",
                                    default=HIERARCHY_SIZE_DEP_MODE, choices=[HIERARCHY_NEVER_MODE, HIERARCHY_SIZE_DEP_MODE, HIERARCHY_ALWAYS_MODE])
        file_hierarchy_depth_default = 3
        coassemble_clustering.add_argument("--file-hierarchy-depth", type=int, help=f"Maximum depth of subdirectory hierarchy. [default: {file_hierarchy_depth_default}]", default=file_hierarchy_depth_default)
        file_hierarchy_chars_default = 4
        coassemble_clustering.add_argument("--file-hierarchy-chars", type=int, help=f"Number of characters to use for subdirectory hierarchy. [default: {file_hierarchy_chars_default}]", default=file_hierarchy_chars_default)
        coassemble_clustering.add_argument("--prodigal-meta", action="store_true", help="Use prodigal \"-p meta\" argument (for testing)")
        # Coassembly options
        coassemble_coassembly = parser.add_argument_group("Coassembly options")
        coassemble_coassembly.add_argument("--assemble-unmapped", action="store_true", help="Only assemble reads that do not map to reference genomes")
        coassemble_coassembly.add_argument("--sra", action="store_true", help="Download reads from SRA (forward read argument intepreted as SRA IDs). Also sets --run-qc.")
        default_download_limit = 3
        coassemble_coassembly.add_argument("--download-limit", type=int, help=f"Parallel download limit [default: {default_download_limit}]", default=default_download_limit)
        coassemble_coassembly.add_argument("--sra-long-reads", nargs='+', help="Download long reads from SRA/ENA (interpreted as SRA/ENA run accessions). Downloaded reads are treated as long-read-only samples (not matched to any --forward/--reverse/--sra sample). See --short-long-read-pairs to match long reads to a short-read sample. [default: no long reads downloaded]")
        coassemble_coassembly.add_argument("--sra-long-reads-list", help="Download long reads from SRA/ENA, newline separated. See --sra-long-reads. [default: no long reads downloaded]")
        coassemble_coassembly.add_argument("--short-long-read-pairs", help="TSV file (header: sample [tab] long_reads) explicitly matching short-read sample names (matching a --forward/--reverse or --sra sample name) to long reads, bypassing the automatic filename-based matching used by --long-reads. Each long_reads value may be a local file path or an SRA/ENA run accession to download (independent of --sra/--sra-long-reads). Matched long reads are combined with that sample's short reads, same as --long-reads. [default: no long reads]")
        coassemble_coassembly.add_argument("--run-qc", action="store_true", help="Run Fastp QC on reads")
        unmapping_min_appraised_default = 0.1
        coassemble_coassembly.add_argument("--unmapping-min-appraised", type=float, help=f"Minimum fraction of sequences binned to justify unmapping [default: {unmapping_min_appraised_default}]", default=unmapping_min_appraised_default)
        unmapping_max_identity_default = 99
        coassemble_coassembly.add_argument("--unmapping-max-identity", type=float, help=f"Maximum sequence identity of mapped sequences kept for coassembly [default: {unmapping_max_identity_default}%]", default=unmapping_max_identity_default)
        unmapping_max_alignment_default = 99
        coassemble_coassembly.add_argument("--unmapping-max-alignment", type=float, help=f"Maximum percent alignment of mapped sequences kept for coassembly [default: {unmapping_max_alignment_default}%]", default=unmapping_max_alignment_default)
        add_aviary_options(coassemble_coassembly)
        # General options
        coassemble_general = parser.add_argument_group("General options")
        add_general_snakemake_options(coassemble_general)

    add_coassemble_arguments(coassemble_parser)

    ###########################################################################

    single_parser = main_parser.new_subparser("single", "Single-assembly of reads with binning samples chosen by unbinned single-copy marker genes")
    add_coassemble_arguments(single_parser)

    ###########################################################################

    evaluate_parser = main_parser.new_subparser("evaluate", "Evaluate coassembled bins")
    # Base arguments
    evaluate_base = evaluate_parser.add_argument_group("Base input arguments")
    add_coassemble_output_arguments(evaluate_base)
    evaluate_base.add_argument("--aviary-outputs", nargs='+', help="Output dir from Aviary coassembly and recover commands produced by coassemble subcommand")
    evaluate_base.add_argument("--new-genomes", nargs='+', help="New genomes to evaluate (alternative to --aviary-outputs, also requires --coassembly-run)")
    evaluate_base.add_argument("--new-genomes-list", help="New genomes to evaluate (alternative to --aviary-outputs, also requires --coassembly-run) newline separated")
    evaluate_base.add_argument("--coassembly-run", help="Name of coassembly run to produce new genomes (alternative to --aviary-outputs, also requires --new-genomes)")
    evaluate_base.add_argument("--singlem-metapackage", help="SingleM metapackage for sequence searching")
    evaluate_base.add_argument("--prodigal-meta", action="store_true", help="Use prodigal \"-p meta\" argument (for testing)")
    # Evaluate options
    evaluate_evaluation = evaluate_parser.add_argument_group("Evaluation options")
    add_evaluation_options(evaluate_evaluation)
    # Cluster options
    evaluate_cluster = evaluate_parser.add_argument_group("Cluster options")
    evaluate_cluster.add_argument("--cluster", action="store_true", help="Cluster new and original genomes and report number of new clusters")
    evaluate_cluster.add_argument("--cluster-ani", type=int, help="Cluster using this sequence identity [default: 86%]", default=0.86)
    evaluate_cluster.add_argument("--genomes", nargs='+', help="Original genomes used as references for coassemble subcommand")
    evaluate_cluster.add_argument("--genomes-list", help="Original genomes used as references for coassemble subcommand newline separated")
    # General options
    evaluate_general = evaluate_parser.add_argument_group("General options")
    add_general_snakemake_options(evaluate_general)

    ###########################################################################

    update_parser = main_parser.new_subparser("update", "Coassemble pre-clustered reads")
    # Base arguments
    update_base = update_parser.add_argument_group("Input arguments")
    add_base_arguments(update_base)
    update_base.add_argument("--sra", action="store_true", help="Download reads from SRA (forward read argument intepreted as SRA IDs). Also sets --run-qc.")
    default_download_limit = 3
    update_base.add_argument("--download-limit", type=int, help=f"Parallel download limit [default: {default_download_limit}]", default=default_download_limit)
    # Coassembly options
    update_coassembly = update_parser.add_argument_group("Coassembly options")
    add_coassemble_output_arguments(update_coassembly)
    update_coassembly.add_argument("--coassemblies", nargs='+', help="Choose specific coassemblies from elusive clusters (e.g. coassembly_0)")
    update_coassembly.add_argument("--coassemblies-list", help="Choose specific coassemblies from elusive clusters newline separated (e.g. coassembly_0)")
    update_coassembly.add_argument("--assemble-unmapped", action="store_true", help="Only assemble reads that do not map to reference genomes")
    update_coassembly.add_argument("--run-qc", action="store_true", help="Run Fastp QC on reads")
    unmapping_min_appraised_default = 0.1
    update_coassembly.add_argument("--unmapping-min-appraised", type=float, help=f"Minimum fraction of sequences binned to justify unmapping [default: {unmapping_min_appraised_default}]", default=unmapping_min_appraised_default)
    unmapping_max_identity_default = 99
    update_coassembly.add_argument("--unmapping-max-identity", type=float, help=f"Maximum sequence identity of mapped sequences kept for coassembly [default: {unmapping_max_identity_default}%]", default=unmapping_max_identity_default)
    unmapping_max_alignment_default = 99
    update_coassembly.add_argument("--unmapping-max-alignment", type=float, help=f"Maximum percent alignment of mapped sequences kept for coassembly [default: {unmapping_max_alignment_default}%]", default=unmapping_max_alignment_default)
    add_aviary_options(update_coassembly)
    # General options
    update_general = update_parser.add_argument_group("General options")
    add_general_snakemake_options(update_general)

    ###########################################################################

    iterate_parser = main_parser.new_subparser("iterate", "Iterate coassemble using new bins")
    # Iterate options
    iterate_iteration = iterate_parser.add_argument_group("Iteration options")
    iteration_default = "0"
    iterate_iteration.add_argument("--iteration", help=f"Iteration number used for unique bin naming [default: {iteration_default}]", default=iteration_default)
    iterate_iteration.add_argument("--aviary-outputs", nargs='+', help="Output dir from Aviary coassembly and recover commands produced by coassemble subcommand")
    iterate_iteration.add_argument("--new-genomes", nargs='+', help="New genomes to iterate (alternative to --aviary-outputs)")
    iterate_iteration.add_argument("--new-genomes-list", help="New genomes to iterate (alternative to --aviary-outputs) newline separated")
    iterate_iteration.add_argument("--new-genome-singlem", help="Combined SingleM otu tables for new genome transcripts. If provided, genome SingleM is skipped")
    iterate_iteration.add_argument("--elusive-clusters", nargs='+', help="Previous elusive_clusters.tsv files produced by coassemble subcommand (used to check for duplicated coassembly suggestions)")
    add_main_coassemble_output_arguments(iterate_iteration)
    add_evaluation_options(iterate_iteration)
    # Coassembly options
    add_coassemble_arguments(iterate_parser)

    ###########################################################################

    build_parser = main_parser.new_subparser("build", "Create dependency environments", allow_no_args=True)
    build_parser.add_argument("--singlem-metapackage", help="SingleM metapackage")
    build_parser.add_argument("--checkm2-db", help="CheckM2 database")
    build_parser.add_argument(f"--gtdbtk-db", help="GTDBtk release database (Only required if --aviary-speed is set to {COMPREHENSIVE_AVIARY_MODE})")
    metabuli_db_default = "."
    build_parser.add_argument("--metabuli-db", help="MetaBuli database (Only required with TaxVAMB extra binner)", default=metabuli_db_default)
    tmp_default = "/tmp"
    build_parser.add_argument("--set-tmp-dir", help=f"Set temporary directory [default: {tmp_default}]", default=tmp_default)
    build_parser.add_argument("--skip-aviary-envs", help="Do not install Aviary subworkflow environments", action="store_true")
    build_parser.add_argument("--build-gpu", action="store_true", help="Build GPU-friendly environments for certain binners in Aviary recovery [default: do not]. Must be run on a node with GPU access.")
    build_parser.add_argument("--download-databases", help="Download databases if provided paths do not exist", action="store_true")
    add_general_snakemake_options(build_parser)

    ###########################################################################

    args = main_parser.parse_the_args()
    logging.info(f"Bin Chicken v{__version__}")
    logging.info(f"Command: {' '.join(['binchicken'] + sys.argv[1:])}")

    os.environ["POLARS_MAX_THREADS"] = str(args.local_cores)
    import polars as pl

    args.output = os.path.abspath(args.output)
    if not os.path.exists(args.output):
        os.makedirs(args.output)

    # Load env variables
    def load_variable(variable):
        try:
            return os.environ[variable]
        except KeyError:
            return None

    if not hasattr(args, "singlem_metapackage") or not args.singlem_metapackage:
        args.singlem_metapackage = load_variable("SINGLEM_METAPACKAGE_PATH")
    if not hasattr(args, "aviary_gtdbtk_db") or not args.aviary_gtdbtk_db:
        args.aviary_gtdbtk_db = load_variable("GTDBTK_DATA_PATH")
    if not hasattr(args, "aviary_checkm2_db") or not args.aviary_checkm2_db:
        args.aviary_checkm2_db = load_variable("CHECKM2DB")
    if not hasattr(args, "aviary_metabuli_db") or not args.aviary_metabuli_db:
        args.aviary_metabuli_db = load_variable("METABULI_DB_PATH")

    if hasattr(args, "genomes"):
        if not (args.genomes or args.genomes_list):
            args.no_genomes = True
        else:
            args.no_genomes = False

    if hasattr(args, "coassemble_output"):
        if args.coassemble_output:
            args.coassemble_output = os.path.join(args.coassemble_output, "coassemble")

    if hasattr(args, "snakemake_profile"):
        if args.snakemake_profile:
            if hasattr(args, "aviary_snakemake_profile"):
                if not args.aviary_snakemake_profile:
                    args.aviary_snakemake_profile = args.snakemake_profile

    def base_argument_verification(args):
        has_short_reads = args.forward or args.forward_list or getattr(args, "sra", False)
        has_long_reads = args.long_reads or args.long_reads_list or args.sra_long_reads or args.sra_long_reads_list or args.short_long_read_pairs
        if not has_short_reads and not has_long_reads:
            raise Exception("Input reads must be provided")
        if has_short_reads and not args.reverse and not args.reverse_list:
            try:
                if args.sra:
                    logging.info("SRA reads reverse reads not required")
                else:
                    raise Exception("Interleaved reads not yet implemented")
            except AttributeError:
                raise Exception("Interleaved reads not yet implemented")
        if (args.forward and args.forward_list) or (args.reverse and args.reverse_list) or (args.genomes and args.genomes_list) or (args.long_reads and args.long_reads_list):
            raise Exception("General and list arguments are mutually exclusive")

    def coassemble_argument_verification(args, iterate=False):
        if not iterate:
            base_argument_verification(args)
        if (args.sample_query or args.sample_query_list or args.sample_query_dir) and not (args.sample_singlem or args.sample_singlem_list or args.sample_singlem_dir):
            raise Exception("Input SingleM query (--sample-query) requires SingleM otu tables (--sample-singlem) for coverage")
        if args.assemble_unmapped and args.single_assembly:
            raise Exception("Assemble unmapped is incompatible with single-sample assembly")
        if args.assemble_unmapped and not args.genomes and not args.genomes_list:
            raise Exception("Reference genomes must be provided to assemble unmapped reads")
        if not args.singlem_metapackage and not args.sample_query and not args.sample_query_list:
            raise Exception("SingleM metapackage (--singlem-metapackage or SINGLEM_METAPACKAGE_PATH environment variable, see SingleM data) must be provided when SingleM query otu tables are not provided")
        if (args.sample_singlem and args.sample_singlem_list) or (args.sample_singlem_dir and args.sample_singlem_list) or (args.sample_singlem and args.sample_singlem_dir) or \
            (args.sample_query and args.sample_query_list) or (args.sample_query_dir and args.sample_query_list) or (args.sample_query and args.sample_query_dir) or \
            (args.coassembly_samples and args.coassembly_samples_list) or (args.abundance_weighted_samples and args.abundance_weighted_samples_list) or \
            (args.anchor_samples and args.anchor_samples_list):
            raise Exception("General, list and directory arguments are mutually exclusive")
        if args.single_assembly:
            if 1 > args.max_recovery_samples:
                raise Exception("Max recovery samples (--max-recovery-samples) must be at least 1")
        elif args.max_coassembly_samples:
            if args.max_coassembly_samples > args.max_recovery_samples:
                raise Exception("Max recovery samples (--max-recovery-samples) must be greater than or equal to max coassembly samples (--max-coassembly-samples)")
        else:
            if args.num_coassembly_samples > args.max_recovery_samples:
                raise Exception("Max recovery samples (--max-recovery-samples) must be greater than or equal to number of coassembly samples (--num-coassembly-samples)")
        if args.run_aviary:
            if args.aviary_speed == FAST_AVIARY_MODE and not args.aviary_checkm2_db:
                raise Exception("Run Aviary (--run-aviary) fast mode requires path to CheckM2 databases to be provided (--aviary-checkm2-db or CHECKM2DB)")
            if args.aviary_speed != FAST_AVIARY_MODE and not (args.aviary_gtdbtk_db and args.aviary_checkm2_db):
                raise Exception("Run Aviary (--run-aviary) comprehensive mode requires paths to GTDB-Tk and CheckM2 databases to be provided (--aviary-gtdbtk-db or GTDBTK_DATA_PATH and --aviary-checkm2-db or CHECKM2DB)")
            if args.aviary_extra_binners:
                if "taxvamb" in args.aviary_extra_binners and not args.aviary_metabuli_db:
                    raise Exception("Run Aviary (--run-aviary) taxvamb requires path to MetaBuli databases to be provided (--aviary-metabuli-db or METABULI_DB_PATH)")
        if args.prior_assemblies and not args.single_assembly:
            raise Exception("Prior assemblies requires `update` or `single`-assembly modes")
        if args.cluster_submission and not args.snakemake_profile:
                logging.warning("The arg `--cluster-submission` is only a flag and cannot activate cluster submission alone. Please see `--snakemake-profile` for cluster submission.")

    def coassemble_output_argument_verification(args, evaluate=False):
        summary_flag = args.coassemble_summary if evaluate else True
        if not args.coassemble_output and not (args.coassemble_unbinned and args.coassemble_binned and args.coassemble_targets and \
                                               args.coassemble_elusive_edges and args.coassemble_elusive_clusters and summary_flag):
            raise Exception("Either Bin Chicken coassemble output (--coassemble-output) or specific input files must be provided")

    if args.subparser_name == "coassemble":
        coassemble_argument_verification(args)
        coassemble(args)

    if args.subparser_name == "single":
        args.single_assembly = True
        coassemble_argument_verification(args)
        coassemble(args)

    elif args.subparser_name == "evaluate":
        coassemble_output_argument_verification(args, evaluate=True)
        if not args.singlem_metapackage:
            raise Exception("SingleM metapackage (--singlem-metapackage or SINGLEM_METAPACKAGE_PATH environment variable, see SingleM data) must be provided")
        if args.cluster and not (args.genomes or args.genomes_list):
            raise Exception("Reference genomes must be provided to cluster with new genomes")
        if not args.aviary_outputs and not (args.new_genomes or args.new_genomes_list) and not args.coassemble_output:
            raise Exception("New genomes or aviary outputs must be provided for evaluation")
        if (args.new_genomes or args.new_genomes_list) and not args.coassembly_run:
            raise Exception("Name of coassembly run must be provided to evaluate binning")
        evaluate(args)

    elif args.subparser_name == "update":
        coassemble_output_argument_verification(args)
        if args.cluster_submission and not args.snakemake_profile:
            logging.warning("The arg `--cluster-submission` is only a flag and cannot activate cluster submission alone. Please see `--snakemake-profile` for cluster submission.")
        if args.coassemble_output:
            if os.path.abspath(args.coassemble_output) == os.path.abspath(args.output):
                raise Exception("Output directory must be different from coassemble output directory")
        update(args)

    elif args.subparser_name == "iterate":
        if args.sample_query or args.sample_query_list or args.sample_query_dir:
            raise Exception("Query arguments are incompatible with Bin Chicken iterate")
        if args.sample_singlem_dir or args.sample_query_dir:
            raise Exception("Directory arguments are incompatible with Bin Chicken iterate")
        if args.single_assembly:
            raise Exception("Single assembly is incompatible with Bin Chicken iterate")
        if not args.aviary_outputs and not (args.new_genomes or args.new_genomes_list) and not args.coassemble_output:
            raise Exception("New genomes or aviary outputs must be provided for iteration")
        if (args.forward and args.forward_list) or (args.reverse and args.reverse_list) or (args.genomes and args.genomes_list):
            raise Exception("General and list arguments are mutually exclusive")
        if not ((args.genomes or args.genomes_list) and (args.forward or args.forward_list)) and not args.coassemble_output:
            raise Exception("Reference genomes or forward reads must be provided if --coassemble-output not given")
        coassemble_argument_verification(args, iterate=True)
        if args.coassemble_output:
            if os.path.abspath(args.coassemble_output) == os.path.abspath(args.output):
                raise Exception("Output directory must be different from coassemble output directory")
        iterate(args)

    elif args.subparser_name == "build":
        build(args)

if __name__ == "__main__":
    sys.exit(main())
