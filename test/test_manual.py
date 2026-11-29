#!/usr/bin/env python3

import unittest
import os
import shutil
import gzip
import subprocess
from ruamel.yaml import YAML
import extern
from binchicken.common import pixi_run
from bird_tool_utils import in_tempdir
import pytest
import glob
import re

path_to_data = os.path.join(os.path.dirname(os.path.realpath(__file__)),'data')

SINGLEM_METAPACKAGE = "/work/microbiome/db/singlem/S5.4.0.GTDB_r226.metapackage_20250331.smpkg.zb"
GTDBTK_DB = "/work/microbiome/db/gtdb/gtdb_release207_v2"
CHECKM2_DB = "/work/microbiome/db/CheckM2_database/uniref100.KO.1.dmnd"
METABULI_DB = "/work/microbiome/abisko/aroneys/db/metabuli"

MFD_LONG_READS_DIR = "/mnt/hpccs01/datasets/deepocean/mfd_long"
# Microflora Danica samples with both Nanopore long reads (ENA, on disk) and Illumina short reads (SRA)
MFD_SAMPLES = {
    "SRR28011661": "ERR10750395",  # MFD03638
    "SRR28059911": "ERR11596059",  # MFD08203
    "SRR27973122": "ERR10755936",  # MFD01223
}

# Long reads are subsampled to this many bases, keeping the Microflora Danica test realistic
# (real soil Nanopore reads) but far quicker than the full 6-24 Gbp files
SUBSAMPLE_LONG_READ_BASES = 2_000_000_000

# Two related M. tuberculosis isolates, each sequenced with both Illumina short reads and
# Nanopore long reads. Downloaded fresh at test time: short reads via --sra, long reads via
# --short-long-read-pairs (matched explicitly to the short-read sample name). Related enough
# to be expected to co-cluster into a single coassembly.
MTB_SHORT_TO_LONG_ACCESSIONS = {
    "ERR10225514": "ERR10225378",  # sample_A
    "ERR10225372": "ERR10225417",  # sample_B
}

SAMPLE_READS_FORWARD = " ".join([
    os.path.join(path_to_data, "sample_1.1.fq"),
    os.path.join(path_to_data, "sample_2.1.fq"),
    os.path.join(path_to_data, "sample_3.1.fq"),
])
SAMPLE_READS_REVERSE = " ".join([
    os.path.join(path_to_data, "sample_1.2.fq"),
    os.path.join(path_to_data, "sample_2.2.fq"),
    os.path.join(path_to_data, "sample_3.2.fq"),
])
SAMPLE_READS_FORWARD_EMPTY = " ".join([SAMPLE_READS_FORWARD, os.path.join(path_to_data, "sample_4.1.fq")])
SAMPLE_READS_REVERSE_EMPTY = " ".join([SAMPLE_READS_REVERSE, os.path.join(path_to_data, "sample_4.2.fq")])

MOCK_COASSEMBLE = os.path.join(path_to_data, "mock_coassemble")
SAMPLE_READ_SIZE = os.path.join(MOCK_COASSEMBLE, "coassemble", "read_size2.csv")
SAMPLE_SINGLEM = ' '.join([
    os.path.join(MOCK_COASSEMBLE, "coassemble", "pipe", "sample_1_read.otu_table.tsv"),
    os.path.join(MOCK_COASSEMBLE, "coassemble", "pipe", "sample_2_read.otu_table.tsv"),
    os.path.join(MOCK_COASSEMBLE, "coassemble", "pipe", "sample_3_read.otu_table.tsv"),
    ])

GENOMES = " ".join([os.path.join(path_to_data, "GB_GCA_013286235.1.fna")])
TWO_GENOMES = " ".join([
    os.path.join(path_to_data, "GB_GCA_013286235.1.fna"),
    os.path.join(path_to_data, "GB_GCA_013286235.2.fna"),
    ])
GENOME_TRANSCRIPTS = ' '.join([os.path.join(path_to_data, "GB_GCA_013286235.1_protein.fna")])
GENOME_SINGLEM = os.path.join(MOCK_COASSEMBLE, "coassemble", "summarise", "bins_summarised.otu_table2.tsv")

APPRAISE_BINNED = os.path.join(MOCK_COASSEMBLE, "coassemble", "appraise", "binned.otu_table.tsv")
APPRAISE_UNBINNED = os.path.join(MOCK_COASSEMBLE, "coassemble", "appraise", "unbinned.otu_table.tsv")
ELUSIVE_CLUSTERS = os.path.join(MOCK_COASSEMBLE, "coassemble", "target", "elusive_clusters.tsv")
ELUSIVE_CLUSTERS_TWO = os.path.join(MOCK_COASSEMBLE, "coassemble", 'target', 'elusive_clusters_two.tsv')

MOCK_COASSEMBLIES = ' '.join([os.path.join(MOCK_COASSEMBLE, "coassemble", "coassemble", "coassembly_0")])

METAPACKAGE = os.path.join(path_to_data, "singlem_metapackage.smpkg")
PRIOR_ASSEMBLY = os.path.join(path_to_data, "prior_assembly.tsv")
PRIOR_COASSEMBLY = os.path.join(path_to_data, "prior_coassembly.tsv")

# mqsub resources (threads, memory GB, walltime hours) for expensive tests that need more
# than run_tests_at_cmr's default. These run the whole workflow inside that one job.
MQSUB_RESOURCES = {
    "test_single_long_reads_real": (32, 128, 48),
    "test_coassemble_long_reads_real": (8, 32, 8),
    "test_coassemble_long_reads_only_real": (8, 32, 8),
}

def subsample_fastq_gz(source, dest, max_bases):
    """Write the first reads of gzipped FASTQ source to dest until max_bases is reached.
    Skips if dest exists: it is only moved into place once complete. A symlink at dest (e.g. to
    the full file, from before subsampling) is replaced."""
    if os.path.islink(dest):
        os.remove(dest)
    if os.path.exists(dest):
        return
    tmp = dest + ".tmp"
    with open(tmp, "wb") as out:
        reader = subprocess.Popen(["pigz", "-dc", source], stdout=subprocess.PIPE)
        writer = subprocess.Popen(["pigz", "-c"], stdin=subprocess.PIPE, stdout=out)
        bases = 0
        while bases < max_bases:
            record = [reader.stdout.readline() for _ in range(4)]
            if not record[0]:
                break
            writer.stdin.write(b"".join(record))
            bases += len(record[1].rstrip())
        writer.stdin.close()
        # Stop reading the rest of the (large) file
        reader.kill()
        reader.wait()
        if writer.wait() != 0:
            raise RuntimeError(f"pigz failed writing {tmp}")
    if bases == 0:
        os.remove(tmp)
        raise ValueError(f"No reads found in {source}")
    os.replace(tmp, dest)

@pytest.mark.qsub
class TestsQsub(unittest.TestCase):
    def setup_output_dir(self, output_dir, allow_resume=True):
        # With --resume, keep any existing output so snakemake picks up where it left off
        # (it is run with --rerun-triggers mtime --rerun-incomplete --nolock).
        # Tests that assert on which rules snakemake ran must pass allow_resume=False:
        # resuming means snakemake reports "Nothing to be done", so no rule names reach
        # stderr and those assertions cannot pass.
        if not (allow_resume and getattr(pytest, "resume_tests", False)):
            try:
                shutil.rmtree(output_dir)
            except FileNotFoundError:
                pass
        os.makedirs(output_dir, exist_ok=True)

    def test_update_aviary_run_real(self):
        output_dir = os.path.join("example", "test_update_aviary_run_real")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken update "
            f"--assemble-unmapped "
            f"--forward SRR8334323 SRR8334324 "
            f"--sra "
            f"--run-aviary "
            f"--aviary-speed fast "
            f"--cores 32 "
            f"--assembly-strategy megahit "
            f"--aviary-request-gpu "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
            f"--aviary-metabuli-db {METABULI_DB} "
            f"--aviary-extra-binners taxvamb "
            f"--aviary-assemble-cores 8 "
            f"--aviary-assemble-memory 32 "
            f"--aviary-recover-cores 16 "
            f"--aviary-recover-memory 64 "
            f"--genomes {GENOMES} "
            f"--coassemble-unbinned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'unbinned_sra.otu_table.tsv')} "
            f"--coassemble-binned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'binned_sra.otu_table.tsv')} "
            f"--coassemble-targets {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'targets.tsv')} "
            f"--coassemble-elusive-edges {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_edges.tsv')} "
            f"--coassemble-elusive-clusters {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_clusters_sra.tsv')} "
            f"--coassemble-summary {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'summary.tsv')} "
            f"--output {output_dir} "
            f"--snakemake-profile aqua "
            f"--local-cores 12 "
            f"--retries 1 "
            f"--cluster-submission "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_2.fastq.gz")))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "assemble", "assembly", "final_contigs.fasta")))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "recover", "bins", "checkm_minimal.tsv")))

    def test_update_run_immediate_submit(self):
        output_dir = os.path.join("example", "test_update_run_immediate_submit")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken update "
            f"--forward {SAMPLE_READS_FORWARD} "
            f"--reverse {SAMPLE_READS_REVERSE} "
            f"--run-aviary "
            f"--aviary-speed fast "
            f"--cores 32 "
            f"--assembly-strategy megahit "
            f"--aviary-request-gpu "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
            f"--genomes {GENOMES} "
            f"--coassemble-unbinned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'unbinned.otu_table.tsv')} "
            f"--coassemble-binned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'binned.otu_table.tsv')} "
            f"--coassemble-targets {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'targets.tsv')} "
            f"--coassemble-elusive-edges {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_edges.tsv')} "
            f"--coassemble-elusive-clusters {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_clusters.tsv')} "
            f"--coassemble-summary {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'summary.tsv')} "
            f"--prior-assemblies {PRIOR_COASSEMBLY} "
            f"--output {output_dir} "
            f"--aviary-snakemake-profile aqua-immediate-submit "
            f"--aviary-assemble-cores 8 "
            f"--aviary-assemble-memory 32 "
            f"--aviary-recover-cores 8 "
            f"--aviary-recover-memory 32 "
            f"--local-cores 12 "
            f"--cluster-submission --immediate-submit "
        )
        output_raw = subprocess.run(cmd, shell=True, check=True, capture_output=True)
        output = output_raw.stderr.decode('ascii')

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "assemble", "assembly", "final_contigs.fasta")))

        self.assertFalse(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "recover", "bins", "checkm_minimal.tsv")))

        self.assertTrue("bin_info.tsv not yet available in recover outputs: ['coassembly_0']." in output)

        # Under --resume earlier runs' recover logs are kept, so take this run's (newest) log;
        # an older one would qdel stale job IDs and leave this run's held jobs in the queue.
        recover_log_path = max(
            glob.glob(os.path.join(output_dir, "coassemble", "logs", "aviary", "coassembly_0_recover", "*", "attempt1.log")),
            key=os.path.getmtime,
        )
        self.assertTrue(os.path.exists(recover_log_path))

        with open(recover_log_path) as f:
            log_content = f.read()
            jobids = re.findall(r"\d+.aqua", log_content)

        self.assertTrue(len(jobids) > 15)
        for jobid in jobids:
            subprocess.run(f"qdel {jobid}", shell=True)

    @pytest.mark.large
    def test_update_aviary_run_real_large_assembly(self):
        output_dir = os.path.join("example", "test_update_aviary_run_real_large_assembly")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken update "
            f"--assemble-unmapped "
            f"--forward SRR5753868 SRR5753874 "
            f"--sra "
            f"--genomes {GENOMES} "
            f"--run-aviary "
            f"--aviary-request-gpu "
            f"--cores 32 "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
            f"--coassemble-unbinned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'unbinned_sra.otu_table.tsv')} "
            f"--coassemble-binned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'binned_sra.otu_table.tsv')} "
            f"--coassemble-targets {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'targets.tsv')} "
            f"--coassemble-elusive-edges {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_edges.tsv')} "
            f"--coassemble-elusive-clusters {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_clusters_sra_large.tsv')} "
            f"--coassemble-summary {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'summary.tsv')} "
            f"--output {output_dir} "
            f"--snakemake-profile aqua "
            f"--local-cores 12 "
            f"--retries 2 "
            f"--cluster-submission "
        )
        subprocess.run(cmd, shell=True, check=True)


        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR5753868_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR5753868_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR5753874_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR5753874_2.fastq.gz")))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "assemble", "assembly", "final_contigs.fasta")))

        config_path = os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "assemble", "config.yaml")
        self.assertTrue(os.path.exists(config_path))
        with open(config_path) as f:
            config = YAML().load(f)
        self.assertTrue(config["use_megahit"])

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_0", "recover", "bins", "checkm_minimal.tsv")))

@pytest.mark.expensive
class Tests(unittest.TestCase):
    def setup_output_dir(self, output_dir, allow_resume=True):
        # With --resume, keep any existing output so snakemake picks up where it left off
        # (it is run with --rerun-triggers mtime --rerun-incomplete --nolock).
        # Tests that assert on which rules snakemake ran must pass allow_resume=False:
        # resuming means snakemake reports "Nothing to be done", so no rule names reach
        # stderr and those assertions cannot pass.
        if not (allow_resume and getattr(pytest, "resume_tests", False)):
            try:
                shutil.rmtree(output_dir)
            except FileNotFoundError:
                pass
        os.makedirs(output_dir, exist_ok=True)

    def test_single_long_reads_real(self):
        """Hybrid assembly/recovery test combining real Illumina short reads (downloaded from SRA) with
        real Nanopore long reads (Microflora Danica project, on disk) for the same physical samples.
        Uses single-sample assembly so each sample is guaranteed its own coassembly, independent of
        whether these environmentally-diverse samples happen to co-cluster.
        The long reads are subsampled to their first SUBSAMPLE_LONG_READ_BASES bases, and the
        whole run (including Aviary) runs inside this test's mqsub job (see MQSUB_RESOURCES).
        """
        output_dir = os.path.join("example", "test_single_long_reads_real")
        self.setup_output_dir(output_dir)

        long_reads_dir = os.path.join(output_dir, "long_reads")
        os.makedirs(long_reads_dir, exist_ok=True)
        long_reads_paths = []
        for sra_accession, ena_accession in MFD_SAMPLES.items():
            subsample_path = os.path.join(long_reads_dir, f"{sra_accession}.fastq.gz")
            # Kept under --resume (written atomically), so its mtime does not trigger reruns
            subsample_fastq_gz(
                os.path.join(MFD_LONG_READS_DIR, f"{ena_accession}.fastq.gz"),
                subsample_path,
                SUBSAMPLE_LONG_READ_BASES,
            )
            long_reads_paths.append(subsample_path)

        cmd = (
            f"binchicken single "
            f"--forward {' '.join(MFD_SAMPLES.keys())} "
            f"--sra "
            f"--long-reads {' '.join(long_reads_paths)} "
            f"--long-read-type ont "
            f"--coassembly-samples {' '.join(MFD_SAMPLES.keys())} "
            f"--singlem-metapackage {SINGLEM_METAPACKAGE} "
            f"--run-aviary "
            f"--aviary-speed fast "
            f"--assembly-strategy megahit "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
            f"--cores 32 "
            f"--aviary-assemble-cores 32 "
            f"--aviary-assemble-memory 120 "
            f"--aviary-recover-cores 32 "
            f"--aviary-recover-memory 120 "
            f"--output {output_dir} "
            f"--retries 1 "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))
        with open(config_path) as f:
            config = YAML().load(f)
        self.assertEqual(3, len(config["long_reads"]))
        self.assertEqual("ont", config["long_read_type"])

        for sample in MFD_SAMPLES:
            self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", sample, "assemble", "assembly", "final_contigs.fasta")))
            self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "coassemble", sample, "recover", "bins", "checkm_minimal.tsv")))

    def test_coassemble_long_reads_real(self):
        """Hybrid coassemble test combining real Illumina short reads with real Nanopore long
        reads for two related M. tuberculosis isolates, downloaded fresh each run. Unlike
        test_single_long_reads_real (single-assembly, one coassembly per sample guaranteed),
        this exercises the multi-sample coassemble path: the long reads are merged into each
        matched sample's OTU table (combine_pipe_reads) before clustering, so the two samples
        must actually co-cluster into a shared coassembly for aviary assemble/recover to run.
        A low --min-sequence-coverage is needed since these are tiny (<1MB) files.
        Those tiny files assemble only a handful of binnable contigs, so no bins are expected:
        Aviary recover fails at DAS Tool ("No bins were found") and Bin Chicken carries on
        without recover outputs. The assertions therefore stop at the assembly.
        """
        output_dir = os.path.join("example", "test_coassemble_long_reads_real")
        self.setup_output_dir(output_dir)

        # sample:long_reads pairs mapping each short-read sample (the --sra accession, which
        # becomes the sample name) to its matched long-read accession to download.
        pairs_path = os.path.join(output_dir, "short_long_read_pairs.tsv")
        with open(pairs_path, "w") as f:
            f.write("sample\tlong_reads\n")
            for short_accession, long_accession in MTB_SHORT_TO_LONG_ACCESSIONS.items():
                f.write(f"{short_accession}\t{long_accession}\n")

        cmd = (
            f"binchicken coassemble "
            f"--forward {' '.join(MTB_SHORT_TO_LONG_ACCESSIONS.keys())} "
            f"--sra "
            f"--short-long-read-pairs {pairs_path} "
            f"--long-read-type ont "
            f"--min-sequence-coverage 1 "
            f"--singlem-metapackage {SINGLEM_METAPACKAGE} "
            f"--run-aviary "
            f"--aviary-speed fast "
            f"--assembly-strategy megahit "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
            f"--cores 8 "
            f"--aviary-assemble-cores 8 "
            f"--aviary-assemble-memory 30 "
            f"--aviary-recover-cores 8 "
            f"--aviary-recover-memory 30 "
            f"--output {output_dir} "
            f"--retries 1 "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))
        with open(config_path) as f:
            config = YAML().load(f)
        self.assertEqual(2, len(config["long_reads"]))
        self.assertEqual("ont", config["long_read_type"])

        cluster_path = os.path.join(output_dir, "coassemble", "target", "elusive_clusters.tsv")
        self.assertTrue(os.path.exists(cluster_path))
        with open(cluster_path) as f:
            clusters = f.read().splitlines()
        self.assertTrue(len(clusters) > 1, "Expected at least one coassembly to be formed")

        coassembly_dirs = glob.glob(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_*"))
        self.assertTrue(len(coassembly_dirs) > 0)
        for coassembly_dir in coassembly_dirs:
            self.assertTrue(os.path.exists(os.path.join(coassembly_dir, "assemble", "assembly", "final_contigs.fasta")))
            # No recover/bins assertion: this data is too small to produce bins (see docstring)

    def test_coassemble_long_reads_only_real(self):
        """Long-read-only coassemble test: real Nanopore long reads for two related
        M. tuberculosis isolates, downloaded directly from ENA via --sra-long-reads, with no
        --forward/--reverse/--sra short reads provided at all. Exercises the fully long-read-only
        pipeline path (no short reads anywhere in the run): base_argument_verification allowing
        no short reads, read size counting via count_bp_long_reads/combine_read_size, and
        clustering/assembly of long-read-only samples end to end. The two isolates are
        related enough to be expected to co-cluster into a single coassembly. Recovery runs
        but no bins are expected: these tiny files assemble only a handful of binnable contigs,
        so Aviary recover fails at DAS Tool ("No bins were found") and Bin Chicken carries on
        without recover outputs.
        """
        output_dir = os.path.join("example", "test_coassemble_long_reads_only_real")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken coassemble "
            f"--sra-long-reads {' '.join(MTB_SHORT_TO_LONG_ACCESSIONS.values())} "
            f"--long-read-type ont "
            f"--min-sequence-coverage 1 "
            f"--singlem-metapackage {SINGLEM_METAPACKAGE} "
            f"--run-aviary "
            f"--aviary-speed fast "
            f"--assembly-strategy megahit "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
            f"--cores 8 "
            f"--aviary-assemble-cores 8 "
            f"--aviary-assemble-memory 30 "
            f"--aviary-recover-cores 8 "
            f"--aviary-recover-memory 30 "
            f"--output {output_dir} "
            f"--retries 1 "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))
        with open(config_path) as f:
            config = YAML().load(f)
        self.assertEqual({}, config["reads_1"])
        self.assertEqual({}, config["reads_2"])
        self.assertEqual(2, len(config["long_reads"]))
        self.assertEqual("ont", config["long_read_type"])

        read_size_path = os.path.join(output_dir, "coassemble", "read_size.csv")
        self.assertTrue(os.path.exists(read_size_path))
        with open(read_size_path) as f:
            read_sizes = dict(line.strip().split(",") for line in f if line.strip())
        self.assertEqual(2, len(read_sizes))
        self.assertTrue(all(int(size) > 0 for size in read_sizes.values()))

        cluster_path = os.path.join(output_dir, "coassemble", "target", "elusive_clusters.tsv")
        self.assertTrue(os.path.exists(cluster_path))
        with open(cluster_path) as f:
            clusters = f.read().splitlines()
        self.assertTrue(len(clusters) > 1, "Expected at least one coassembly to be formed")

        coassembly_dirs = glob.glob(os.path.join(output_dir, "coassemble", "coassemble", "coassembly_*"))
        self.assertTrue(len(coassembly_dirs) > 0)
        for coassembly_dir in coassembly_dirs:
            self.assertTrue(os.path.exists(os.path.join(coassembly_dir, "assemble", "assembly", "final_contigs.fasta")))
            # No recover/bins assertion: this data is too small to produce bins (see docstring)

    def test_coassemble_sra_download_real(self):
        output_dir = os.path.join("example", "test_coassemble_sra_download_real")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken coassemble "
            f"--forward SRR8334323 SRR8334324 SRR6797127 SRR6797128 "
            f"--singlem-metapackage {SINGLEM_METAPACKAGE} "
            f"--sra "
            f"--cores 16 "
            f"--output {output_dir} "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR6797127_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR6797127_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR6797128_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR6797128_2.fastq.gz")))

        cluster_path = os.path.join(output_dir, "coassemble", "target", "elusive_clusters.tsv")
        self.assertTrue(os.path.exists(cluster_path))
        expected = "\n".join(
            [
                "\t".join([
                    "samples",
                    "length",
                    "total_targets",
                    "total_size",
                    "recover_samples",
                    "coassembly",
                ]),
                "\t".join([
                    "SRR8334323,SRR8334324",
                    "2",
                    "29",
                    "5046179100",
                    "SRR8334323,SRR8334324",
                    "coassembly_0"
                ]),
                "\t".join([
                    "SRR6797127,SRR6797128",
                    "2",
                    "10",
                    "7675876600",
                    "SRR6797127,SRR6797128",
                    "coassembly_1"
                ]),
                ""
            ]
        )
        with open(cluster_path) as f:
            self.assertEqual(expected, f.read())

    def test_update_sra_download_real(self):
        output_dir = os.path.join("example", "test_update_sra_download_real")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken update "
            f"--assemble-unmapped "
            f"--forward SRR8334323 SRR8334324 SRR7039260 "
            f"--sra "
            f"--genomes {GENOMES} "
            f"--coassemble-unbinned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'unbinned_sra.otu_table.tsv')} "
            f"--coassemble-binned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'binned_sra.otu_table.tsv')} "
            f"--coassemble-targets {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'targets.tsv')} "
            f"--coassemble-elusive-edges {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_edges.tsv')} "
            f"--coassemble-elusive-clusters {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_clusters_sra.tsv')} "
            f"--coassemble-summary {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'summary.tsv')} "
            f"--output {output_dir} "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        sra_1_path = os.path.join(output_dir, "coassemble", "sra", "SRR8334323_1.fastq.gz")
        self.assertTrue(os.path.exists(sra_1_path))
        with gzip.open(sra_1_path) as f:
            file = f.readline().decode()
            self.assertTrue("@SRR8334323.1 HS2:487:H80UEADXX:1:1101:1148:1986" in file)
            self.assertTrue("@SRR8334324.1 HS2:487:H80UEADXX:1:1101:1421:1988" not in file)

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_2.fastq.gz")))

    def test_update_specific_coassembly_sra(self):
        output_dir = os.path.join("example", "test_update_specific_coassembly_sra")
        self.setup_output_dir(output_dir)

        cmd = (
            f"binchicken update "
            f"--forward SRR8334323 SRR8334324 "
            f"--sra "
            f"--genomes {GENOMES} "
            f"--coassemble-unbinned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'unbinned_sra.otu_table.tsv')} "
            f"--coassemble-binned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'binned_sra.otu_table.tsv')} "
            f"--coassemble-targets {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'targets.tsv')} "
            f"--coassemble-elusive-edges {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_edges.tsv')} "
            f"--coassemble-elusive-clusters {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_clusters_sra_two.tsv')} "
            f"--coassemble-summary {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'summary.tsv')} "
            f"--coassemblies coassembly_0 "
            f"--output {output_dir} "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334323_2.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_1.fastq.gz")))
        self.assertTrue(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334324_2.fastq.gz")))

        self.assertFalse(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334320_1.fastq.gz")))
        self.assertFalse(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334320_2.fastq.gz")))
        self.assertFalse(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334321_1.fastq.gz")))
        self.assertFalse(os.path.exists(os.path.join(output_dir, "coassemble", "sra", "SRR8334321_2.fastq.gz")))

    def test_build_with_downloads(self):
        output_dir = os.path.abspath(os.path.join("example", "test_build_with_downloads"))
        self.setup_output_dir(output_dir)

        with in_tempdir():
            path_to_metapackage = os.path.abspath("metapackage.smpkg")
            path_to_checkm2_db = os.path.abspath("checkm2_db")
            path_to_gtdbtk_db = os.path.abspath("gtdb_release")

            cmd = (
                f"binchicken build "
                f"--singlem-metapackage {path_to_metapackage} "
                f"--gtdbtk-db {path_to_gtdbtk_db} "
                f"--checkm2-db {path_to_checkm2_db} "
                f"--download-databases "
                f"--retries 0 "
                f"--output {output_dir} "
            )
            subprocess.run(cmd, shell=True, check=True)

            # Check ENV variables are applied on activation of Bin Chicken's default env
            expected = {
                "SINGLEM_METAPACKAGE_PATH": path_to_metapackage,
                "GTDBTK_DATA_PATH": path_to_gtdbtk_db,
                "CHECKM2DB": path_to_checkm2_db,
            }
            for variable, value in expected.items():
                self.assertEqual(value, extern.run(f"{pixi_run} -e default printenv {variable}").strip())

            # Check databases downloaded
            self.assertTrue(os.path.exists(path_to_metapackage))
            self.assertTrue(os.path.exists(path_to_gtdbtk_db))
            self.assertTrue(os.path.exists(path_to_checkm2_db))

    def test_single_assembly_provided(self):
        output_dir = os.path.join("example", "test_single_assembly_provided")
        # Asserts on the rules snakemake ran, so it cannot resume from existing output.
        self.setup_output_dir(output_dir, allow_resume=False)

        cmd = (
            f"binchicken single "
            f"--forward {SAMPLE_READS_FORWARD} "
            f"--reverse {SAMPLE_READS_REVERSE} "
            f"--singlem-metapackage {METAPACKAGE} "
            f"--coassembly-samples sample_1 sample_2 "
            f"--prior-assemblies {PRIOR_ASSEMBLY} "
            f"--min-sequence-coverage 1 "
            f"--output {output_dir} "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        cluster_path = os.path.join(output_dir, "coassemble", "target", "elusive_clusters.tsv")
        self.assertTrue(os.path.exists(cluster_path))
        expected = "\n".join(
            [
                "\t".join([
                    "samples",
                    "length",
                    "total_targets",
                    "total_size",
                    "recover_samples",
                    "coassembly",
                ]),
                "\t".join([
                    "sample_1",
                    "1",
                    "5",
                    "4832",
                    "sample_1,sample_2,sample_3",
                    "sample_1"
                ]),
                "\t".join([
                    "sample_2",
                    "1",
                    "4",
                    "3926",
                    "sample_1,sample_2,sample_3",
                    "sample_2"
                ]),
                ""
            ]
        )
        with open(cluster_path) as f:
            self.assertEqual(expected, f.read())

        cmd = (
            f"binchicken single "
            f"--forward {SAMPLE_READS_FORWARD} "
            f"--reverse {SAMPLE_READS_REVERSE} "
            f"--singlem-metapackage {METAPACKAGE} "
            f"--coassembly-samples sample_1 sample_2 "
            f"--prior-assemblies {PRIOR_ASSEMBLY} "
            f"--output {output_dir} "
            f"--run-aviary "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
        )
        try:
            output_raw = subprocess.run(cmd, shell=True, check=True, capture_output=True)
            output = output_raw.stderr.decode('ascii')
        except subprocess.CalledProcessError as e:
            output = e.stderr.decode('ascii')

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        assembly_1_path = os.path.join(output_dir, "coassemble", "coassemble", "sample_1", "assemble", "assembly", "final_contigs.fasta")
        self.assertTrue(os.path.exists(assembly_1_path))
        with open(assembly_1_path) as f:
            lines = f.readlines()
            self.assertEqual(">NODE_1_length_138944_cov_12.417585\n", lines[0])
            self.assertEqual(9700, len(lines))

        assembly_2_path = os.path.join(output_dir, "coassemble", "coassemble", "sample_2", "assemble", "assembly", "final_contigs.fasta")
        self.assertTrue(os.path.exists(assembly_2_path))
        with open(assembly_2_path) as f:
            lines = f.readlines()
            self.assertEqual(">NODE_1_length_138944_cov_12.417585\n", lines[0])
            self.assertEqual(9693, len(lines))

        self.assertTrue("\naviary_assemble" not in output)
        self.assertTrue("\nprior_assemble" in output)
        self.assertTrue("\naviary_recover" in output)
        self.assertTrue("\naviary_combine" in output)

        print(output)

    def test_update_assembly_provided(self):
        output_dir = os.path.join("example", "test_update_assembly_provided")
        # Asserts on the rules snakemake ran, so it cannot resume from existing output.
        self.setup_output_dir(output_dir, allow_resume=False)
        update_dir = os.path.join("example", "test_update_assembly_provided_update")
        self.setup_output_dir(update_dir, allow_resume=False)

        cmd = (
            f"binchicken coassemble "
            f"--forward {SAMPLE_READS_FORWARD_EMPTY} "
            f"--reverse {SAMPLE_READS_REVERSE_EMPTY} "
            f"--genomes {GENOMES} "
            f"--prodigal-meta "
            f"--singlem-metapackage {METAPACKAGE} "
            f"--output {output_dir} "
        )
        subprocess.run(cmd, shell=True, check=True)

        config_path = os.path.join(output_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        cluster_path = os.path.join(output_dir, "coassemble", "target", "elusive_clusters.tsv")
        self.assertTrue(os.path.exists(cluster_path))
        expected = "\n".join(
            [
                "\t".join([
                    "samples",
                    "length",
                    "total_targets",
                    "total_size",
                    "recover_samples",
                    "coassembly",
                ]),
                "\t".join([
                    "sample_1,sample_2",
                    "2",
                    "3",
                    "8758",
                    "sample_1,sample_2,sample_3",
                    "coassembly_0"
                ]),
                ""
            ]
        )
        with open(cluster_path) as f:
            self.assertEqual(expected, f.read())

        cmd = (
            f"binchicken update "
            f"--coassemble-output {output_dir} "
            f"--coassemblies coassembly_0 "
            f"--prior-assemblies {PRIOR_COASSEMBLY} "
            f"--output {update_dir} "
            f"--run-aviary "
            f"--aviary-gtdbtk-db {GTDBTK_DB} "
            f"--aviary-checkm2-db {CHECKM2_DB} "
        )
        try:
            output_raw = subprocess.run(cmd, shell=True, check=True, capture_output=True)
            output = output_raw.stderr.decode('ascii')
        except subprocess.CalledProcessError as e:
            output = e.stderr.decode('ascii')

        config_path = os.path.join(update_dir, "config.yaml")
        self.assertTrue(os.path.exists(config_path))

        assembly_1_path = os.path.join(update_dir, "coassemble", "coassemble", "coassembly_0", "assemble", "assembly", "final_contigs.fasta")
        self.assertTrue(os.path.exists(assembly_1_path))
        with open(assembly_1_path) as f:
            lines = f.readlines()
            self.assertEqual(">NODE_1_length_138944_cov_12.417585\n", lines[0])
            self.assertEqual(9700, len(lines))

        self.assertTrue("\naviary_assemble" not in output)
        self.assertTrue("\nprior_assemble" in output)
        self.assertTrue("\naviary_recover" in output)
        self.assertTrue("\naviary_combine" in output)

        print(output)

    def test_aviary_recover_error_integration(self):
        """Expect aviary_assemble to fail with tiny test data, then check logging.
        The small input cannot be assembled, so aviary_assemble will error first.
        We assert Snakemake reports the aviary_assemble error, our handler logs the
        rule failure with a concrete log path, and that an assemble log exists.
        """
        with in_tempdir():
            cmd = (
                f"binchicken update "
                f"--forward {SAMPLE_READS_FORWARD} "
                f"--reverse {SAMPLE_READS_REVERSE} "
                f"--genomes {GENOMES} "
                f"--coassemble-output {MOCK_COASSEMBLE} "
                f"--coassemblies coassembly_0 "
                f"--run-aviary "
                f"--cores 4 "
                f"--local-cores 2 "
                f"--retries 0 "
                f"--output test "
            )

            try:
                proc = subprocess.run(cmd, shell=True, check=True, capture_output=True)
                combined = (proc.stdout or b"").decode("utf-8", errors="replace") + (proc.stderr or b"").decode("utf-8", errors="replace")
            except subprocess.CalledProcessError as e:
                combined = (e.stdout or b"").decode("utf-8", errors="replace") + (e.stderr or b"").decode("utf-8", errors="replace")

            # Snakemake should report a rule error; our wrapper should emit log dumps
            self.assertTrue(("Error in rule aviary_assemble" in combined) or ("RuleException in rule aviary_assemble" in combined))
            self.assertIn("Rule failed: aviary_assemble", combined)
            self.assertTrue(("===== BEGIN LOG (" in combined) and ("===== END LOG (" in combined))

            # Ensure an assemble log exists under the expected logs tree
            assemble_logs = glob.glob(os.path.join("test", "coassemble", "logs", "aviary", "coassembly_0_assemble", "*", "attempt*.log"))
            self.assertTrue(len(assemble_logs) > 0)

            # One of the printed log paths should match an existing file
            printed_paths = re.findall(r"BEGIN LOG \([^)]*\):\s*(.*?)\s*=====", combined)
            if printed_paths:
                # Normalize whitespace and test for existence of at least one printed log
                self.assertTrue(any(os.path.exists(p.strip()) for p in printed_paths))


class TestsSetupOutputDir(unittest.TestCase):
    """Guard the --resume behaviour of setup_output_dir, which both manual test
    classes rely on to either discard or keep output from an interrupted run."""

    def kept_existing_output(self, resume, allow_resume=True):
        """Run each class's setup_output_dir over a populated output dir, returning
        whether the pre-existing file survived. setup_output_dir ignores self, so
        call it unbound."""
        original = getattr(pytest, "resume_tests", False)
        pytest.resume_tests = resume
        try:
            kept = []
            for cls in (TestsQsub, Tests):
                with in_tempdir():
                    output_dir = "output"
                    os.makedirs(output_dir)
                    existing = os.path.join(output_dir, "existing_output")
                    with open(existing, "w") as f:
                        f.write("previous run")

                    cls.setup_output_dir(None, output_dir, allow_resume=allow_resume)
                    self.assertTrue(os.path.isdir(output_dir))
                    kept.append(os.path.exists(existing))
            return kept
        finally:
            pytest.resume_tests = original

    def test_setup_output_dir_default_deletes_existing_output(self):
        self.assertEqual([False, False], self.kept_existing_output(resume=False))

    def test_setup_output_dir_resume_keeps_existing_output(self):
        self.assertEqual([True, True], self.kept_existing_output(resume=True))

    def test_setup_output_dir_resume_disallowed_deletes_existing_output(self):
        """Tests that assert on which rules snakemake ran opt out of resume, so their
        output must be discarded even when --resume is in effect."""
        self.assertEqual([False, False], self.kept_existing_output(resume=True, allow_resume=False))


class TestsSubsampleFastq(unittest.TestCase):
    def write_fastq_gz(self, path, seqs):
        with gzip.open(path, "wt") as f:
            for i, seq in enumerate(seqs):
                f.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")

    def read_names(self, path):
        with gzip.open(path, "rt") as f:
            return [line.strip() for i, line in enumerate(f) if i % 4 == 0]

    def test_subsample_stops_after_max_bases(self):
        with in_tempdir():
            self.write_fastq_gz("in.fq.gz", ["A" * 10, "C" * 10, "G" * 10, "T" * 10])
            subsample_fastq_gz("in.fq.gz", "out.fq.gz", 15)
            # Read that crosses the limit is kept whole
            self.assertEqual(["@read0", "@read1"], self.read_names("out.fq.gz"))
            self.assertFalse(os.path.exists("out.fq.gz.tmp"))

    def test_subsample_whole_file_when_small(self):
        with in_tempdir():
            self.write_fastq_gz("in.fq.gz", ["A" * 10, "C" * 10])
            subsample_fastq_gz("in.fq.gz", "out.fq.gz", 1000)
            self.assertEqual(["@read0", "@read1"], self.read_names("out.fq.gz"))

    def test_subsample_keeps_existing_output(self):
        with in_tempdir():
            self.write_fastq_gz("in.fq.gz", ["A" * 10, "C" * 10])
            self.write_fastq_gz("out.fq.gz", ["G" * 5])
            subsample_fastq_gz("in.fq.gz", "out.fq.gz", 1000)
            self.assertEqual(["@read0"], self.read_names("out.fq.gz"))
            with gzip.open("out.fq.gz", "rt") as f:
                self.assertEqual("GGGGG", f.read().splitlines()[1])

    def test_subsample_replaces_symlink(self):
        with in_tempdir():
            self.write_fastq_gz("in.fq.gz", ["A" * 10, "C" * 10])
            os.symlink("in.fq.gz", "out.fq.gz")
            subsample_fastq_gz("in.fq.gz", "out.fq.gz", 5)
            self.assertFalse(os.path.islink("out.fq.gz"))
            self.assertEqual(["@read0"], self.read_names("out.fq.gz"))

    def test_subsample_empty_input_fails(self):
        with in_tempdir():
            self.write_fastq_gz("in.fq.gz", [])
            with self.assertRaises(ValueError):
                subsample_fastq_gz("in.fq.gz", "out.fq.gz", 1000)
            self.assertFalse(os.path.exists("out.fq.gz"))
            self.assertFalse(os.path.exists("out.fq.gz.tmp"))


if __name__ == '__main__':
    unittest.main()
