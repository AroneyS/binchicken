#!/usr/bin/env python3

import unittest
import os
import extern
import argparse
import json
from unittest.mock import patch
from bird_tool_utils import in_tempdir
from binchicken import binchicken as binchicken_module
from binchicken.common import pixi_install, pixi_run

path_to_data = os.path.join(os.path.dirname(os.path.realpath(__file__)),'data')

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
GENOMES = " ".join([os.path.join(path_to_data, "GB_GCA_013286235.1.fna")])
METAPACKAGE = os.path.join(path_to_data, "singlem_metapackage.smpkg")

MOCK_COASSEMBLE = os.path.join(path_to_data, "mock_coassemble")
MOCK_COASSEMBLIES = ' '.join([os.path.join(MOCK_COASSEMBLE, "coassemble", "coassemble", "coassembly_0")])

class Tests(unittest.TestCase):
    def test_build(self):
        with in_tempdir():
            cmd = (
                f"binchicken build "
                f"--singlem-metapackage {METAPACKAGE} "
                f"--gtdbtk-db gtdb_release "
                f"--checkm2-db CheckM2_database "
                f"--set-tmp-dir /tmp "
                f"--skip-aviary-envs "
            )
            extern.run(cmd)

            # Check ENV variables are applied on activation of Bin Chicken's default env
            expected = {
                "SINGLEM_METAPACKAGE_PATH": METAPACKAGE,
                "GTDBTK_DATA_PATH": "gtdb_release",
                "CHECKM2DB": "CheckM2_database",
                "TMPDIR": "/tmp",
            }
            for variable, value in expected.items():
                self.assertEqual(value, extern.run(f"{pixi_run} -e default printenv {variable}").strip())

            # ... and stored for the environment the test runs in
            with open(os.path.join(os.environ["CONDA_PREFIX"], "conda-meta", "state")) as f:
                env_vars = json.load(f)["env_vars"]
            for variable, value in expected.items():
                self.assertEqual(value, env_vars[variable])

            # Dryrun coassemble
            cmd = (
                f"binchicken coassemble "
                f"--forward {SAMPLE_READS_FORWARD} "
                f"--reverse {SAMPLE_READS_REVERSE} "
                f"--genomes {GENOMES} "
                f"--singlem-metapackage {METAPACKAGE} "
                f"--output test_coassemble "
                f"--dryrun "
            )
            output = extern.run(cmd)
            self.assertFalse("binchicken/workflow/env/singlem.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/coverm.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/r.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/kingfisher.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/prodigal.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/aviary.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/fastp.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/general.yml will be created." in output)

            # Dryrun evaluate
            cmd = (
                f"binchicken evaluate "
                f"--coassemble-output {MOCK_COASSEMBLE} "
                f"--aviary-outputs {MOCK_COASSEMBLIES} "
                f"--singlem-metapackage {METAPACKAGE} "
                f"--output test_evaluate "
                f"--dryrun "
            )
            output = extern.run(cmd)
            self.assertFalse("binchicken/workflow/env/singlem.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/coverm.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/r.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/kingfisher.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/prodigal.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/aviary.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/fastp.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/general.yml will be created." in output)

            # Dryrun update
            cmd = (
                f"binchicken update "
                f"--assemble-unmapped "
                f"--forward SRR8334323 SRR8334324 "
                f"--sra "
                f"--run-aviary "
                f"--aviary-gtdbtk-db gtdb_release "
                f"--aviary-checkm2-db CheckM2_database "
                f"--genomes {GENOMES} "
                f"--coassemble-unbinned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'unbinned_sra.otu_table.tsv')} "
                f"--coassemble-binned {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'appraise', 'binned_sra.otu_table.tsv')} "
                f"--coassemble-targets {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'targets.tsv')} "
                f"--coassemble-elusive-edges {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_edges.tsv')} "
                f"--coassemble-elusive-clusters {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'target', 'elusive_clusters_sra.tsv')} "
                f"--coassemble-summary {os.path.join(MOCK_COASSEMBLE, 'coassemble', 'summary.tsv')} "
                f"--output test_update "
                f"--dryrun "
            )
            output = extern.run(cmd)
            self.assertFalse("binchicken/workflow/env/singlem.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/coverm.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/r.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/kingfisher.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/prodigal.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/aviary.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/fastp.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/general.yml will be created." in output)

            # Dryrun iterate
            cmd = (
                f"binchicken iterate "
                f"--aviary-outputs {MOCK_COASSEMBLIES} "
                f"--forward {SAMPLE_READS_FORWARD} "
                f"--reverse {SAMPLE_READS_REVERSE} "
                f"--genomes {GENOMES} "
                f"--singlem-metapackage {METAPACKAGE} "
                f"--output test_iterate "
                f"--dryrun "
            )
            output = extern.run(cmd)
            self.assertFalse("binchicken/workflow/env/singlem.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/coverm.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/r.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/kingfisher.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/prodigal.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/aviary.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/fastp.yml will be created." in output)
            self.assertFalse("binchicken/workflow/env/general.yml will be created." in output)


    def test_build_envs_before_download(self):
        # Database downloads run inside pixi envs with `pixi run --as-is`, which requires them to be installed
        with in_tempdir():
            args = argparse.Namespace(
                output=".", set_tmp_dir=None, singlem_metapackage="missing_metapackage.smpkg",
                gtdbtk_db=None, checkm2_db=None, metabuli_db=None, download_databases=True,
                cores=1, dryrun=False, snakemake_profile="", local_cores=1, retries=None,
                snakemake_args="", skip_aviary_envs=False, build_gpu=False,
            )
            calls = []
            with patch.object(binchicken_module, "configure_variables"), \
                 patch.object(binchicken_module.extern, "run", side_effect=lambda cmd: calls.append(("run", cmd))), \
                 patch.object(binchicken_module, "run_workflow", side_effect=lambda **kwargs: calls.append(("workflow", kwargs["workflow"]))):
                binchicken_module.build(args)

            self.assertEqual(("run", pixi_install), calls[0])
            self.assertTrue("aviary build" in calls[1][1])
            self.assertEqual(("workflow", "download.smk"), calls[2])

    def make_env(self, prefix, state=None):
        os.makedirs(os.path.join(prefix, "conda-meta"))
        if state is not None:
            with open(os.path.join(prefix, "conda-meta", "state"), "w") as f:
                f.write(state)

    def read_state(self, prefix):
        with open(os.path.join(prefix, "conda-meta", "state")) as f:
            return json.load(f)

    def test_set_env_state_variables_new_state(self):
        with in_tempdir():
            self.make_env("env")
            self.assertTrue(binchicken_module.set_env_state_variables("env", {"CHECKM2DB": "/db"}))
            self.assertEqual({"env_vars": {"CHECKM2DB": "/db"}}, self.read_state("env"))

    def test_set_env_state_variables_empty_state(self):
        with in_tempdir():
            self.make_env("env", state="")
            self.assertTrue(binchicken_module.set_env_state_variables("env", {"CHECKM2DB": "/db"}))
            self.assertEqual({"env_vars": {"CHECKM2DB": "/db"}}, self.read_state("env"))

    def test_set_env_state_variables_merges(self):
        with in_tempdir():
            # Other variables and other conda state keys are kept, existing values replaced
            self.make_env("env", state=json.dumps({"env_vars": {"KEEP": "1", "CHECKM2DB": "/old"}, "other": "x"}))
            self.assertTrue(binchicken_module.set_env_state_variables("env", {"CHECKM2DB": "/new", "TMPDIR": "/tmp"}))
            self.assertEqual(
                {"env_vars": {"KEEP": "1", "CHECKM2DB": "/new", "TMPDIR": "/tmp"}, "other": "x"},
                self.read_state("env"),
            )
            self.assertFalse(os.path.exists(os.path.join("env", "conda-meta", "state.tmp")))

    def test_set_env_state_variables_not_env(self):
        with in_tempdir():
            os.makedirs("not_env")
            self.assertFalse(binchicken_module.set_env_state_variables("not_env", {"CHECKM2DB": "/db"}))
            self.assertFalse(os.path.exists(os.path.join("not_env", "conda-meta")))

    def configure_with_envs(self, variables, outer_prefix):
        env = {k: v for k, v in os.environ.items() if k != "CONDA_PREFIX"}
        if outer_prefix is not None:
            env["CONDA_PREFIX"] = outer_prefix
        with patch.dict(os.environ, env, clear=True), \
             patch.object(binchicken_module.extern, "run", return_value=os.path.abspath("default_env") + "\n"):
            binchicken_module.configure_variables(variables)
            return {k: os.environ.get(k) for k in variables}

    def test_configure_variables_default_and_outer(self):
        with in_tempdir():
            self.make_env("default_env")
            self.make_env("outer_env")
            process_env = self.configure_with_envs({"CHECKM2DB": "/db"}, os.path.abspath("outer_env"))
            self.assertEqual({"CHECKM2DB": "/db"}, process_env)
            self.assertEqual({"env_vars": {"CHECKM2DB": "/db"}}, self.read_state("default_env"))
            self.assertEqual({"env_vars": {"CHECKM2DB": "/db"}}, self.read_state("outer_env"))

    def test_configure_variables_no_outer(self):
        with in_tempdir():
            self.make_env("default_env")
            with self.assertLogs(level="WARNING") as logs:
                self.configure_with_envs({"CHECKM2DB": "/db"}, None)
            self.assertIn("CONDA_PREFIX unset", "\n".join(logs.output))
            self.assertEqual({"env_vars": {"CHECKM2DB": "/db"}}, self.read_state("default_env"))

    def test_configure_variables_missing_default_env(self):
        with in_tempdir():
            self.make_env("outer_env")
            with self.assertRaises(ValueError):
                self.configure_with_envs({"CHECKM2DB": "/db"}, os.path.abspath("outer_env"))

if __name__ == '__main__':
    unittest.main()
