#!/usr/bin/env python3

import unittest
import os
import random
os.environ["POLARS_MAX_THREADS"] = "1"
import polars as pl
from polars.testing import assert_frame_equal, assert_series_equal
from binchicken.workflow.scripts.cluster_graph import pipeline, join_list_subsets, accumulate_clusters, find_recover_candidates, select_clusters

ELUSIVE_EDGES_COLUMNS={
    "style": str,
    "cluster_size": int,
    "samples": str,
    "target_ids": str,
    }
READ_SIZE_COLUMNS={
    "sample": str,
    "read_size": int,
}
ELUSIVE_CLUSTERS_COLUMNS={
    "samples": str,
    "length": int,
    "total_targets": float,
    "total_size": int,
    "recover_samples": str,
    "coassembly": str,
    }

CAT_CLUSTERS_COLUMNS={
    "samples_hash": pl.UInt64,
    "samples": pl.List(pl.Utf8),
    "length": int,
    "target_ids": pl.List(pl.UInt32),
    "total_targets": float,
    "total_size": int,
    }
SAMPLE_TARGETS_COLUMNS={
    "recover_candidates": pl.Utf8,
    "target_ids": pl.List(pl.UInt32),
    }
CAT_RECOVERY_COLUMNS={
    "samples_hash": pl.UInt64,
    "samples": pl.List(pl.Utf8),
    "length": int,
    "target_ids": pl.List(pl.UInt32),
    "total_targets": float,
    "total_size": int,
    "recover_candidates": pl.List(pl.Utf8),
    }

TARGET_WEIGHTING_COLUMNS = {
    "target": str,
    "weight": float,
}

class Tests(unittest.TestCase):
    def assertDataFrameEqual(self, a, b, check_row_order=True):
        assert_frame_equal(a, b, check_dtypes=False, check_row_order=check_row_order)

    def assertSeriesEqual(self, a, b):
        assert_series_equal(a, b, check_dtypes=False)

    def test_cluster_graph(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "sample_2,sample_1", "0,1,2"],
            ["match", 2, "sample_1,sample_3", "1,2"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["sample_1", 1000],
            ["sample_2", 2000],
            ["sample_3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["sample_1,sample_2", 2, 3, 3000, "sample_1,sample_2,sample_3", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_two_components(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1"],
            ["match", 2, "1,3", "1,2"],
            ["match", 2, "2,3", "1,2,3"],
            ["match", 2, "4,5", "4,5,6,7"],
            ["match", 2, "4,6", "4,5,6,7,8"],
            ["match", 2, "5,6", "4,5,6,7,8,9"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["5,6", 2, 6, 2000, "4,5,6", "coassembly_0"],
            ["2,3", 2, 3, 2000, "1,2,3", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_single_bud(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1,2"],
            ["directional", 2, "2,1", "1,2"],
            ["directional", 2, "1,3", "1,3"],
            ["directional", 2, "3,1", "1,3"],
            ["directional", 2, "1,4", "1,4"],
            ["directional", 2, "4,1", "1,4"],
            ["directional", 2, "2,3", "2,3"],
            ["directional", 2, "3,2", "2,3"],
            ["directional", 2, "2,4", "2,4"],
            ["directional", 2, "4,2", "2,4"],
            ["directional", 2, "3,4", "3,4"],
            ["directional", 2, "4,3", "3,4"],
            ["directional", 2, "4,5", "5"],
            ["directional", 2, "5,4", "5"],
            ["singleton", 1, "4", "6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["4", 1, 6, 4000, "1,2,3,4", "coassembly_0"],
            ["1", 1, 4, 1000, "1,2,3,4", "coassembly_1"],
            ["2", 1, 4, 2000, "1,2,3,4", "coassembly_2"],
            ["3", 1, 4, 3000, "1,2,3,4", "coassembly_3"],
            ["5", 1, 1, 5000, "4,5", "coassembly_4"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=4,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_single_bud_choice(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1,2,3,4"],
            ["directional", 2, "2,1", "1,2,3,4"],
            ["directional", 2, "3,1", "5"],
            ["directional", 2, "1,3", "5"],
            ["directional", 2, "3,2", "6,7"],
            ["directional", 2, "2,3", "6,7"],
            ["singleton", 1, "3", "8"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["2", 1, 6, 1000, "1,2", "coassembly_0"],
            ["1", 1, 5, 1000, "1,2", "coassembly_1"],
            ["3", 1, 4, 1000, "2,3", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_single_simple(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1,2"],
            ["directional", 2, "2,1", "2,3"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1", 1, 2, 1000, "1,2", "coassembly_0"],
            ["2", 1, 2, 2000, "1,2", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_single_imbalanced(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1,2,3,4,5,6,7,8,9,10"],
            ["directional", 2, "2,1", "2,3"],
            ["singleton", 1, "1", "11"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1", 1, 11, 1000, "1,2", "coassembly_0"],
            ["2", 1, 2, 2000, "1,2", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_single_singleton_only(self):
        elusive_edges = pl.DataFrame([
            ["singleton", 1, "1", "1,2"],
            ["singleton", 1, "2", "3,4"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1", 1, 2, 1000, "1", "coassembly_0"],
            ["2", 1, 2, 2000, "2", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_double_bud(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "1,4", "1,4"],
            ["match", 2, "2,3", "2,3"],
            ["match", 2, "2,4", "2,4"],
            ["match", 2, "3,4", "1,3,4"],
            ["match", 2, "4,5", "5"],
            ["match", 2, "4,6", "5"],
            ["match", 2, "5,6", "5,6,7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 3, 3000, "1,2,3,4", "coassembly_0"],
            ["3,4", 2, 3, 7000, "1,2,3,4", "coassembly_1"],
            ["5,6", 2, 3, 11000, "4,5,6", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=4,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_double_bud_choice(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "2,3", "1,3"],
            ["match", 2, "4,1", "4"],
            ["match", 2, "4,3", "5"],
            ["match", 2, "5,1", "4"],
            ["match", 2, "5,3", "6"],
            ["match", 2, "4,5", "4,5,6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 3, 3000, "1,2,3", "coassembly_0"],
            ["4,5", 2, 3, 9000, "3,4,5", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=3,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_double_bud_irrelevant_targets(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "2,3", "1,3"],
            ["match", 2, "4,1", "4"],
            ["match", 2, "4,3", "7"],
            ["match", 2, "5,1", "4"],
            ["match", 2, "5,3", "8"],
            ["match", 2, "4,5", "4,5,6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 3, 3000, "1,2,3", "coassembly_0"],
            ["4,5", 2, 3, 9000, "1,4,5", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=3,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_two_samples_among_many(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "9,10"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 2, 2000, "1,2", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_no_edges(self):
        elusive_edges = pl.DataFrame([
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_single_assembly(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1"],
            ["directional", 2, "2,1", "1"],
            ["directional", 2, "1,3", "1,2"],
            ["directional", 2, "3,1", "1,2"],
            ["directional", 2, "2,3", "1,2,3"],
            ["directional", 2, "3,2", "1,2,3"],
            ["directional", 2, "4,5", "4,5,6,7"],
            ["directional", 2, "5,4", "4,5,6,7"],
            ["directional", 2, "4,6", "4,5,6,7,8"],
            ["directional", 2, "6,4", "4,5,6,7,8"],
            ["directional", 2, "5,6", "4,5,6,7,8,9"],
            ["directional", 2, "6,5", "4,5,6,7,8,9"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["5", 1, 6, 1000, "4,5,6", "5"],
            ["6", 1, 6, 1000, "4,5,6", "6"],
            ["4", 1, 5, 1000, "4,5,6", "4"],
            ["2", 1, 3, 1000, "1,2,3", "2"],
            ["3", 1, 3, 1000, "1,2,3", "3"],
            ["1", 1, 2, 1000, "1,2,3", "1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=4,
            single_assembly=True
            )
        self.assertDataFrameEqual(expected, observed, check_row_order=False)

    def test_cluster_only_large_clusters(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "9,10"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 10000],
            ["2", 10000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, MAX_COASSEMBLY_SIZE=2000)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_larger_match(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "3,4", "1,4"],
            ["match", 3, "1,2,3", "1"],
            ["match", 3, "4,5,6", "4,5,6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["4,5,6", 3, 3, 3000, "3,4,5,6", "coassembly_0"],
            ["1,2,3", 3, 1, 3000, "1,2,3,4", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=4,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_larger_match_options(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "3,4", "1,4,5"],
            ["match", 3, "1,2,3", "1,2,3,4"],
            ["match", 3, "2,3,4", "1,4"],
            ["match", 3, "4,5,6", "4,5,6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2,3", 3, 4, 3000, "1,2,3,4", "coassembly_0"],
            ["4,5,6", 3, 3, 3000, "3,4,5,6", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=4,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_three_samples(self):
        # 1: 1 2 3 4
        # 2: 1 2 3
        # 3: 1   3   5
        # 4:       4 5 6 7 8 9
        # 5:           6 7     10 11 12
        # 6:           6   8 9 10 11 12

        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "2,3", "1,3"],
            ["match", 2, "4,1", "4"],
            ["match", 2, "4,3", "5"],
            ["match", 2, "4,5", "6,7"],
            ["match", 2, "4,6", "8,9"],
            ["match", 2, "5,6", "10,11,12"],
            ["pool", 3, "1,2,3", "1,3"],
            ["pool", 3, "4,5,6", "6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2,3", 3, 2, 6000, "1,2,3", "coassembly_0"],
            ["4,5,6", 3, 1, 15000, "4,5,6", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=3,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_three_samples_min_cluster(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "2,3", "1,3"],
            ["match", 2, "4,1", "4"],
            ["match", 2, "4,3", "5"],
            ["match", 2, "4,5", "6,7"],
            ["match", 2, "4,6", "8,9"],
            ["match", 2, "5,6", "10,11,12"],
            ["pool", 3, "1,2,3", "1,3"],
            ["pool", 3, "4,5,6", "6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2,3", 3, 2, 6000, "1,2,3", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=3,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3,
            MIN_CLUSTER_TARGETS=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_three_samples_max_sample(self):
        elusive_edges = pl.DataFrame([
            ["pool", 3, "1,2,3", "1,3"],
            ["pool", 3, "1,2,3,4,5,6", "2"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2,3", 3, 3, 6000, "1,2,3,4,5,6", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=6,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3,
            MAX_SAMPLES_COMBINATIONS=5,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_three_samples_small_combinations(self):
        elusive_edges = pl.DataFrame([
            ["pool", 3, "1,2,3", "1,3"],
            ["pool", 3, "4,5,6,7", "5,6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
            ["7", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2,3", 3, 2, 6000, "1,2,3", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=3,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3,
            MIN_CLUSTER_TARGETS=2,
            MAX_SAMPLES_COMBINATIONS=3,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_four_samples(self):
        # 1: 0   2 3 4
        # 2: 0 1   3 4
        # 3: 0 1 2   4
        # 4: 0 1 2 3 4

        # 5:   1         6 7 8 9 10
        # 6:           5   7 8
        # 7:           5 6   8
        # 8:                 8 9 10

        elusive_edges = pl.DataFrame([
            # pairs of 1,2,3,4
            ["match", 2, "1,2", "0,3,4"],
            ["match", 2, "1,3", "0,2,4"],
            ["match", 2, "1,4", "0,2,3,4"],
            ["match", 2, "2,3", "0,1,4"],
            ["match", 2, "2,4", "0,1,3,4"],
            ["match", 2, "3,4", "0,1,2,4"],
            # pairs of 5,6,7,8
            ["match", 2, "5,6", "7,8"],
            ["match", 2, "5,7", "6,8"],
            ["match", 2, "5,8", "8,9,10"],
            ["match", 2, "6,7", "5,8"],
            ["match", 2, "6,8", "8"],
            ["match", 2, "7,8", "8"],
            # joint pairs
            ["match", 2, "2,5", "1"],
            ["match", 2, "3,5", "1"],
            ["match", 2, "4,5", "1"],
            # triplets
            ["pool", 3, "2,3,4,5", "1"],
            ["pool", 3, "1,3,4", "0,2"],
            ["pool", 3, "1,2,4", "0,3"],
            ["pool", 3, "1,2,3,4", "0,4"],
            ["pool", 3, "5,6,7,8", "8"],
            # quads
            ["pool", 4, "2,3,4,5", "1"],
            ["pool", 4, "1,2,3,4", "0,4"],
            ["pool", 4, "5,6,7,8", "8"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
            ["7", 7000],
            ["8", 8000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,4", 2, 4, 5000, "1,2,3,4", "coassembly_0"],
            ["2,3", 2, 3, 5000, "1,2,3,4", "coassembly_1"],
            ["1,2,4", 3, 3, 7000, "1,2,3,4", "coassembly_2"],
            ["5,8", 2, 3, 13000, "5,6,7,8", "coassembly_3"],
            ["1,2,3,4", 4, 2, 10000, "1,2,3,4", "coassembly_4"],
            ["6,7", 2, 2, 13000, "5,6,7,8", "coassembly_5"],
            ["5,6,7", 3, 1, 18000, "5,6,7,8", "coassembly_6"],
            ["5,6,7,8", 4, 1, 26000, "5,6,7,8", "coassembly_7"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=4,
            MIN_COASSEMBLY_SAMPLES=2,
            MAX_COASSEMBLY_SAMPLES=4,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_preclustered_input(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "sample_1,sample_2", "1359244014492035223,3314627838873786920"],
            ["match", 2, "sample_1,sample_5", "1359244014492035223"],
            ["match", 2, "sample_2,sample_5", "1359244014492035223"],
            ["match", 2, "sample_3,sample_5", "5802119045849692851,7811645178460805746"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["sample_1", 4832],
            ["sample_2", 3926],
            ["sample_3", 3624],
            ["sample_5", 3624],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["sample_3,sample_5", 2, 2, 7248, "sample_3,sample_5", "coassembly_0"],
            ["sample_1,sample_2", 2, 2, 8758, "sample_1,sample_2,sample_5", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MIN_COASSEMBLY_SAMPLES=2,
            MAX_COASSEMBLY_SAMPLES=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_exclude_coassemblies(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1"],
            ["match", 2, "1,3", "1,2"],
            ["match", 2, "2,3", "1,2,3"],
            ["match", 2, "4,5", "4,5,6,7"],
            ["match", 2, "4,6", "4,5,6,7,8"],
            ["match", 2, "5,6", "4,5,6,7,8,9"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
            ["4", 1000],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["4,6", 2, 5, 2000, "4,5,6", "coassembly_0"],
            ["1,3", 2, 2, 2000, "1,2,3", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, EXCLUDE_COASSEMBLIES=["2,3", "5,6"])
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_restrict_coassembly_samples(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "1,4", "1,4"],
            ["match", 2, "2,3", "2,3"],
            ["match", 2, "2,4", "2,4"],
            ["match", 2, "3,4", "1,3,4"],
            ["match", 2, "4,5", "5"],
            ["match", 2, "4,6", "5"],
            ["match", 2, "5,6", "5,6,7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 3, 3000, "1,2,3,4", "coassembly_0"],
            ["4,5", 2, 1, 9000, "4,5,6", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=4,
            COASSEMBLY_SAMPLES=["1", "2", "4", "5"],
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_restrict_coassembly_samples_no_overlap(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2"],
            ["match", 2, "1,3", "3"],
            ["match", 2, "2,3", "3"],
            ["match", 2, "4,5", "1"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 2, 3000, "1,2,4,5", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_RECOVERY_SAMPLES=4,
            COASSEMBLY_SAMPLES=["1", "2"],
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_restrict_coassembly_samples_single_assembly(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1,2,3,4"],
            ["directional", 2, "2,1", "1,2,3,4"],
            ["directional", 2, "3,1", "5"],
            ["directional", 2, "1,3", "5"],
            ["directional", 2, "3,2", "6,7"],
            ["directional", 2, "2,3", "6,7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["2", 1, 6, 1000, "1,2,3", "2"],
            ["1", 1, 5, 1000, "1,2,3", "1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=4,
            COASSEMBLY_SAMPLES=["1", "2"],
            single_assembly=True,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_restrict_coassembly_samples_single_assembly_asymmetric(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1"],
            ["directional", 2, "2,1", "1,2,3,4"],
            ["directional", 2, "3,1", "5"],
            ["directional", 2, "1,3", "5,8"],
            ["directional", 2, "3,2", "6,7"],
            ["directional", 2, "2,3", "6,7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["2", 1, 6, 1000, "1,2", "2"],
            ["1", 1, 3, 1000, "1,3", "1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=2,
            COASSEMBLY_SAMPLES=["1", "2"],
            single_assembly=True
            )
        self.assertDataFrameEqual(expected, observed, check_row_order=False)

    def test_cluster_restrict_coassembly_samples_changed_len(self):
        elusive_edges = pl.DataFrame([
            ["pool", 3, "1,2,3,4,5,6", "1,3"],
            ["pool", 3, "1,2,3,4", "4"],
            ["pool", 3, "1,2,3", "6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2,3", 3, 4, 6000, "1,2,3,4", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            MAX_COASSEMBLY_SAMPLES=3,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_RECOVERY_SAMPLES=4,
            COASSEMBLY_SAMPLES=["1", "2", "3", "4"],
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_graph_weightings(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "sample_2,sample_1", "0,1,2"],
            ["match", 2, "sample_1,sample_3", "1,3"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["sample_1", 1000],
            ["sample_2", 2000],
            ["sample_3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)
        weightings = pl.DataFrame([
            ["0", 0.01],
            ["1", 0.01],
            ["2", 0.01],
            ["3", 0.5],
        ], orient="row", schema=TARGET_WEIGHTING_COLUMNS)

        expected = pl.DataFrame([
            ["sample_1,sample_3", 2, 0.51, 2000, "sample_1,sample_2,sample_3", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, weightings)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_graph_weightings_empty(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "sample_2,sample_1", "0,1,2"],
            ["match", 2, "sample_1,sample_3", "1,3"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["sample_1", 1000],
            ["sample_2", 2000],
            ["sample_3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)
        weightings = pl.DataFrame([
        ], orient="row", schema=TARGET_WEIGHTING_COLUMNS)

        expected = pl.DataFrame([
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, weightings)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_graph_anchored(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "sample_2,sample_1", "0,1,2"],
            ["match", 2, "sample_1,sample_3", "1,2"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["sample_1", 1000],
            ["sample_2", 2000],
            ["sample_3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)
        anchor_samples = set(["sample_3"])

        expected = pl.DataFrame([
            ["sample_1,sample_3", 2, 2, 2000, "sample_1,sample_2,sample_3", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, anchor_samples=anchor_samples)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_anchored_single_bud_choice(self):
        elusive_edges = pl.DataFrame([
            ["directional", 2, "1,2", "1,2,3,4"],
            ["directional", 2, "2,1", "1,2,3,4"],
            ["directional", 2, "3,1", "5"],
            ["directional", 2, "1,3", "5"],
            ["directional", 2, "3,2", "6,7"],
            ["directional", 2, "2,3", "6,7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)
        anchor_samples = set(["3"])

        expected = pl.DataFrame([
            ["3", 1, 3, 1000, "2,3", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            anchor_samples=anchor_samples,
            MAX_COASSEMBLY_SAMPLES=1,
            MIN_COASSEMBLY_SAMPLES=1,
            MAX_RECOVERY_SAMPLES=2,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_anchored_three_samples(self):
        # 1: 1 2 3 4
        # 2: 1 2 3
        # 3: 1   3   5
        # 4:       4 5 6 7 8 9
        # 5:           6 7     10 11 12
        # 6:           6   8 9 10 11 12

        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "1,2,3"],
            ["match", 2, "1,3", "1,3"],
            ["match", 2, "2,3", "1,3"],
            ["match", 2, "4,1", "4"],
            ["match", 2, "4,3", "5"],
            ["match", 2, "4,5", "6,7"],
            ["match", 2, "4,6", "8,9"],
            ["match", 2, "5,6", "10,11,12"],
            ["pool", 3, "1,2,3", "1,3"],
            ["pool", 3, "4,5,6", "6"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
        ], orient="row", schema=READ_SIZE_COLUMNS)
        anchor_samples = set(["5"])

        expected = pl.DataFrame([
            ["4,5,6", 3, 1, 15000, "4,5,6", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            anchor_samples=anchor_samples,
            MAX_RECOVERY_SAMPLES=3,
            MIN_COASSEMBLY_SAMPLES=3,
            MAX_COASSEMBLY_SAMPLES=3,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_anchored_four_samples(self):
        # 1: 0   2 3 4
        # 2: 0 1   3 4
        # 3: 0 1 2   4
        # 4: 0 1 2 3 4

        # 5:   1         6 7 8 9 10
        # 6:           5   7 8
        # 7:           5 6   8
        # 8:                 8 9 10

        elusive_edges = pl.DataFrame([
            # pairs of 1,2,3,4
            ["match", 2, "1,2", "0,3,4"],
            ["match", 2, "1,3", "0,2,4"],
            ["match", 2, "1,4", "0,2,3,4"],
            ["match", 2, "2,3", "0,1,4"],
            ["match", 2, "2,4", "0,1,3,4"],
            ["match", 2, "3,4", "0,1,2,4"],
            # pairs of 5,6,7,8
            ["match", 2, "5,6", "7,8"],
            ["match", 2, "5,7", "6,8"],
            ["match", 2, "5,8", "8,9,10"],
            ["match", 2, "6,7", "5,8"],
            ["match", 2, "6,8", "8"],
            ["match", 2, "7,8", "8"],
            # joint pairs
            ["match", 2, "2,5", "1"],
            ["match", 2, "3,5", "1"],
            ["match", 2, "4,5", "1"],
            # triplets
            ["pool", 3, "2,3,4,5", "1"],
            ["pool", 3, "1,3,4", "0,2"],
            ["pool", 3, "1,2,4", "0,3"],
            ["pool", 3, "1,2,3,4", "0,4"],
            ["pool", 3, "5,6,7,8", "8"],
            # quads
            ["pool", 4, "2,3,4,5", "1"],
            ["pool", 4, "1,2,3,4", "0,4"],
            ["pool", 4, "5,6,7,8", "8"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 2000],
            ["3", 3000],
            ["4", 4000],
            ["5", 5000],
            ["6", 6000],
            ["7", 7000],
            ["8", 8000],
        ], orient="row", schema=READ_SIZE_COLUMNS)
        anchor_samples = set(["1", "2", "5"])

        expected = pl.DataFrame([
            ["1,4", 2, 4, 5000, "1,2,3,4", "coassembly_0"],
            ["2,3", 2, 3, 5000, "1,2,3,4", "coassembly_1"],
            ["1,2,4", 3, 3, 7000, "1,2,3,4", "coassembly_2"],
            ["5,8", 2, 3, 13000, "5,6,7,8", "coassembly_3"],
            ["1,2,3,4", 4, 2, 10000, "1,2,3,4", "coassembly_4"],
            # ["6,7", 2, 2, 13000, "5,6,7,8", "coassembly_5"],
            ["5,6,7", 3, 1, 18000, "5,6,7,8", "coassembly_5"],
            ["5,6,7,8", 4, 1, 26000, "5,6,7,8", "coassembly_6"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(
            elusive_edges,
            read_size,
            anchor_samples=anchor_samples,
            MAX_RECOVERY_SAMPLES=4,
            MIN_COASSEMBLY_SAMPLES=2,
            MAX_COASSEMBLY_SAMPLES=4,
            )
        self.assertDataFrameEqual(expected, observed)

    def test_join_list_subsets(self):
        with pl.StringCache():
            df1 = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2],
                        [["b", "c", "d"], ["2"], 3],
                        [["a", "b", "c", "d"], ["3"], 4],
                        [["d", "e", "f"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 4],
                    ], orient="row", schema=["samples", "target_ids", "length"])
                .with_columns(
                    pl.col("samples").cast(pl.List(pl.Categorical)),
                    pl.col("length").cast(pl.UInt32),
                    )
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            df2 = (
                pl.DataFrame([
                        [["a", "b"], ["2"], 2],
                        [["b", "c"], ["2"], 2],
                        [["c", "d"], ["3"], 2],
                        [["b", "c", "d"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 3],
                        [["b", "c", "d"], ["6"], 2],
                    ], orient="row", schema=["samples", "target_ids", "cluster_size"])
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            expected = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2, ["2"]],
                        [["b", "c", "d"], ["2"], 3, ["4", "5"]],
                        [["a", "b", "c", "d"], ["3"], 4, []],
                        [["d", "e", "f"], ["4"], 3, []],
                        [["b", "c", "d", "g"], ["5"], 4, []],
                    ], orient="row", schema=["samples", "target_ids", "length", "extra_targets"])
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
                .select("samples", "target_ids", "length", "samples_hash", "extra_targets")
            )

            observed = (
                join_list_subsets(df1, df2)
                .with_columns(pl.col("extra_targets").list.sort())
            )
            self.assertDataFrameEqual(expected, observed)

    def test_join_list_subsets_empty_inputs(self):
        with pl.StringCache():
            df1 = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2],
                        [["b", "c", "d"], ["2"], 3],
                        [["a", "b", "c", "d"], ["3"], 4],
                        [["d", "e", "f"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 4],
                    ], orient="row", schema=["samples", "target_ids", "length"])
                .with_columns(
                    pl.col("samples").cast(pl.List(pl.Categorical)),
                    pl.col("length").cast(pl.UInt32),
                    )
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            df2 = (
                pl.DataFrame([], orient="row", schema={
                    "samples": pl.List(pl.Categorical),
                    "target_ids": pl.List(str),
                    "samples_hash": pl.UInt64,
                    "cluster_size": int,
                    })
            )

            expected = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2, []],
                        [["b", "c", "d"], ["2"], 3, []],
                        [["a", "b", "c", "d"], ["3"], 4, []],
                        [["d", "e", "f"], ["4"], 3, []],
                        [["b", "c", "d", "g"], ["5"], 4, []],
                    ], orient="row", schema=["samples", "target_ids", "length", "extra_targets"])
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
                .select("samples", "target_ids", "length", "samples_hash", "extra_targets")
            )

            observed = (
                join_list_subsets(df1, df2)
                .with_columns(pl.col("extra_targets").list.sort())
            )
            self.assertDataFrameEqual(expected, observed)

    def test_join_list_subsets_lazy(self):
        with pl.StringCache():
            df1 = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2],
                        [["b", "c", "d"], ["2"], 3],
                        [["a", "b", "c", "d"], ["3"], 4],
                        [["d", "e", "f"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 4],
                    ], orient="row", schema=["samples", "target_ids", "length"])
                .lazy()
                .with_columns(
                    pl.col("samples").cast(pl.List(pl.Categorical)),
                    pl.col("length").cast(pl.UInt32),
                    )
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            df2 = (
                pl.DataFrame([
                        [["a", "b"], ["2"], 2],
                        [["b", "c"], ["2"], 2],
                        [["c", "d"], ["3"], 2],
                        [["b", "c", "d"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 3],
                        [["b", "c", "d"], ["6"], 2],
                    ], orient="row", schema=["samples", "target_ids", "cluster_size"])
                .lazy()
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            expected = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2, ["2"]],
                        [["b", "c", "d"], ["2"], 3, ["4", "5"]],
                        [["a", "b", "c", "d"], ["3"], 4, []],
                        [["d", "e", "f"], ["4"], 3, []],
                        [["b", "c", "d", "g"], ["5"], 4, []],
                    ], orient="row", schema=["samples", "target_ids", "length", "extra_targets"])
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
                .select("samples", "target_ids", "length", "samples_hash", "extra_targets")
            )

            observed = (
                join_list_subsets(df1, df2)
                .with_columns(pl.col("extra_targets").list.sort())
                .collect()
            )
            self.assertDataFrameEqual(expected, observed)

    def test_join_list_subsets_no_len_2(self):
        with pl.StringCache():
            df1 = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2],
                        [["b", "c", "d"], ["2"], 3],
                        [["a", "b", "c", "d"], ["3"], 4],
                        [["d", "e", "f"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 4],
                    ], orient="row", schema=["samples", "target_ids", "length"])
                .with_columns(
                    pl.col("samples").cast(pl.List(pl.Categorical)),
                    pl.col("length").cast(pl.UInt32),
                    )
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            df2 = (
                pl.DataFrame([
                        [["b", "c", "d"], ["4"], 3],
                        [["b", "c", "d", "g"], ["5"], 3],
                        [["b", "c", "d"], ["6"], 4],
                    ], orient="row", schema=["samples", "target_ids", "cluster_size"])
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
            )

            expected = (
                pl.DataFrame([
                        [["a", "b"], ["1"], 2, []],
                        [["b", "c", "d"], ["2"], 3, ["4", "5"]],
                        [["a", "b", "c", "d"], ["3"], 4, []],
                        [["d", "e", "f"], ["4"], 3, []],
                        [["b", "c", "d", "g"], ["5"], 4, []],
                    ], orient="row", schema=["samples", "target_ids", "length", "extra_targets"])
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                .with_columns(samples_hash = pl.col("samples").list.sort().hash())
                .select("samples", "target_ids", "length", "samples_hash", "extra_targets")
            )

            observed = (
                join_list_subsets(df1, df2)
                .with_columns(pl.col("extra_targets").list.sort())
            )
            self.assertDataFrameEqual(expected, observed)

    def test_accumulate_clusters(self):
        input = [[1,2,3], [1,2,4], [4,5,6], [4,5,7], [7,8,9], [7,8,10], [10,11,12], [10,11]]

        expected = pl.Series([True, False, True, False, True, False, True, True], dtype=pl.Boolean)
        observed = accumulate_clusters(input)
        self.assertSeriesEqual(observed, expected)

    def test_accumulate_clusters_diff_sample_sizes(self):
        input = [[1,2,3], [1,2], [1,2,4], [2,3], [4,5,6], [3,4], [4,5,7], [4,5], [7,8,9], [7,8,10], [10,11,12], [10,11], [1,2,3,4], [1,2,3,4,5], [1,2,3,4,5,6]]

        expected = pl.Series([True, True, False, False, True, True, False, False, True, False, True, True, True, True, True], dtype=pl.Boolean)
        observed = accumulate_clusters(input)
        self.assertSeriesEqual(observed, expected)

    def test_accumulate_clusters_empty_input(self):
        input = []

        expected = pl.Series([], dtype=pl.Boolean)
        observed = accumulate_clusters(input)
        self.assertSeriesEqual(observed, expected)

    def test_find_recover_candidates(self):
        with pl.StringCache():
            sample_targets = (
                pl.DataFrame([
                        ["1",  [1,2,3]],
                        ["2",  [1,2,3]],
                        ["3",  [1,2,3]],
                        ["4",  [1,2,3]],
                        ["5",  [4,5,6]],
                        ["6",  [4,5,6]],
                        ["7",  [4,5,6]],
                        ["8",  [4,5,6]],
                        ["9",  [1,2,3]],
                        ["10", [1,2]],
                        ["11", [1]],
                        ["12", [4,5,6]],
                        ["13", [4,5]],
                        ["14", [4]],
                    ], orient="row", schema=SAMPLE_TARGETS_COLUMNS
                    )
                .with_columns(pl.col("recover_candidates").cast(pl.Categorical))
            )

            clusters = (
                pl.DataFrame([
                        [12341234, ["1","2","3","4"], 4, [1,2,3], 3, 4000],
                        [56785678, ["5","6","7","8"], 4, [4,5,6], 3, 4000],
                    ], orient="row", schema=CAT_CLUSTERS_COLUMNS
                    )
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
            )

            expected = (
                pl.DataFrame([
                        [12341234, ["1","2","3","4"], 4, [1,2,3], 3, 4000, ["1","10","2","3","4","9"]],
                        [56785678, ["5","6","7","8"], 4, [4,5,6], 3, 4000, ["12","13","5","6","7","8"]],
                    ], orient="row", schema=CAT_RECOVERY_COLUMNS
                    )
                .with_columns(
                    pl.col("samples").cast(pl.List(pl.Categorical)),
                    pl.col("recover_candidates").cast(pl.List(pl.Categorical)),
                    )
            )

            observed = (
                find_recover_candidates(
                    clusters,
                    sample_targets,
                    MAX_RECOVERY_SAMPLES=6,
                    CHUNK_SIZE=1,
                    )
                .with_columns(pl.col("recover_candidates").list.sort())
            )
            self.assertDataFrameEqual(expected, observed)


    def test_cluster_tie_break_samples_hash(self):
        # Equal total_targets and total_size: the choice must be deterministic (lowest samples_hash wins)
        elusive_edges = pl.DataFrame([
            ["match", 2, "a,b", "0,1"],
            ["match", 2, "a,c", "2,3"],
            ["match", 2, "a,d", "4,5"],
            ["match", 2, "a,e", "6,7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["a", 100],
            ["b", 100],
            ["c", 100],
            ["d", 100],
            ["e", 100],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        # samples_hash order (polars 1.36): a,c < a,d < a,b < a,e
        expected = pl.DataFrame([
            ["a,c", 2, 2, 200, "a,c", "coassembly_0"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        for _ in range(20):
            observed = pipeline(elusive_edges, read_size)
            self.assertDataFrameEqual(expected, observed)

    def test_find_recover_candidates_tie_break(self):
        # Candidates tied on shared target count are chosen by sample name
        with pl.StringCache():
            sample_targets = (
                pl.DataFrame([
                        [s, [1,2]] for s in ["f", "e", "d", "c", "b", "a"]
                    ], orient="row", schema=SAMPLE_TARGETS_COLUMNS
                    )
                .with_columns(pl.col("recover_candidates").cast(pl.Categorical))
            )

            clusters = (
                pl.DataFrame([
                        [12341234, ["a","b"], 2, [1,2], 2, 200],
                    ], orient="row", schema=CAT_CLUSTERS_COLUMNS
                    )
                .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
            )

            for _ in range(20):
                observed = (
                    find_recover_candidates(
                        clusters,
                        sample_targets,
                        MAX_RECOVERY_SAMPLES=4,
                        )
                    .select(pl.col("recover_candidates").cast(pl.List(pl.Utf8)).list.sort())
                    .to_series()
                    .to_list()
                )
                self.assertEqual([["a", "b", "c", "d"]], observed)

    def overlapping_edges(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "0,1,2,3,4,5"],
            ["match", 2, "3,4", "0,1,2,3,4"],
            ["match", 2, "5,6", "10,11,12"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            [str(i), 1000] for i in range(1, 7)
        ], orient="row", schema=READ_SIZE_COLUMNS)
        return elusive_edges, read_size

    def test_cluster_overlapping_targets_default(self):
        elusive_edges, read_size = self.overlapping_edges()
        expected = pl.DataFrame([
            ["1,2", 2, 6, 2000, "1,2,3,4", "coassembly_0"],
            ["3,4", 2, 5, 2000, "1,2,3,4", "coassembly_1"],
            ["5,6", 2, 3, 2000, "5,6", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_marginal_targets(self):
        # 3,4 only targets lineages already targeted by 1,2, so drops below 5,6
        elusive_edges, read_size = self.overlapping_edges()
        expected = pl.DataFrame([
            ["1,2", 2, 6, 2000, "1,2,3,4", "coassembly_0"],
            ["5,6", 2, 3, 2000, "5,6", "coassembly_1"],
            ["3,4", 2, 0, 2000, "1,2,3,4", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, MARGINAL_TARGETS=True)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_targets_per_gbp(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "0,1,2,3,4,5"],
            ["match", 2, "3,4", "10,11"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 100],
            ["4", 100],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected_default = pl.DataFrame([
            ["1,2", 2, 6, 2000, "1,2", "coassembly_0"],
            ["3,4", 2, 2, 200, "3,4", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        self.assertDataFrameEqual(expected_default, pipeline(elusive_edges, read_size))

        expected = pl.DataFrame([
            ["3,4", 2, 2, 200, "3,4", "coassembly_0"],
            ["1,2", 2, 6, 2000, "1,2", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, TARGETS_PER_GBP=True)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_marginal_targets_per_gbp(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "0,1,2,3,4,5"],
            ["match", 2, "3,4", "0,1,2,3,20"],
            ["match", 2, "5,6", "30"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
            ["3", 100],
            ["4", 100],
            ["5", 1000],
            ["6", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        # 3,4: 5/200; then 1,2: 2 new targets (4,5) /2000; then 5,6: 1/2000 (larger samples_hash tie-break not needed)
        expected = pl.DataFrame([
            ["3,4", 2, 5, 200, "1,2,3,4", "coassembly_0"],
            ["1,2", 2, 2, 2000, "1,2,3,4", "coassembly_1"],
            ["5,6", 2, 1, 2000, "5,6", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, MARGINAL_TARGETS=True, TARGETS_PER_GBP=True)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_marginal_targets_weighted(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "0,1"],
            ["match", 2, "3,4", "0,2"],
            ["match", 2, "5,6", "3"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            [str(i), 1000] for i in range(1, 7)
        ], orient="row", schema=READ_SIZE_COLUMNS)
        weightings = pl.DataFrame([
            ["0", 5.0],
            ["1", 5.0],
            ["2", 1.0],
            ["3", 3.0],
        ], orient="row", schema=TARGET_WEIGHTING_COLUMNS)

        expected_default = pl.DataFrame([
            ["1,2", 2, 10, 2000, "1,2,3,4", "coassembly_0"],
            ["3,4", 2, 6, 2000, "1,2,3,4", "coassembly_1"],
            ["5,6", 2, 3, 2000, "5,6", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        self.assertDataFrameEqual(expected_default, pipeline(elusive_edges, read_size, weightings))

        expected = pl.DataFrame([
            ["1,2", 2, 10, 2000, "1,2,3,4", "coassembly_0"],
            ["5,6", 2, 3, 2000, "5,6", "coassembly_1"],
            ["3,4", 2, 1, 2000, "1,2,3,4", "coassembly_2"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, weightings, MARGINAL_TARGETS=True)
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_marginal_targets_sample_reuse(self):
        # 1,3 has more new targets than 3,4 but reuses sample 1, so is dropped
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "0,1,2,3"],
            ["match", 2, "1,3", "4,5,6"],
            ["match", 2, "3,4", "7"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            [str(i), 1000] for i in range(1, 5)
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([
            ["1,2", 2, 4, 2000, "1,2", "coassembly_0"],
            ["3,4", 2, 1, 2000, "3,4", "coassembly_1"],
        ], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = (
            pipeline(elusive_edges, read_size, MARGINAL_TARGETS=True, MAX_RECOVERY_SAMPLES=2)
        )
        self.assertDataFrameEqual(expected, observed)

    def test_cluster_marginal_targets_empty(self):
        elusive_edges = pl.DataFrame([
            ["match", 2, "1,2", "0"],
        ], orient="row", schema=ELUSIVE_EDGES_COLUMNS)
        read_size = pl.DataFrame([
            ["1", 1000],
            ["2", 1000],
        ], orient="row", schema=READ_SIZE_COLUMNS)

        expected = pl.DataFrame([], orient="row", schema=ELUSIVE_CLUSTERS_COLUMNS)
        observed = pipeline(elusive_edges, read_size, MARGINAL_TARGETS=True, MAX_COASSEMBLY_SIZE=1000)
        self.assertDataFrameEqual(expected, observed)

    def test_select_clusters_lazy_matches_naive_greedy(self):
        rng = random.Random(42)
        num_samples = 30
        rows = []
        for _ in range(300):
            samples = sorted(rng.sample(range(num_samples), rng.choice([2, 3])))
            targets = sorted(set(rng.choices(range(150), k=rng.randint(1, 15))))
            size = rng.choice([100, 200, 500, 1000, 5000])
            rows.append([[str(s) for s in samples], targets, size])
        weights = {t: rng.choice([0.5, 1.0, 2.0, 3.0]) for t in range(150)}

        for weightings_dict in [{}, weights]:
            for per_gbp in [False, True]:
                with pl.StringCache():
                    df = (
                        pl.DataFrame(rows, orient="row", schema={"samples": pl.List(pl.Utf8), "target_ids": pl.List(pl.UInt64), "total_size": pl.Int64})
                        .with_columns(pl.col("samples").cast(pl.List(pl.Categorical)))
                        .with_columns(
                            samples_hash = pl.col("samples").list.sort().hash(),
                            length = pl.col("samples").list.len(),
                            total_targets = pl.lit(0.0),
                            )
                        .unique("samples_hash", keep="first", maintain_order=True)
                    )
                    observed = select_clusters(df, weightings_dict, marginal_targets=True, targets_per_gbp=per_gbp)
                    observed_samples = observed.get_column("samples").cast(pl.List(pl.Utf8)).to_list()
                    observed_gains = observed.get_column("total_targets").to_list()

                    # Naive greedy: recompute every candidate's marginal score at every step
                    candidates = list(df.select("samples", "target_ids", "total_size", "samples_hash").cast({"samples": pl.List(pl.Utf8)}).iter_rows())
                    covered = set()
                    used = {}
                    expected_samples = []
                    expected_gains = []
                    while candidates:
                        def key(c):
                            gain = sum(weightings_dict.get(t, 0) if weightings_dict else 1 for t in c[1] if t not in covered)
                            cost = max(c[2], 1) / 10**9 if per_gbp else 1.0
                            return (-gain / cost, c[2], c[3]), gain
                        best = min(candidates, key=lambda c: key(c)[0])
                        candidates.remove(best)
                        used_size = used.setdefault(len(best[0]), set())
                        if any(s in used_size for s in best[0]):
                            continue
                        used_size.update(best[0])
                        expected_gains.append(key(best)[1])
                        covered.update(best[1])
                        expected_samples.append(best[0])

                    self.assertEqual(expected_samples, observed_samples)
                    for e, o in zip(expected_gains, observed_gains):
                        self.assertAlmostEqual(e, o)


if __name__ == '__main__':
    unittest.main()
