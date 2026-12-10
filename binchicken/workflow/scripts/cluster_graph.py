#!/usr/bin/env python3
########################
### cluster_graph.py ###
########################
# Author: Samuel Aroney

import polars as pl
import numpy as np
import heapq
import itertools
import os
import logging
import argparse

OUTPUT_COLUMNS={
    "samples": str,
    "length": int,
    "total_targets": float,
    "total_size": int,
    "recover_samples": str,
    "coassembly": str,
    }

TARGET_WEIGHTING_COLUMNS = {
    "target": str,
    "weight": float,
}

# Example shell directive for Snakemake:
# shell:
# """
# python3 binchicken/workflow/scripts/cluster_graph.py \
#   --elusive-edges {input.elusive_edges} \
#   --read-size {input.read_size} \
#   --targets-weighted {input.targets_weighted} \
#   --elusive-clusters {output.elusive_clusters} \
#   --max-coassembly-size {params.max_coassembly_size} \
#   --max-coassembly-samples {params.max_coassembly_samples} \
#   --num-coassembly-samples {params.num_coassembly_samples} \
#   --max-recovery-samples {params.max_recovery_samples} \
#   --max-samples-combinations {params.max_samples_combinations} \
#   --coassembly-samples {input.coassembly_samples} \
#   --exclude-coassemblies {input.exclude_coassemblies} \
#   --single-assembly {params.single_assembly} \
#   --anchor-samples {input.anchor_samples} \
#   --marginal-targets {params.marginal_targets} \
#   --targets-per-gbp {params.targets_per_gbp} \
#   --threads {threads} \
#   --log {log}
# """

def join_list_subsets(df1, df2):
    """
    Join two DataFrames/LazyFrames by strict subset of list column
    """
    df2 = (
        df2.select(
            right_samples = pl.col("samples"),
            extra_targets = pl.col("target_ids"),
            length = pl.col("cluster_size").cast(pl.UInt32),
            )
    )

    output = (
        df1
        .select("samples", "samples_hash", "length")
        .join(df2, on="length")
        .filter(pl.col("right_samples").is_not_null())
        .filter(pl.col("samples").list.set_intersection("right_samples").list.len() >= pl.col("length"))
        .group_by("samples_hash")
        .agg(pl.col("extra_targets").flatten())
        .select(
            pl.col("samples_hash"),
            pl.col("extra_targets").list.unique().fill_null([]),
            )
    )

    return (
        df1
        .join(output, on="samples_hash", how="left", coalesce=True)
        .with_columns(pl.col("extra_targets").fill_null([]))
        )

def accumulate_clusters(x):
    clustered_samples = {}
    choices = []
    for cluster in x:
        cluster_size = len(cluster)
        if cluster_size not in clustered_samples:
            clustered_samples[cluster_size] = set()
        if all([s not in clustered_samples[cluster_size] for s in cluster]):
            choices.append(True)
            clustered_samples[cluster_size].update(cluster)
        else:
            choices.append(False)

    return pl.Series(choices, dtype=pl.Boolean)

def flatten_list_column(series):
    """
    Flatten a list column into (offsets, values) numpy arrays, where row i's values are values[offsets[i]:offsets[i+1]]
    """
    lengths = series.list.len().fill_null(0).to_numpy()
    offsets = np.zeros(len(lengths) + 1, dtype=np.int64)
    np.cumsum(lengths, out=offsets[1:])
    values = series.explode().drop_nulls().to_numpy()
    return offsets, values

def select_clusters(df, weightings_dict, marginal_targets=False, targets_per_gbp=False):
    """
    Greedily choose clusters, using each sample at most once per cluster size.

    Default: rank by total_targets (then smallest total_size, then samples_hash).
    targets_per_gbp: rank by total_targets per Gbp of reads instead.
    marginal_targets: lazy-greedy weighted max coverage. Each cluster is scored only by the targets not already
        covered by a higher-ranked cluster, and total_targets is replaced by that marginal score.

    Adds a "rank" column giving selection order.
    """
    if not marginal_targets:
        if targets_per_gbp:
            df = df.with_columns(score = pl.col("total_targets") / pl.col("total_size").fill_null(0).clip(lower_bound=1))
        else:
            df = df.with_columns(score = pl.col("total_targets"))

        return (
            df
            # samples_hash breaks ties so greedy cluster selection is deterministic
            .sort("score", "total_size", "samples_hash", descending=[True, False, False])
            .with_columns(
                unique_samples =
                    pl.col("samples")
                    .map_batches(accumulate_clusters, return_dtype=pl.Boolean),
                )
            .filter(pl.col("unique_samples"))
            .drop("unique_samples", "score")
            .with_row_index("rank")
        )

    if df.height == 0:
        return df.with_row_index("rank")

    logging.info(f"Selecting clusters by marginal targets from {df.height} candidates")
    target_offsets, target_values = flatten_list_column(df.get_column("target_ids"))
    unique_targets, dense_targets = np.unique(target_values, return_inverse=True)
    if weightings_dict:
        weights = np.array([weightings_dict.get(t, 0) for t in unique_targets.tolist()], dtype=np.float64)
    else:
        weights = np.ones(len(unique_targets), dtype=np.float64)

    sample_offsets, sample_values = flatten_list_column(df.get_column("samples").list.eval(pl.element().to_physical()))
    sample_values = sample_values.tolist()
    sample_offsets = sample_offsets.tolist()
    target_offsets = target_offsets.tolist()

    sizes = df.get_column("total_size").fill_null(0).to_list()
    hashes = df.get_column("samples_hash").to_list()
    if targets_per_gbp:
        costs = [max(s, 1) / 10**9 for s in sizes]
    else:
        costs = [1.0] * len(sizes)

    row_ids = np.repeat(np.arange(df.height), np.diff(target_offsets))
    initial_gains = np.bincount(row_ids, weights=weights[dense_targets], minlength=df.height)
    heap = [(-g / c, s, h, i) for i, (g, c, s, h) in enumerate(zip(initial_gains.tolist(), costs, sizes, hashes))]
    heapq.heapify(heap)

    covered = np.zeros(len(unique_targets), dtype=bool)
    clustered_samples = {}
    chosen = []
    chosen_gains = []
    while heap:
        _, size, samples_hash, i = heapq.heappop(heap)
        segment = dense_targets[target_offsets[i]:target_offsets[i + 1]]
        new_targets = segment[~covered[segment]]
        gain = float(weights[new_targets].sum())
        key = (-gain / costs[i], size, samples_hash, i)

        # Scores only decrease as targets are covered (submodular), so the stored key is an upper bound.
        # If the updated key still beats the best remaining stored key, this cluster is the true best.
        if heap and key > heap[0]:
            heapq.heappush(heap, key)
            continue

        samples = sample_values[sample_offsets[i]:sample_offsets[i + 1]]
        used = clustered_samples.setdefault(len(samples), set())
        if any(s in used for s in samples):
            continue

        used.update(samples)
        covered[new_targets] = True
        chosen.append(i)
        chosen_gains.append(gain)

    logging.info(f"Selected {len(chosen)} clusters covering {int(covered.sum())} of {len(unique_targets)} targets")

    return (
        df.select(pl.all().gather(pl.Series(chosen, dtype=pl.UInt32)))
        .with_columns(total_targets = pl.Series(chosen_gains, dtype=pl.Float64))
        .with_row_index("rank")
    )

def find_recover_candidates(df, samples_df, MAX_RECOVERY_SAMPLES=20, CHUNK_SIZE=10000):
    if df.height == 0:
        return df.with_columns(recover_candidates = pl.lit([]).cast(pl.List(pl.Categorical)))

    samples_df = samples_df.explode("target_ids")

    # Split joining into chunks to avoid Polars row limit
    def process_chunk(df):
        candidates = (
            df
            .select("samples_hash", "target_ids")
            .explode("target_ids")
            .join(samples_df, on="target_ids", how="left", coalesce=True)
            .group_by("samples_hash", "recover_candidates")
            .agg(pl.len().alias("count"))
            .group_by("samples_hash")
            # Most shared targets first; ties broken by sample name so the choice is deterministic
            .agg(
                pl.col("recover_candidates")
                    .sort_by(["count", pl.col("recover_candidates").cast(pl.Utf8)], descending=[True, False])
                    .head(MAX_RECOVERY_SAMPLES)
                )
        )

        return(candidates)

    num_chunks = (df.height + CHUNK_SIZE - 1) // CHUNK_SIZE # Ceiling division to include all rows
    processed_chunks = []
    for i in range(num_chunks):
        start_row = i * CHUNK_SIZE
        chunk = df.slice(start_row, CHUNK_SIZE)
        processed_chunks.append(process_chunk(chunk))

    output = pl.concat(processed_chunks)

    return df.join(output, on="samples_hash", how="left", coalesce=True)

def pipeline(
        elusive_edges,
        read_size,
        weightings=None,
        anchor_samples=set(),
        MAX_COASSEMBLY_SIZE=None,
        MAX_COASSEMBLY_SAMPLES=2,
        MIN_COASSEMBLY_SAMPLES=2,
        MAX_RECOVERY_SAMPLES=20,
        MIN_CLUSTER_TARGETS=1,
        MAX_SAMPLES_COMBINATIONS=100,
        COASSEMBLY_SAMPLES=[],
        EXCLUDE_COASSEMBLIES=[],
        single_assembly=False,
        MARGINAL_TARGETS=False,
        TARGETS_PER_GBP=False):

    logging.info(f"Polars using {str(pl.thread_pool_size())} threads")

    if len(elusive_edges) == 0:
        logging.warning("No elusive edges found")
        return pl.DataFrame(orient="row", schema=OUTPUT_COLUMNS)

    is_pooled = any(elusive_edges["style"] == "pool")

    with pl.StringCache():
        if MAX_COASSEMBLY_SAMPLES == 1:
            elusive_edges = (
                elusive_edges
                .with_columns(
                    pl.col("samples")
                        .str.split(",")
                        .cast(pl.List(pl.Categorical)),
                    pl.col("target_ids")
                        .str.split(",")
                        .cast(pl.List(pl.UInt64)),
                    )
                .with_columns(
                    source_sample = pl.col("samples").list.first(),
                    dest_sample = pl.col("samples").list.get(1, null_on_oob=True),
                    samples_hash = pl.col("samples").list.sort().hash(),
                    length = pl.col("samples").list.len()
                    )
            )

            directional_rows = elusive_edges.filter(pl.col("style") == "directional").height
            singleton_rows = elusive_edges.filter(pl.col("style") == "singleton").height
            if directional_rows == 0 and singleton_rows == 0:
                raise ValueError("Directional or singleton edges required for single-sample clusters. Please rerun with a clean output folder.")
        else:
            elusive_edges = (
                elusive_edges
                .with_columns(
                    pl.col("samples")
                        .str.split(",")
                        .cast(pl.List(pl.Categorical)),
                    pl.col("target_ids")
                        .str.split(",")
                        .cast(pl.List(pl.UInt64)),
                    )
                .with_columns(
                    samples_hash = pl.col("samples").list.sort().hash(),
                    length = pl.col("samples").list.len()
                    )
            )

        if weightings is not None:
            if weightings.height == 0:
                logging.error("No target weightings found")
                return pl.DataFrame(schema=OUTPUT_COLUMNS)

            weightings = (
                weightings
                .select(target_ids = pl.col("target").cast(pl.UInt64), weight = "weight")
            )
            weightings_dict = dict(weightings.iter_rows())
        else:
            weightings_dict = {}

        if COASSEMBLY_SAMPLES and MAX_COASSEMBLY_SAMPLES == 1:
            coassembly_edges = (
                elusive_edges
                .filter(pl.col("source_sample").is_in(COASSEMBLY_SAMPLES))
            )
        elif COASSEMBLY_SAMPLES:
            coassembly_edges = (
                elusive_edges
                .with_columns(
                    pl.col("samples").list.eval(pl.element().filter(pl.element().is_in(COASSEMBLY_SAMPLES)))
                    )
                .with_columns(length = pl.col("samples").list.len())
                .filter(pl.col("samples").list.len() >= pl.col("cluster_size"))
            )
        else:
            coassembly_edges = elusive_edges

        read_size = (
            read_size
            .select(
                "read_size",
                samples = pl.col("sample").cast(pl.Categorical),
                )
        )

        if EXCLUDE_COASSEMBLIES:
            excluded_coassemblies = (
                pl.DataFrame({"samples": EXCLUDE_COASSEMBLIES})
                .with_columns(
                    samples_hash = pl.col("samples")
                        .str.split(",")
                        .cast(pl.List(pl.Categorical))
                        .list.sort().hash()
                    )
            )
        else:
            excluded_coassemblies = pl.DataFrame(schema={"samples_hash": pl.UInt64})

        if MAX_COASSEMBLY_SAMPLES == 1:
            logging.info("Skipping clustering, using single-sample clusters")
            clusters = [
                elusive_edges
                .filter((not COASSEMBLY_SAMPLES) | pl.col("source_sample").is_in(COASSEMBLY_SAMPLES))
                .group_by("source_sample")
                .agg(pl.col("target_ids").flatten())
                .with_columns(
                    samples = pl.concat_list(pl.col("source_sample")),
                    target_ids = pl.col("target_ids").list.sort().list.unique(),
                    samples_hash = pl.concat_list(pl.col("source_sample")).list.sort().hash(),
                )
            ]
        else:
            logging.info("Forming candidate sample clusters")
            clusters = [
                coassembly_edges
                .filter(pl.col("style") == "match")
                .filter(pl.col("cluster_size") >= MIN_COASSEMBLY_SAMPLES)
                .filter(pl.col("target_ids").list.len() >= MIN_CLUSTER_TARGETS)
                .select("samples", "target_ids", samples_hash = pl.col("samples").list.sort().hash())
            ]

            if is_pooled:
                clusters.append(
                    coassembly_edges
                    .filter(pl.col("style") == "pool")
                    .filter(pl.col("cluster_size") >= MIN_COASSEMBLY_SAMPLES)
                    # Prevent combinatorial explosion (also, large clusters are less useful for distinguishing between clusters)
                    .filter(pl.col("samples").list.len() <= MAX_SAMPLES_COMBINATIONS)
                    .with_columns(
                        samples_combinations = pl.struct(["length", "cluster_size"]).map_elements(
                            lambda x: [i for i in itertools.combinations(range(x["length"]), x["cluster_size"])],
                            return_dtype=pl.List(pl.List(pl.Int64)),
                            )
                        )
                    .explode("samples_combinations")
                    .with_columns(pl.col("samples").list.gather(pl.col("samples_combinations")))
                    .with_columns(samples_hash = pl.col("samples").list.sort().hash())
                    .select("samples_hash", "samples", "target_ids", "cluster_size")
                    .group_by("samples_hash")
                    .agg(
                        pl.first("samples"),
                        pl.col("target_ids").flatten(),
                        pl.first("cluster_size"),
                        )
                    .filter(pl.col("target_ids").list.len() >= MIN_CLUSTER_TARGETS)
                    .select("samples", "target_ids", "samples_hash")
                )

        if MAX_COASSEMBLY_SAMPLES == 1:
            sample_targets = (
                elusive_edges
                .select("target_ids", recover_candidates = pl.col("dest_sample"))
                .filter(pl.col("recover_candidates").is_not_null())
                .explode("target_ids")
                .unique()
                .group_by("recover_candidates")
                .agg("target_ids")
            )
        else:
            sample_targets = (
                elusive_edges
                .select("target_ids", recover_candidates = pl.col("samples"))
                .explode("recover_candidates")
                .explode("target_ids")
                .unique()
                .group_by("recover_candidates")
                .agg("target_ids")
            )

        def filter_max_coassembly_size(df, MAX_COASSEMBLY_SIZE):
            if MAX_COASSEMBLY_SIZE is None:
                return df
            else:
                return df.filter(pl.col("total_size") <= MAX_COASSEMBLY_SIZE)

        logging.info("Filtering clusters (each sample restricted to only once per cluster size)")
        clusters = (
            pl.concat(clusters)
            .join(excluded_coassemblies, on="samples_hash", how="anti")
            .filter((not anchor_samples) | (pl.col("samples").list.eval(pl.element().is_in(anchor_samples)).list.any()))
            .with_columns(length = pl.col("samples").list.len())
            .explode("samples")
            .join(read_size, on="samples", how="left", coalesce=True)
            .group_by("samples_hash")
            .agg(
                pl.col("samples"),
                pl.first("length"),
                pl.first("target_ids"),
                total_size = pl.sum("read_size"),
                )
            .pipe(
                filter_max_coassembly_size,
                MAX_COASSEMBLY_SIZE=MAX_COASSEMBLY_SIZE,
                )
            .with_columns(weighting = pl.lit(weightings is not None))
            .with_columns(
                total_targets = pl.when(pl.col("weighting"))
                .then(pl.col("target_ids").list.eval(pl.element().replace_strict(weightings_dict, default=0)).list.sum())
                .otherwise(pl.col("target_ids").list.len()),
            )
            .pipe(
                select_clusters,
                weightings_dict=weightings_dict,
                marginal_targets=MARGINAL_TARGETS,
                targets_per_gbp=TARGETS_PER_GBP,
                )
            .pipe(
                join_list_subsets,
                df2=coassembly_edges
                    .filter(pl.col("style") == "pool")
                    .filter(pl.col("samples").list.len() > MAX_SAMPLES_COMBINATIONS),
                )
            .with_columns(pl.concat_list("target_ids", "extra_targets").list.unique())
            .pipe(
                find_recover_candidates,
                sample_targets,
                MAX_RECOVERY_SAMPLES=MAX_RECOVERY_SAMPLES,
                )
            .with_columns(
                pl.col("samples").cast(pl.List(pl.Utf8)).list.sort().list.join(","),
                recover_samples = pl.concat_list(pl.col("samples"), "recover_candidates")
                .list.unique(maintain_order=True)
                .list.head(MAX_RECOVERY_SAMPLES)
                .cast(pl.List(pl.Utf8))
                .list.sort()
                .list.join(","),
                # Marginal total_targets excludes targets covered by higher-ranked clusters, so keep it as is
                total_targets = pl.when(pl.col("weighting") | pl.lit(MARGINAL_TARGETS))
                    .then(pl.col("total_targets"))
                    .otherwise(pl.col("target_ids").list.len()),
                )
            .pipe(
                lambda df: df.sort("rank") if (MARGINAL_TARGETS or TARGETS_PER_GBP)
                else df.sort("total_targets", "total_size", "samples", descending=[True, False, True])
                )
            .with_row_index("coassembly")
            .select(
                "samples", "length", "total_targets", "total_size", "recover_samples",
                coassembly = pl.when(single_assembly)
                    .then(pl.col("samples"))
                    .otherwise(pl.lit("coassembly_") + pl.col("coassembly").cast(pl.Utf8))
                )
        )

    logging.info("Done")

    return clusters

def main():
    parser = argparse.ArgumentParser(description="Cluster graph pipeline script.")
    parser.add_argument("--elusive-edges", required=True, help="Path to elusive edges input file")
    parser.add_argument("--read-size", required=True, help="Path to read size input file")
    parser.add_argument("--targets-weighted", nargs='?', const=None, default=None, help="Path to targets weighted input file (optional)")
    parser.add_argument("--elusive-clusters", required=True, help="Path to output elusive clusters file")
    parser.add_argument("--max-coassembly-size", type=float, nargs='?', const=None, default=None, help="Max coassembly size in GB (optional)")
    parser.add_argument("--max-coassembly-samples", type=int, default=2, help="Max coassembly samples")
    parser.add_argument("--num-coassembly-samples", type=int, default=2, help="Num coassembly samples (min)")
    parser.add_argument("--max-recovery-samples", type=int, default=20, help="Max recovery samples")
    parser.add_argument("--max-samples-combinations", type=int, default=100, help="Max samples combinations for pooled clusters")
    parser.add_argument("--coassembly-samples", nargs='?', default=None, help="List file of coassembly samples")
    parser.add_argument("--exclude-coassemblies", nargs='?', default=None, help="List file of excluded coassemblies")
    parser.add_argument("--single-assembly", type=lambda x: x.lower() == 'true', nargs='?', const=True, default=False, help="Single assembly mode (True/False)")
    parser.add_argument("--anchor-samples", nargs='?', default=None, help="List file of anchor samples")
    parser.add_argument("--marginal-targets", type=lambda x: x.lower() == 'true', nargs='?', const=True, default=False, help="Rank clusters by targets not covered by higher-ranked clusters (True/False)")
    parser.add_argument("--targets-per-gbp", type=lambda x: x.lower() == 'true', nargs='?', const=True, default=False, help="Rank clusters by targets per Gbp of reads (True/False)")
    parser.add_argument("--threads", type=int, default=1, help="Number of threads for Polars")
    parser.add_argument("--log", default=None, help="Log file path")
    args = parser.parse_args()

    os.environ["POLARS_MAX_THREADS"] = str(args.threads)
    import polars as pl

    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
        logging.basicConfig(
            filename=args.log,
            level=logging.INFO,
            format='%(asctime)s %(levelname)s: %(message)s',
            datefmt='%Y/%m/%d %I:%M:%S %p'
        )
    else:
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s %(levelname)s: %(message)s',
            datefmt='%Y/%m/%d %I:%M:%S %p'
        )

    MAX_COASSEMBLY_SIZE = args.max_coassembly_size * 10**9 if args.max_coassembly_size else None
    MAX_COASSEMBLY_SAMPLES = args.max_coassembly_samples
    MIN_COASSEMBLY_SAMPLES = args.num_coassembly_samples
    MAX_RECOVERY_SAMPLES = args.max_recovery_samples
    MAX_SAMPLES_COMBINATIONS = args.max_samples_combinations
    COASSEMBLY_SAMPLES = pl.read_csv(args.coassembly_samples, has_header=False, new_columns=["sample"], schema_overrides={"sample": str}).get_column("sample").to_list() if args.coassembly_samples else []
    EXCLUDE_COASSEMBLIES = pl.read_csv(args.exclude_coassemblies, separator="\t", has_header=False, new_columns=["coassembly"], schema_overrides={"coassembly": str}).get_column("coassembly").to_list() if args.exclude_coassemblies else []
    single_assembly = args.single_assembly
    anchor_samples = set(pl.read_csv(args.anchor_samples, has_header=False, new_columns=["sample"], schema_overrides={"sample": str}).get_column("sample").to_list()) if args.anchor_samples else set()

    elusive_edges = pl.read_csv(args.elusive_edges, separator="\t", schema_overrides={"target_ids": str})
    try:
        read_size = pl.read_csv(args.read_size, has_header=False, new_columns=["sample", "read_size"], schema_overrides={"sample": str})
    except pl.exceptions.NoDataError:
        read_size = pl.DataFrame(schema={"sample": str, "read_size": int})

    if args.targets_weighted:
        weightings = pl.read_csv(args.targets_weighted, separator="\t", schema_overrides=TARGET_WEIGHTING_COLUMNS)
    else:
        weightings = None

    if elusive_edges.height > 10**4:
        min_cluster_targets = 10
    else:
        min_cluster_targets = 1

    clusters = pipeline(
        elusive_edges,
        read_size,
        weightings,
        anchor_samples=anchor_samples,
        MAX_COASSEMBLY_SIZE=MAX_COASSEMBLY_SIZE,
        MAX_COASSEMBLY_SAMPLES=MAX_COASSEMBLY_SAMPLES,
        MIN_COASSEMBLY_SAMPLES=MIN_COASSEMBLY_SAMPLES,
        MAX_RECOVERY_SAMPLES=MAX_RECOVERY_SAMPLES,
        COASSEMBLY_SAMPLES=COASSEMBLY_SAMPLES,
        EXCLUDE_COASSEMBLIES=EXCLUDE_COASSEMBLIES,
        MIN_CLUSTER_TARGETS=min_cluster_targets,
        MAX_SAMPLES_COMBINATIONS=MAX_SAMPLES_COMBINATIONS,
        single_assembly=single_assembly,
        MARGINAL_TARGETS=args.marginal_targets,
        TARGETS_PER_GBP=args.targets_per_gbp,
    )
    clusters.write_csv(args.elusive_clusters, separator="\t")

if __name__ == "__main__":
    main()
