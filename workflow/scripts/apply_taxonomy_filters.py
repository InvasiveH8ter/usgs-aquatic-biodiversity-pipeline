
#!/usr/bin/env python3
"""
apply_taxonomy_filters.py

Generate taxonomy assignment artifacts for DADA2 ASVs using
BLAST subject descriptions.

This script is an artifact-generation utility. It is called by
Snakemake rules in taxonomy_artifacts.smk.

Supported experimental branches
--------------------------------

1. Filtered factorial experiments:
   - DADA2 configuration
   - Phase 1 filtering configuration
   - Taxonomy threshold configuration

2. Unfiltered baseline:
   - Baseline DADA2 sequences
   - Baseline BLAST retrieval
   - Baseline taxonomy thresholds

3. Unfiltered retrieval-depth experiments:
   - Baseline DADA2 sequences
   - Alternative BLAST retrieval depths
   - Baseline taxonomy thresholds

Inputs
------
BLAST tabular output (outfmt 6, 16 columns)
Representative ASV FASTA

Outputs
-------
taxonomy_assignments.tsv
taxonomy_hit_details.tsv
taxonomy_summary.tsv
taxonomy_rank_summary.tsv
taxonomy_unassigned.tsv

Taxonomic assignment
--------------------
1. Filter BLAST hits by identity, query coverage, and E-value.
2. Extract genus and species from GenBank subject descriptions.
3. Identify top-scoring hits using bitscore and identity tolerances.
4. Calculate the lowest common ancestor across tied hits.
5. Retain all ASVs, including those without qualifying hits.

Only genus and species are extracted from subject descriptions.
Higher taxonomic ranks remain unassigned unless supported by
an authoritative taxonomy source.

Tie selection
-------------
Hits must first fall within the bitscore tolerance of the
highest bitscore. Identity tolerance is then evaluated against
the highest identity among those bitscore-eligible hits.

The script does not modify the BLAST results or representative
sequences.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# CONSTANTS
# ============================================================

BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "qcovs",
    "stitle",
]

NUMERIC_BLAST_COLUMNS = [
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "qcovs",
]

TAXONOMIC_RANKS = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

ASSIGNMENT_COLUMNS = [
    "ASV",
    "assignment_status",
    "qualifying_hit_count",
    "tied_hit_count",
    "best_bitscore",
    "best_identity",
    "best_query_coverage",
    "best_evalue",
    "taxonomy",
] + [
    f"tax_{rank}"
    for rank in TAXONOMIC_RANKS
]

HIT_DETAIL_COLUMNS = [
    "ASV",
    "subject_id",
    "subject_title",
    "percent_identity",
    "query_coverage",
    "alignment_length",
    "evalue",
    "bitscore",
    "is_tied_top_hit",
    "taxonomy",
] + [
    f"hit_{rank}"
    for rank in TAXONOMIC_RANKS
]


# ============================================================
# INPUT: FASTA
# ============================================================

def read_fasta(path):
    """Read FASTA identifiers and sequences."""

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(path)

    sequences = {}
    current_id = None
    sequence_parts = []

    with path.open("r", encoding="utf-8") as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if current_id is not None:

                    if current_id in sequences:
                        raise ValueError(
                            f"Duplicate FASTA identifier: {current_id}"
                        )

                    sequences[current_id] = "".join(
                        sequence_parts
                    )

                current_id = line[1:].split()[0]

                if not current_id:
                    raise ValueError(
                        "FASTA contains an empty sequence identifier."
                    )

                sequence_parts = []

            else:

                if current_id is None:
                    raise ValueError(
                        "FASTA sequence encountered before header."
                    )

                sequence_parts.append(line)

    if current_id is not None:

        if current_id in sequences:
            raise ValueError(
                f"Duplicate FASTA identifier: {current_id}"
            )

        sequences[current_id] = "".join(
            sequence_parts
        )

    if not sequences:
        raise ValueError("No sequences found in FASTA.")

    empty_sequences = [
        sequence_id
        for sequence_id, sequence in sequences.items()
        if not sequence
    ]

    if empty_sequences:
        raise ValueError(
            "FASTA contains empty sequences: "
            + ", ".join(empty_sequences[:10])
        )

    return sequences


# ============================================================
# INPUT: BLAST
# ============================================================

def read_blast(path):
    """Read and validate headerless BLAST tabular output."""

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(path)

    if path.stat().st_size == 0:
        return pd.DataFrame(columns=BLAST_COLUMNS)

    blast = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=BLAST_COLUMNS,
        dtype={
            "qseqid": str,
            "sseqid": str,
            "stitle": str,
        },
        on_bad_lines="error",
    )

    for column in ["qseqid", "sseqid"]:

        if blast[column].isna().any():
            raise ValueError(
                f"BLAST output contains missing {column} values."
            )

        blast[column] = blast[column].str.strip()

        if blast[column].eq("").any():
            raise ValueError(
                f"BLAST output contains empty {column} values."
            )

    blast["stitle"] = blast["stitle"].fillna("").str.strip()

    for column in NUMERIC_BLAST_COLUMNS:

        blast[column] = pd.to_numeric(
            blast[column],
            errors="coerce",
        )

    if blast[NUMERIC_BLAST_COLUMNS].isna().any().any():
        raise ValueError(
            "BLAST output contains missing or non-numeric "
            "values in required columns."
        )

    if not np.isfinite(
        blast[NUMERIC_BLAST_COLUMNS].to_numpy(dtype=float)
    ).all():
        raise ValueError(
            "BLAST output contains non-finite numeric values."
        )

    if (
        (blast["pident"] < 0)
        | (blast["pident"] > 100)
    ).any():
        raise ValueError(
            "BLAST percent identity must be between 0 and 100."
        )

    if (
        (blast["qcovs"] < 0)
        | (blast["qcovs"] > 100)
    ).any():
        raise ValueError(
            "BLAST query coverage must be between 0 and 100."
        )

    if (
        (blast["evalue"] < 0)
        | (blast["bitscore"] < 0)
        | (blast["length"] < 0)
        | (blast["qlen"] <= 0)
        | (blast["slen"] <= 0)
    ).any():
        raise ValueError(
            "BLAST output contains invalid negative or zero "
            "alignment statistics."
        )

    return blast


def validate_query_universe(blast, fasta_ids):
    """
    Validate the relationship between BLAST query IDs and FASTA IDs.

    BLAST may legitimately contain no rows for some FASTA ASVs.
    Those ASVs are retained as no-qualifying-hit assignments.

    BLAST queries absent from the FASTA are not permitted.
    """

    fasta_ids = set(fasta_ids)

    if blast.empty:
        return {
            "fasta_asvs": len(fasta_ids),
            "blast_query_asvs": 0,
            "fasta_asvs_without_blast_rows": len(fasta_ids),
        }

    blast_ids = set(blast["qseqid"])

    unknown_asvs = blast_ids - fasta_ids

    if unknown_asvs:
        raise ValueError(
            "BLAST contains query IDs absent from FASTA: "
            + ", ".join(sorted(unknown_asvs)[:10])
        )

    missing_blast_ids = fasta_ids - blast_ids

    return {
        "fasta_asvs": len(fasta_ids),
        "blast_query_asvs": len(blast_ids),
        "fasta_asvs_without_blast_rows": len(missing_blast_ids),
    }


# ============================================================
# TAXONOMY PARSING
# ============================================================

def empty_taxonomy():
    return {
        rank: ""
        for rank in TAXONOMIC_RANKS
    }


def normalize_taxon(value):
    """Normalize missing or uninformative taxonomic labels."""

    if value is None or pd.isna(value):
        return ""

    value = str(value).strip()

    if value.lower() in {
        "",
        "na",
        "nan",
        "none",
        "unclassified",
        "unknown",
        "uncultured",
        "unassigned",
        "unidentified",
        "environmental sample",
    }:
        return ""

    return value


def extract_organism_name(subject_title):
    """
    Extract a binomial organism name from a GenBank subject title.

    The first two alphabetic organism-name tokens are used.
    Titles without a recognizable binomial return no assignment.
    """

    if not isinstance(subject_title, str):
        return "", ""

    title = subject_title.strip()

    if not title:
        return "", ""

    match = re.match(
        r"^([A-Z][A-Za-z-]*)\s+([a-z][A-Za-z-]*)\b",
        title,
    )

    if not match:
        return "", ""

    genus = normalize_taxon(match.group(1))
    species_epithet = normalize_taxon(match.group(2))

    if not genus or not species_epithet:
        return "", ""

    if genus.lower() in {
        "uncultured",
        "unidentified",
        "unknown",
        "unclassified",
        "environmental",
    }:
        return "", ""

    if species_epithet.lower() in {
        "sp",
        "spp",
        "cf",
        "aff",
        "uncultured",
        "unidentified",
        "unknown",
        "unclassified",
    }:
        return genus, ""

    return genus, f"{genus} {species_epithet}"


def taxonomy_from_subject_title(subject_title):
    """Create a conservative genus/species taxonomy."""

    taxonomy = empty_taxonomy()

    genus, species = extract_organism_name(
        subject_title
    )

    taxonomy["genus"] = genus
    taxonomy["species"] = species

    return taxonomy


def format_taxonomy(taxonomy):
    """Return a semicolon-delimited lineage."""

    return ";".join(
        taxonomy[rank]
        for rank in TAXONOMIC_RANKS
        if taxonomy.get(rank)
    )


def calculate_lca(taxonomies):
    """
    Calculate the lowest common ancestor.

    Higher taxonomic ranks remain unassigned because they are
    not extracted from the current BLAST subject descriptions.
    """

    lca = empty_taxonomy()

    if not taxonomies:
        return lca

    genus_values = [
        normalize_taxon(taxonomy.get("genus", ""))
        for taxonomy in taxonomies
    ]

    if (
        genus_values
        and genus_values[0]
        and len(set(genus_values)) == 1
    ):

        lca["genus"] = genus_values[0]

        species_values = [
            normalize_taxon(taxonomy.get("species", ""))
            for taxonomy in taxonomies
        ]

        if (
            species_values
            and species_values[0]
            and len(set(species_values)) == 1
        ):

            lca["species"] = species_values[0]

    return lca


# ============================================================
# BLAST FILTERING
# ============================================================

def filter_hits(
    blast,
    min_identity,
    min_coverage,
    max_evalue,
):
    """Apply identity, query coverage, and E-value thresholds."""

    if blast.empty:
        return blast.copy()

    return blast.loc[
        (blast["pident"] >= min_identity)
        & (blast["qcovs"] >= min_coverage)
        & (blast["evalue"] <= max_evalue)
    ].copy()


# ============================================================
# TOP-HIT AND TIE SELECTION
# ============================================================

def select_top_hits(
    hits,
    bitscore_tolerance,
    identity_tolerance,
):
    """
    Identify tied top hits.

    First select hits within the bitscore tolerance of the
    highest bitscore.

    Then select hits within the identity tolerance of the
    highest identity among those bitscore-eligible hits.
    """

    if hits.empty:
        return hits.copy()

    best_bitscore = hits["bitscore"].max()

    bitscore_eligible = hits.loc[
        hits["bitscore"]
        >= best_bitscore - bitscore_tolerance
    ].copy()

    best_identity = bitscore_eligible["pident"].max()

    tied = bitscore_eligible.loc[
        bitscore_eligible["pident"]
        >= best_identity - identity_tolerance
    ].copy()

    return tied


# ============================================================
# TAXONOMY LOOKUP
# ============================================================

def get_hit_taxonomy(row):
    """Extract taxonomy directly from the BLAST subject title."""

    return taxonomy_from_subject_title(
        row.get("stitle", "")
    )


# ============================================================
# ASSIGNMENT
# ============================================================

def assign_all_taxa(
    asv_ids,
    passing_hits,
    bitscore_tolerance,
    identity_tolerance,
):
    """Assign taxonomy to every ASV and record all qualifying hits."""

    assignment_records = []
    hit_records = []

    if passing_hits.empty:
        hits_by_asv = {}
    else:
        hits_by_asv = {
            asv: group
            for asv, group in passing_hits.groupby(
                "qseqid",
                sort=False,
            )
        }

    for asv in asv_ids:

        hits = hits_by_asv.get(asv)

        if hits is None or hits.empty:

            assignment_records.append({
                "ASV": asv,
                "assignment_status": "no_qualifying_hits",
                "qualifying_hit_count": 0,
                "tied_hit_count": 0,
                "best_bitscore": np.nan,
                "best_identity": np.nan,
                "best_query_coverage": np.nan,
                "best_evalue": np.nan,
                "taxonomy": "",
                **{
                    f"tax_{rank}": ""
                    for rank in TAXONOMIC_RANKS
                },
            })

            continue

        hits = hits.copy()

        tied = select_top_hits(
            hits,
            bitscore_tolerance,
            identity_tolerance,
        )

        tied_indices = set(tied.index)

        for hit_index, hit in hits.iterrows():

            hit_taxonomy = get_hit_taxonomy(hit)

            hit_records.append({

                "ASV": asv,

                "subject_id": hit["sseqid"],

                "subject_title": hit["stitle"],

                "percent_identity": hit["pident"],

                "query_coverage": hit["qcovs"],

                "alignment_length": hit["length"],

                "evalue": hit["evalue"],

                "bitscore": hit["bitscore"],

                "is_tied_top_hit": hit_index in tied_indices,

                "taxonomy": format_taxonomy(
                    hit_taxonomy
                ),

                **{
                    f"hit_{rank}": hit_taxonomy[rank]
                    for rank in TAXONOMIC_RANKS
                },
            })

        tied_taxonomies = [
            get_hit_taxonomy(row)
            for _, row in tied.iterrows()
        ]

        lca = calculate_lca(
            tied_taxonomies
        )

        taxonomy_string = format_taxonomy(lca)

        if not taxonomy_string:

            assignment_status = (
                "qualifying_hits_no_taxonomy"
            )

        elif len(tied) > 1:

            assignment_status = (
                "tied_hits_lca"
            )

        else:

            assignment_status = (
                "single_hit"
            )

        best_hit = hits.sort_values(
            [
                "bitscore",
                "pident",
                "qcovs",
                "evalue",
                "sseqid",
            ],
            ascending=[
                False,
                False,
                False,
                True,
                True,
            ],
            kind="mergesort",
        ).iloc[0]

        assignment_records.append({

            "ASV": asv,

            "assignment_status": assignment_status,

            "qualifying_hit_count": len(hits),

            "tied_hit_count": len(tied),

            "best_bitscore": best_hit["bitscore"],

            "best_identity": best_hit["pident"],

            "best_query_coverage": best_hit["qcovs"],

            "best_evalue": best_hit["evalue"],

            "taxonomy": taxonomy_string,

            **{
                f"tax_{rank}": lca[rank]
                for rank in TAXONOMIC_RANKS
            },
        })

    assignments = pd.DataFrame(
        assignment_records,
        columns=ASSIGNMENT_COLUMNS,
    )

    hit_details = pd.DataFrame(
        hit_records,
        columns=HIT_DETAIL_COLUMNS,
    )

    return assignments, hit_details


# ============================================================
# SUMMARY TABLES
# ============================================================

def create_summary(
    assignments,
    hit_details,
    args,
    asv_count,
    blast_row_count,
    passing_hit_count,
    query_universe,
):
    """Create experiment-level summary statistics."""

    status_counts = (
        assignments["assignment_status"]
        .value_counts()
        .to_dict()
    )

    summary = pd.DataFrame([{

        "experiment_id": args.experiment_id,

        "marker": args.marker,

        "dada2_id": args.dada2_id,

        "retrieval_id": args.retrieval_id or "",

        "max_target_seqs": (
            args.max_target_seqs
            if args.max_target_seqs is not None
            else np.nan
        ),

        "min_identity": args.min_identity,

        "min_query_coverage": args.min_coverage,

        "max_evalue": args.max_evalue,

        "bitscore_tolerance": args.bitscore_tolerance,

        "identity_tolerance": args.identity_tolerance,

        "asvs_input": asv_count,

        "blast_query_asvs": query_universe["blast_query_asvs"],

        "asvs_without_blast_rows": (
            query_universe["fasta_asvs_without_blast_rows"]
        ),

        "blast_rows": blast_row_count,

        "asvs_with_qualifying_hits": int(
            assignments["qualifying_hit_count"].gt(0).sum()
        ),

        "asvs_assigned": int(
            assignments["taxonomy"].ne("").sum()
        ),

        "asvs_unassigned": int(
            assignments["taxonomy"].eq("").sum()
        ),

        "qualifying_blast_hits": passing_hit_count,

        "recorded_hit_details": len(hit_details),

        "tied_top_hit_records": int(
            hit_details["is_tied_top_hit"].sum()
        ),

        "asvs_single_hit": status_counts.get(
            "single_hit",
            0,
        ),

        "asvs_tied_hits_lca": status_counts.get(
            "tied_hits_lca",
            0,
        ),

        "asvs_no_qualifying_hits": status_counts.get(
            "no_qualifying_hits",
            0,
        ),

        "asvs_qualifying_hits_no_taxonomy": status_counts.get(
            "qualifying_hits_no_taxonomy",
            0,
        ),

    }])

    return summary


def create_rank_summary(assignments):
    """Summarize assignment coverage at each taxonomic rank."""

    records = []

    total_asvs = len(assignments)

    for rank in TAXONOMIC_RANKS:

        column = f"tax_{rank}"

        assigned = assignments[column].replace(
            "",
            np.nan,
        ).dropna()

        records.append({

            "rank": rank,

            "asvs_assigned": len(assigned),

            "asvs_unassigned": (
                total_asvs - len(assigned)
            ),

            "unique_taxa": assigned.nunique(),

            "assignment_fraction": (
                len(assigned) / total_asvs
                if total_asvs
                else 0
            ),

        })

    return pd.DataFrame(records)


# ============================================================
# ARGUMENT PARSER
# ============================================================

def build_parser():

    parser = argparse.ArgumentParser(
        description=(
            "Generate taxonomy assignment artifacts "
            "from BLAST results and representative ASV sequences."
        )
    )

    parser.add_argument(
        "--blast",
        required=True,
    )

    parser.add_argument(
        "--fasta",
        required=True,
    )

    parser.add_argument(
        "--outdir",
        required=True,
    )

    parser.add_argument(
        "--experiment-id",
        required=True,
    )

    parser.add_argument(
        "--marker",
        default="unknown",
    )

    parser.add_argument(
        "--dada2-id",
        default="default",
    )

    parser.add_argument(
        "--retrieval-id",
        default=None,
        help=(
            "Optional BLAST retrieval experiment ID. "
            "Used for retrieval-depth artifact provenance."
        ),
    )

    parser.add_argument(
        "--max-target-seqs",
        type=int,
        default=None,
        help=(
            "Optional BLAST max_target_seqs value. "
            "Recorded in the experiment summary."
        ),
    )

    parser.add_argument(
        "--min-identity",
        type=float,
        default=97,
    )

    parser.add_argument(
        "--min-coverage",
        type=float,
        default=90,
    )

    parser.add_argument(
        "--max-evalue",
        type=float,
        default=1e-20,
    )

    parser.add_argument(
        "--bitscore-tolerance",
        type=float,
        default=0,
    )

    parser.add_argument(
        "--identity-tolerance",
        type=float,
        default=0,
    )

    return parser


# ============================================================
# MAIN
# ============================================================

def main():

    parser = build_parser()
    args = parser.parse_args()

    numeric_parameters = {
        "min_identity": args.min_identity,
        "min_coverage": args.min_coverage,
        "max_evalue": args.max_evalue,
        "bitscore_tolerance": args.bitscore_tolerance,
        "identity_tolerance": args.identity_tolerance,
    }

    for name, value in numeric_parameters.items():

        if not np.isfinite(value):
            parser.error(
                f"--{name.replace('_', '-')} must be finite."
            )

    if not 0 <= args.min_identity <= 100:
        parser.error(
            "--min-identity must be between 0 and 100."
        )

    if not 0 <= args.min_coverage <= 100:
        parser.error(
            "--min-coverage must be between 0 and 100."
        )

    if args.max_evalue < 0:
        parser.error(
            "--max-evalue must be non-negative."
        )

    if args.bitscore_tolerance < 0:
        parser.error(
            "--bitscore-tolerance must be non-negative."
        )

    if args.identity_tolerance < 0:
        parser.error(
            "--identity-tolerance must be non-negative."
        )

    if (
        args.max_target_seqs is not None
        and args.max_target_seqs <= 0
    ):
        parser.error(
            "--max-target-seqs must be positive."
        )

    output_dir = Path(args.outdir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("\nLoading representative ASV sequences...")

    sequences = read_fasta(
        args.fasta
    )

    asv_ids = list(sequences)

    print(
        f"ASVs in FASTA: {len(asv_ids):,}"
    )

    print("Loading BLAST results...")

    blast = read_blast(
        args.blast
    )

    query_universe = validate_query_universe(
        blast,
        asv_ids,
    )

    print(
        f"BLAST query ASVs: "
        f"{query_universe['blast_query_asvs']:,}"
    )

    print(
        f"FASTA ASVs without BLAST rows: "
        f"{query_universe['fasta_asvs_without_blast_rows']:,}"
    )

    print("Applying taxonomy thresholds...")

    passing_hits = filter_hits(
        blast,
        args.min_identity,
        args.min_coverage,
        args.max_evalue,
    )

    print(
        f"BLAST hits input: {len(blast):,}"
    )

    print(
        f"Qualifying BLAST hits: {len(passing_hits):,}"
    )

    print("Assigning taxonomy...")

    assignments, hit_details = assign_all_taxa(
        asv_ids,
        passing_hits,
        args.bitscore_tolerance,
        args.identity_tolerance,
    )

    summary = create_summary(
        assignments,
        hit_details,
        args,
        len(asv_ids),
        len(blast),
        len(passing_hits),
        query_universe,
    )

    rank_summary = create_rank_summary(
        assignments
    )

    unassigned = assignments.loc[
        assignments["taxonomy"].eq("")
    ].copy()

    # --------------------------------------------------------
    # VALIDATE OUTPUT ACCOUNTING
    # --------------------------------------------------------

    if len(assignments) != len(asv_ids):
        raise RuntimeError(
            "Assignment count does not match FASTA ASV count."
        )

    if assignments["ASV"].duplicated().any():
        raise RuntimeError(
            "Duplicate ASV assignments were generated."
        )

    if len(hit_details) != len(passing_hits):
        raise RuntimeError(
            "Hit-detail record count does not match "
            "the number of qualifying BLAST hits."
        )

    if (
        int(summary["asvs_assigned"].iloc[0])
        + int(summary["asvs_unassigned"].iloc[0])
        != len(asv_ids)
    ):
        raise RuntimeError(
            "Assigned and unassigned ASV counts do not sum "
            "to the input ASV count."
        )

    if len(unassigned) != int(
        summary["asvs_unassigned"].iloc[0]
    ):
        raise RuntimeError(
            "Unassigned output count does not match summary."
        )

    # --------------------------------------------------------
    # WRITE OUTPUTS
    # --------------------------------------------------------

    assignments.to_csv(
        output_dir / "taxonomy_assignments.tsv",
        sep="\t",
        index=False,
    )

    hit_details.to_csv(
        output_dir / "taxonomy_hit_details.tsv",
        sep="\t",
        index=False,
    )

    summary.to_csv(
        output_dir / "taxonomy_summary.tsv",
        sep="\t",
        index=False,
    )

    rank_summary.to_csv(
        output_dir / "taxonomy_rank_summary.tsv",
        sep="\t",
        index=False,
    )

    unassigned.to_csv(
        output_dir / "taxonomy_unassigned.tsv",
        sep="\t",
        index=False,
    )

    # --------------------------------------------------------
    # REPORT
    # --------------------------------------------------------

    print("\n" + "=" * 65)
    print("TAXONOMY ARTIFACT GENERATION COMPLETE")
    print("=" * 65)

    print(f"Experiment: {args.experiment_id}")
    print(f"Marker: {args.marker}")
    print(f"DADA2 ID: {args.dada2_id}")

    if args.retrieval_id:
        print(f"Retrieval ID: {args.retrieval_id}")

    if args.max_target_seqs is not None:
        print(f"Maximum targets: {args.max_target_seqs}")

    print(f"Minimum identity: {args.min_identity}")
    print(f"Minimum coverage: {args.min_coverage}")
    print(f"Maximum E-value: {args.max_evalue}")

    print(f"Input ASVs: {len(asv_ids):,}")
    print(f"BLAST rows: {len(blast):,}")
    print(f"Qualifying BLAST hits: {len(passing_hits):,}")

    print(
        f"ASVs with qualifying hits: "
        f"{int(assignments['qualifying_hit_count'].gt(0).sum()):,}"
    )

    print(
        f"ASVs assigned: "
        f"{int(assignments['taxonomy'].ne('').sum()):,}"
    )

    print(
        f"ASVs unassigned: {len(unassigned):,}"
    )

    print(
        f"Hit details recorded: {len(hit_details):,}"
    )

    print(
        f"Tied top-hit records: "
        f"{int(hit_details['is_tied_top_hit'].sum()):,}"
    )

    print("\nRank summary:")
    print(rank_summary.to_string(index=False))

    print(f"\nOutput: {output_dir}")
    print("=" * 65)


if __name__ == "__main__":

    try:
        main()

    except Exception as exc:

        print(
            f"\nERROR: {exc}",
            file=sys.stderr,
        )

        raise SystemExit(1)
