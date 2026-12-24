from pathlib import Path
import pandas as pd

base = Path("results/GSE251966/gene_similarity/cds_comparison")
blast_dir = base / "blast_results/short_read_mapping"
out_dir = base / "short_read_mapping_summary"
out_dir.mkdir(exist_ok=True)

columns = [
    "qseqid", "sseqid", "pident", "length", "mismatch",
    "gapopen", "qstart", "qend", "sstart", "send",
    "evalue", "bitscore", "qlen", "qcovhsp"
]

for read_length in [50, 75, 100, 150]:
    path = blast_dir / f"CDS_windows_{read_length}nt_vs_combined_genome.tsv"
    df = pd.read_csv(path, sep="\t", names=columns)

    # Gatunek pochodzenia fragmentu.
    df["query_species"] = df["qseqid"].str.split("|").str[0]

    # BLAST może zapisywać lokalne identyfikatory jako lcl|GATUNEK|...
    parts = df["sseqid"].str.split("|")
    df["target_species"] = parts.str[1].where(
        parts.str[0] == "lcl",
        parts.str[0]
    )

    # Zachowujemy trafienia do dwóch analizowanych gatunków.
    df = df[
        df["target_species"].isin(["CANDIDA", "S288C"])
    ].copy()

    # Najlepszy HSP dla danej pary fragment–sekwencja docelowa.
    df = df.sort_values(
        ["bitscore", "qcovhsp", "pident", "length"],
        ascending=False
    )

    per_locus = df.drop_duplicates(
        ["qseqid", "sseqid"]
    )

    # Najlepsze trafienie dla każdego fragmentu w każdym gatunku.
    best = (
        per_locus.sort_values(
            ["bitscore", "qcovhsp", "pident", "length"],
            ascending=False
        )
        .drop_duplicates(["qseqid", "target_species"])
    )

    rows = []

    for threshold in [80, 90, 95]:
        qualified = best[
            (best["qcovhsp"] == 100) &
            (best["pident"] >= threshold)
        ]

        for source in ["CANDIDA", "S288C"]:
            source_reads = set(
                best.loc[best["query_species"] == source, "qseqid"]
            )
            opposite = "S288C" if source == "CANDIDA" else "CANDIDA"

            source_hits = set(
                qualified.loc[
                    (qualified["query_species"] == source) &
                    (qualified["target_species"] == source),
                    "qseqid"
                ]
            )

            cross_hits = set(
                qualified.loc[
                    (qualified["query_species"] == source) &
                    (qualified["target_species"] == opposite),
                    "qseqid"
                ]
            )

            both = source_hits & cross_hits

            rows.append({
                "read_length": read_length,
                "identity_threshold": threshold,
                "source_species": source,
                "total_fragments": len(source_reads),
                "same_species_full_length_hits": len(source_hits),
                "cross_species_full_length_hits": len(cross_hits),
                "hits_in_both_species": len(both),
                "cross_species_only": len(cross_hits - source_hits),
            })

    summary = pd.DataFrame(rows)

    summary_path = out_dir / f"summary_{read_length}nt.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)

    best_path = out_dir / f"best_hits_{read_length}nt.tsv"
    best.to_csv(best_path, sep="\t", index=False)

    print(f"\n=== {read_length} nt ===")
    print(summary.to_string(index=False))

    print(f"Saved: {summary_path}")
    print(f"Saved: {best_path}")

print("\nAnalysis completed.")
