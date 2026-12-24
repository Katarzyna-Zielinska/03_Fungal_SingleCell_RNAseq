from pathlib import Path
import pandas as pd

input_file = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/blast_cross_species/"
    "S288C_vs_SC5314_CDS.tsv"
)

output_file = input_file.parent / "S288C_vs_SC5314_CDS_coverage.tsv"

columns = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore", "qcovhsp"
]

df = pd.read_csv(input_file, sep="\t", names=columns)


def union_length(intervals):
    intervals = sorted(
        (min(a, b), max(a, b))
        for a, b in intervals
    )

    if not intervals:
        return 0

    total = 0
    start, end = intervals[0]

    for next_start, next_end in intervals[1:]:
        if next_start <= end + 1:
            end = max(end, next_end)
        else:
            total += end - start + 1
            start, end = next_start, next_end

    total += end - start + 1
    return total


results = []

for (query, subject), group in df.groupby(["qseqid", "sseqid"]):

    intervals = list(zip(group["qstart"], group["qend"]))

    covered_nt = union_length(intervals)
    query_length = int(group["qlen"].iloc[0])

    coverage_percent = 100 * covered_nt / query_length

    results.append({
        "query": query,
        "subject": subject,
        "query_length_nt": query_length,
        "number_of_HSPs": len(group),
        "covered_query_nt_union": covered_nt,
        "total_query_coverage_percent": round(coverage_percent, 2),
        "best_HSP_identity_percent": group["pident"].max(),
        "best_HSP_evalue": group["evalue"].min()
    })

result_df = pd.DataFrame(results)

result_df.to_csv(output_file, sep="\t", index=False)

print("===== QUERY COVERAGE VALIDATION =====")
print(result_df.to_string(index=False))
print(f"\nSaved: {output_file}")
