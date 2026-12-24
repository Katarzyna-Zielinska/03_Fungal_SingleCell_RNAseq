from pathlib import Path
import pandas as pd
from goatools.obo_parser import GODag
from goatools.go_enrichment import GOEnrichmentStudy

ROOT = Path(".")
OBO = Path("/tmp/go-basic.obo")
GAF = Path("data/reference/CGD/cgd_C_albicans_SC5314.gaf.gz")
MAPPING = Path("results/markers/CGD_annotation/gene_annotation_CGD.tsv")
MARKER_DIR = Path("results/markers/resolution_0_2")
UNIVERSE_DIR = Path("results/GO_enrichment/gene_universes")
OUT = Path("results/GO_enrichment/ORA_CGD_20261115")

for path in [OBO, GAF, MAPPING]:
    if not path.exists():
        raise FileNotFoundError(path)

OUT.mkdir(parents=True, exist_ok=False)

print("Loading GO ontology...")
go_dag = GODag(str(OBO))
print("GO terms loaded:", len(go_dag))

print("\nLoading CGD gene mapping...")
mapping = pd.read_csv(MAPPING, sep="\t", dtype=str).fillna("")
mapping = mapping[
    (mapping["mapping_status"] == "unique") &
    (mapping["cgd_id"] != "")
]

gene_to_cgd = dict(zip(
    mapping["input_gene_id"],
    mapping["cgd_id"]
))

print("Input IDs mapped:", len(gene_to_cgd))
print("Distinct CGD IDs:", len(set(gene_to_cgd.values())))

print("\nLoading complete CGD GAF...")
gaf = pd.read_csv(
    GAF,
    sep="\t",
    comment="!",
    header=None,
    dtype=str,
    compression="gzip"
).fillna("")

gaf.columns = [
    "DB", "DB_Object_ID", "DB_Object_Symbol", "Qualifier",
    "GO_ID", "DB_Reference", "Evidence", "With_From",
    "Aspect", "DB_Object_Name", "DB_Object_Synonym",
    "DB_Object_Type", "Taxon", "Date", "Assigned_By",
    "Extra_16", "Extra_17"
]

# Wykluczamy adnotacje ND oraz adnotacje negatywne NOT.
gaf = gaf[
    (gaf["Evidence"] != "ND") &
    (~gaf["Qualifier"].apply(
        lambda value: "NOT" in value.split("|")
    ))
].copy()

aspects = {
    "BP": "P",
    "MF": "F",
    "CC": "C"
}

namespace_names = {
    "BP": "biological_process",
    "MF": "molecular_function",
    "CC": "cellular_component"
}

# Budujemy osobne mapy adnotacji dla każdej ontologii.
associations = {}

for label, aspect_code in aspects.items():
    subset = gaf[gaf["Aspect"] == aspect_code]
    assoc = {}

    for gene_id, go_id in zip(
        subset["DB_Object_ID"],
        subset["GO_ID"]
    ):
        if go_id not in go_dag:
            continue

        if go_dag[go_id].namespace != namespace_names[label]:
            continue

        assoc.setdefault(gene_id, set()).add(go_id)

    associations[label] = assoc

    print(
        f"{label}: {len(assoc)} genes with annotations, "
        f"{sum(len(v) for v in assoc.values())} direct associations"
    )

summary = []

for replicate in (1, 2):

    marker_file = MARKER_DIR / (
        f"replicate_{replicate}_markers_res0_2.csv"
    )

    markers = pd.read_csv(marker_file, dtype={"gene": str})
    markers["cluster"] = markers["cluster"].astype(str)

    for cluster in sorted(markers["cluster"].unique(), key=int):

        universe_file = UNIVERSE_DIR / (
            f"replicate_{replicate}_cluster_{cluster}_universe.tsv"
        )

        universe_df = pd.read_csv(universe_file, sep="\t")
        universe_genes = set(universe_df["gene"].astype(str))

        # Mapowanie i deduplikacja CGD ID.
        universe_cgd = {
            gene_to_cgd[g]
            for g in universe_genes
            if g in gene_to_cgd
        }

        marker_genes = set(
            markers.loc[
                markers["cluster"] == cluster, "gene"
            ].astype(str)
        )

        study_cgd = {
            gene_to_cgd[g]
            for g in marker_genes
            if g in gene_to_cgd
        }

        for aspect in ("BP", "MF", "CC"):

            assoc = associations[aspect]

            # Tylko geny z adnotacjami w danej ontologii.
            population = universe_cgd.intersection(assoc.keys())
            study = study_cgd.intersection(population)

            if not population or not study:
                print(
                    "SKIP:",
                    replicate, cluster, aspect,
                    "population:", len(population),
                    "study:", len(study)
                )
                continue

            goea = GOEnrichmentStudy(
                population,
                assoc,
                go_dag,
                propagate_counts=True,
                methods=["fdr_bh"],
                alpha=0.05,
                log=None
            )

            results = goea.run_study(study)

            rows = []

            for result in results:
                rows.append({
                    "GO_ID": result.GO,
                    "term": result.name,
                    "namespace": result.NS,
                    "enrichment": result.enrichment,
                    "study_count": result.study_count,
                    "study_total": len(study),
                    "population_count": result.pop_count,
                    "population_total": len(population),
                    "p_uncorrected": result.p_uncorrected,
                    "p_fdr_bh": result.p_fdr_bh,
                    "depth": result.depth,
                    "study_genes_CGD": ";".join(
                        sorted(result.study_items)
                    )
                })

            result_df = pd.DataFrame(rows)

            prefix = (
                f"replicate_{replicate}_cluster_{cluster}_{aspect}"
            )

            all_file = OUT / f"{prefix}_all_terms.tsv"
            sig_file = OUT / f"{prefix}_significant_FDR05.tsv"

            result_df.to_csv(
                all_file,
                sep="\t",
                index=False
            )

            if not result_df.empty:
                significant = result_df[
                    result_df["p_fdr_bh"] < 0.05
                ].copy()
            else:
                significant = result_df.copy()

            significant.to_csv(
                sig_file,
                sep="\t",
                index=False
            )

            summary.append({
                "replicate": replicate,
                "cluster": cluster,
                "aspect": aspect,
                "universe_input_genes": len(universe_genes),
                "universe_CGD_IDs": len(universe_cgd),
                "annotated_population": len(population),
                "marker_input_genes": len(marker_genes),
                "marker_CGD_IDs": len(study_cgd),
                "annotated_study_genes": len(study),
                "GO_terms_tested": len(result_df),
                "significant_FDR05": len(significant)
            })

            print(
                f"Replicate {replicate} | Cluster {cluster} | {aspect}"
                f" | population={len(population)}"
                f" | study={len(study)}"
                f" | terms={len(result_df)}"
                f" | significant={len(significant)}"
            )

summary_df = pd.DataFrame(summary)
summary_file = OUT / "GO_enrichment_summary.tsv"
summary_df.to_csv(summary_file, sep="\t", index=False)

print("\n===== GO ENRICHMENT FINISHED =====")
print("Output directory:", OUT)
print("Analyses completed:", len(summary_df))
print("Summary:", summary_file)
print(summary_df.to_string(index=False))
