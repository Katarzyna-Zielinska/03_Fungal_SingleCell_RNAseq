import gzip
from pathlib import Path

import pandas as pd

MAPPING = Path("notebooks/gene_species_id.csv")

SAMPLES = {
    "exp2s1": Path(
        "data/raw/GSE251966/exp2s1/"
        "GSM7990656_exp2s1_features.tsv.gz"
    ),
    "exp2s2": Path(
        "data/raw/GSE251966/exp2s2/"
        "GSM7990657_exp2s2_features.tsv.gz"
    ),
}

mapping = pd.read_csv(MAPPING, encoding="utf-8-sig")

assert mapping["gene_id"].is_unique, "Duplikaty gene_id w mapowaniu"
assert mapping["gene_id"].notna().all()
assert mapping["species"].notna().all()

print("MAPOWANIE:")
print(mapping["species"].value_counts().to_string())

mapping_ids = set(mapping["gene_id"])

for sample, path in SAMPLES.items():
    with gzip.open(path, "rt") as f:
        feature_ids = [
            line.rstrip("\n").split("\t")[0]
            for line in f
        ]

    feature_set = set(feature_ids)

    missing = feature_set - mapping_ids
    extra = mapping_ids - feature_set

    mapping_order = (
        mapping.set_index("gene_id")
        .loc[feature_ids, "species"]
        .reset_index(drop=True)
    )

    print("\n" + "=" * 60)
    print(sample)
    print("=" * 60)
    print("Liczba features:", len(feature_ids))
    print("Unikalne features:", len(feature_set))
    print("Brakujące w mapowaniu:", len(missing))
    print("Nadmiarowe w mapowaniu:", len(extra))
    print("Zgodność kolejności:", feature_ids == mapping["gene_id"].tolist())

    if missing:
        print("Przykładowe brakujące:", sorted(missing)[:10])

    if extra:
        print("Przykładowe nadmiarowe:", sorted(extra)[:10])

    print("\nLiczebność gatunków po dopasowaniu:")
    print(mapping_order.value_counts().to_string())

    assert not missing, f"{sample}: brakujące identyfikatory"
    assert not extra, f"{sample}: nadmiarowe identyfikatory"

print("\nWALIDACJA ZAKOŃCZONA.")
