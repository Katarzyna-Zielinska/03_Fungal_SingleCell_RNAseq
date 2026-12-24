from pathlib import Path
import pandas as pd

BASE = Path(".")
OBO = BASE / "data/reference/GO/go-basic.obo"
INPUT = BASE / "results/GSE251966/NCBI_CGD_protein_mapping/six_genes_GO.tsv"
OUTPUT = BASE / "results/GSE251966/NCBI_CGD_protein_mapping"

OUTPUT.mkdir(parents=True, exist_ok=True)

if not OBO.exists():
    raise FileNotFoundError(f"Brak pliku ontologii: {OBO}")

if not INPUT.exists():
    raise FileNotFoundError(f"Brak pliku adnotacji: {INPUT}")

# Wczytanie ontologii GO
terms = {}
current = None

with OBO.open(encoding="utf-8") as handle:
    for line in handle:
        line = line.strip()

        if line == "[Term]":
            current = {}
        elif line.startswith("["):
            current = None
        elif current is not None:
            if line.startswith("id: "):
                current["GO_ID"] = line[4:]
            elif line.startswith("name: "):
                current["GO_name"] = line[6:]
            elif line.startswith("namespace: "):
                current["namespace"] = line[11:]
            elif line.startswith("def: "):
                current["definition"] = line[5:]

            if "GO_ID" in current and "GO_name" in current:
                terms[current["GO_ID"]] = current.copy()

# Wczytanie adnotacji CGD
columns = [
    "DB", "DB_Object_ID", "DB_Object_Symbol", "Qualifier",
    "GO_ID", "DB_Reference", "Evidence", "With_From",
    "Aspect", "DB_Object_Name", "DB_Object_Synonym",
    "DB_Object_Type", "Taxon", "Date", "Assigned_By",
    "Extra_16", "Extra_17"
]

df = pd.read_csv(
    INPUT,
    sep="\t",
    header=None,
    names=columns,
    dtype=str
)

if df.shape[1] != len(columns):
    raise ValueError(f"Nieoczekiwana liczba kolumn: {df.shape[1]}")

# Dodanie nazw terminów GO
df["GO_name"] = df["GO_ID"].map(
    lambda x: terms.get(x, {}).get("GO_name")
)

df["GO_namespace"] = df["GO_ID"].map(
    lambda x: terms.get(x, {}).get("namespace")
)

df["GO_definition"] = df["GO_ID"].map(
    lambda x: terms.get(x, {}).get("definition")
)

missing = sorted(set(df["GO_ID"].dropna()) - set(terms))

print("Liczba rekordów:", len(df))
print("Unikalne GO ID:", df["GO_ID"].nunique())
print("Nieodnalezione GO ID:", len(missing))

if missing:
    print("Brakujące identyfikatory:", missing)

df.to_csv(
    OUTPUT / "six_genes_GO_annotated.tsv",
    sep="\t",
    index=False
)

unique_terms = (
    df[["GO_ID", "GO_name", "GO_namespace", "GO_definition"]]
    .drop_duplicates()
    .sort_values(["GO_namespace", "GO_ID"])
)

unique_terms.to_csv(
    OUTPUT / "six_genes_GO_unique_terms.tsv",
    sep="\t",
    index=False
)

print("\n===== PODSUMOWANIE KATEGORII GO =====")
print(unique_terms.groupby("GO_namespace")["GO_ID"].count())

print("\n===== ZAPISANO =====")
print(OUTPUT / "six_genes_GO_annotated.tsv")
print(OUTPUT / "six_genes_GO_unique_terms.tsv")
