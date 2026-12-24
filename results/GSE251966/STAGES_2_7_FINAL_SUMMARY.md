# GSE251966 — Etapy 2–7: podsumowanie analiz

## Etap 2. Ostateczna selekcja komórek

### EXP1
Dostępne są końcowe macierze QC oraz metryki barcode dla trzech próbek:
exp1s1, exp1s2 i exp1s3.

### EXP2
Wykonano audyt progów, sygnału gatunkowego, jakości barcode i potencjalnych doubletów.

Selekcja:
- Primary_A (Tier A): 24 komórki (exp2s1: 13; exp2s2: 11).
- Extended_AB (Tier A+B): 40 komórek (exp2s1: 20; exp2s2: 20).
- Tier C: 14 dodatkowych kandydatów, zachowanych do dokumentacji.

Sygnał dwóch gatunków nie jest sam w sobie dowodem na doublet.
Możliwe wyjaśnienia obejmują doublety, ambient RNA i cross-mapping.

## Etap 3. PCA

### EXP1
Dla SC288 i SC5314 istnieją:
- współrzędne PCA,
- loadings genów,
- tabele wariancji,
- wykresy wariancji,
- wykresy PCA według próbki.

### EXP2
Dla Primary_A:
- pierwsze 8 PC wyjaśnia 83.49% wariancji.

Dla Extended_AB:
- pierwsze 8 PC wyjaśnia 82.09% wariancji.

Wyniki PCA są zapisane w plikach PCA_variance_corrected.tsv.
Nie ustala się retrospektywnie nowej liczby PC dla analiz już wykonanych.

## Etap 4. UMAP

Dla EXP1 istnieją współrzędne UMAP i wykresy według próbki.
Dla EXP2 istnieją wykresy UMAP według próbki i klastrów
dla Primary_A i Extended_AB.

Wyniki mają charakter eksploracyjny.

## Etap 5. Clustering

### EXP1 — SC288
Przy resolution 0.6 uzyskano 6 klastrów.
Modularity: 0.5962.

Przy resolution 0.8 uzyskano 8 klastrów.
Modularity: 0.6079.

### EXP1 — SC5314
Przy resolution 0.6 uzyskano 3 klastry.
Modularity: 0.3502.

Przy resolution 0.8 uzyskano 5 klastrów.
Modularity: 0.3050.

Wykonano porównanie stabilności klastrów za pomocą ARI.
Stabilność zależy od wybranej rozdzielczości.

### EXP2
W Primary_A wszystkie 24 komórki znalazły się w jednym klastrze.
W Extended_AB wszystkie 40 komórek znalazły się w jednym klastrze.

Nie ma podstaw do interpretowania tych wyników jako rozdzielenia
na odrębne grupy komórkowe.

## Etap 6. Marker genes

### EXP1
Wykonano identyfikację markerów klastrów, zapisano tabele
markerów i adnotacje funkcjonalne.

Główne obserwowane grupy funkcjonalne:
- translacja i białka rybosomalne,
- metabolizm glukozy i produkcja energii,
- metabolizm aminokwasów,
- organizacja cytoszkieletu,
- przebudowa ściany komórkowej.

### EXP2
Dla Primary_A nie uzyskano istotnych markerów
po korekcji wielokrotnych testów (FDR < 0.05).

Wyników markerów EXP2 nie należy interpretować jako
potwierdzenia biologicznie odrębnych klastrów.

## Etap 7. Identyfikacja stanów komórkowych

Na podstawie markerów EXP1 można opisać obserwowane profile
transkrypcyjne związane z:
- translacją i biogenezą rybosomów,
- metabolizmem energetycznym,
- metabolizmem aminokwasów,
- przebudową ściany komórkowej,
- organizacją cytoszkieletu.

Są to interpretacje profili ekspresji, a nie potwierdzone
stany komórkowe.

## Ograniczenia

1. EXP2 obejmuje małą liczbę wyselekcjonowanych komórek.
2. W EXP2 nie uzyskano rozdzielenia komórek na wiele klastrów.
3. Nie wykazano istotnych markerów EXP2 po korekcji FDR.
4. W EXP1 skład niektórych klastrów różni się między próbkami,
   dlatego nie można wykluczyć wpływu efektów technicznych.
5. EXP3 obejmuje dwa replikaty S. cerevisiae, ale przypisanie
   ich do punktów czasowych 17, 19, 21 i 23 h nie zostało ustalone.
6. Interpretacja funkcjonalna zależy od kompletności adnotacji genomowej.

## Status dokumentacji

Podsumowanie sporządzono na podstawie istniejących wyników.
Nie wykonywano ponownie PCA, UMAP, klasteryzacji ani analizy markerów.

## EXP3 – uzupełnienie etapów 2–7

### Etap 2. Selekcja komórek
- exp3s1: 5134 komórki.
- exp3s2: 6835 komórek.
- Wykorzystano istniejące macierze po filtracji i QC.
- Szczegółowe kryteria selekcji należy interpretować zgodnie z raportem QC.

### Etap 3. PCA
- 2000 HVG na próbkę.
- 30 komponentów PCA.
- Pierwsze 10 PC: 5.59% wariancji w exp3s1 i 5.13% w exp3s2.
- UMAP i klasteryzację wykonano na pierwszych 20 PC.

### Etap 4. UMAP
- UMAP wykonano osobno dla exp3s1 i exp3s2.
- Zapisano współrzędne i wykresy klastrów.

### Etap 5. Clustering
- Resolution 0.6: 6 klastrów w exp3s1 i 7 w exp3s2.
- Porównano resolution 0.4, 0.6 i 0.8.
- Nie wykonano formalnej analizy stabilności klastrów EXP3.

### Etap 6. Markery
- exp3s1: 135 istotnych dodatnich markerów (FDR < 0.05).
- exp3s2: 198 istotnych dodatnich markerów (FDR < 0.05).
- Adnotacja top markerów: 28/29 w exp3s1 i 34/35 w exp3s2.
- Wykorzystano NCBI RefSeq CDS S288C (GCF_000146045.2).

### Etap 7. Identyfikacja stanów komórkowych
Zidentyfikowano profile związane z:
- syntezą białek i funkcją rybosomów,
- metabolizmem aminokwasów i nukleotydów,
- metabolizmem energetycznym,
- przebudową ściany komórkowej,
- chromatyną i regulacją cyklu komórkowego.

Interpretacja ma charakter eksploracyjny i nie potwierdza odrębnych typów komórek.

Szczegóły: EXP3_analysis/EXP3_FINAL_REPORT.md oraz
EXP3_analysis/EXP3_BIOLOGICAL_INTERPRETATION.md.

## Etap 2 – końcowe zestawienie QC i selekcji

### EXP1 – selekcja gatunkowa
| Sample | Input barcodes | SC288 dominant | SC5314 dominant | Mixed excluded |
|---|---:|---:|---:|---:|
| exp1s1 | 645 | 466 | 178 | 1 |
| exp1s2 | 1034 | 798 | 224 | 12 |
| exp1s3 | 1535 | 1244 | 267 | 24 |

### EXP2 – końcowa selekcja kandydatów
| Sample | Candidates | Tier A | Tier B | Tier C |
|---|---:|---:|---:|---:|
| exp2s1 | 23 | 13 | 7 | 3 |
| exp2s2 | 31 | 11 | 9 | 11 |

Primary_A: 24 komórki.
Extended_AB: 40 komórek.

### EXP3 – końcowe macierze po QC
| Sample | Genes | Barcodes | Median counts | Median detected genes |
|---|---:|---:|---:|---:|
| exp3s1 | 6420 | 5134 | 84 | 75 |
| exp3s2 | 6420 | 6835 | 78 | 70 |

EXP3 wykazuje niską złożoność bibliotek, co stanowi ograniczenie
interpretacji biologicznej.

Źródła:
- final_matrix_qc/final_matrix_qc_summary.tsv
- species_specific_matrices_exp1/sample_selection_summary.tsv
- exp2_species_QC/gene_level_audit/script123_final_cell_selection/
- analysis_matrices_filtered/filtered_matrix_build_summary.tsv

### Etap 6 – heatmapy markerów EXP3

Wygenerowano heatmapy na podstawie istotnych markerów (FDR < 0.05):
- exp3s1: 29 wybranych markerów, 26 obecnych w scale.data
- exp3s2: 35 wybranych markerów, 31 obecnych w scale.data

Pliki PNG i tabele markerów zapisano w EXP3_analysis.

### Etap 5 – formalna stabilność klastrów EXP3

Obliczono Adjusted Rand Index (ARI) między klasteryzacjami
Leiden dla resolution 0.4, 0.6 i 0.8.

exp3s1:
- 0.4 vs 0.6: ARI = 0.704
- 0.4 vs 0.8: ARI = 0.619
- 0.6 vs 0.8: ARI = 0.863

exp3s2:
- 0.4 vs 0.6: ARI = 0.612
- 0.4 vs 0.8: ARI = 0.523
- 0.6 vs 0.8: ARI = 0.770

Największa zgodność wystąpiła między resolution 0.6 i 0.8.
Zachowano resolution 0.6 jako kompromis między szczegółowością
podziału a zgodnością wyników.
ARI opisuje zgodność przypisań, a nie biologiczną poprawność klastrów.

### Etap 7 – sygnatury genowe EXP3

Utworzono 13 sygnatur genowych na podstawie istotnych markerów
(FDR < 0.05):
- exp3s1: 6 sygnatur klastrów
- exp3s2: 7 sygnatur klastrów

Sygnatury zawierają symbole genów i opisy funkcjonalne.
Stanowią profile ekspresji związane z klastrami, a nie
potwierdzone tożsamości komórkowe.

Pliki:
- EXP3_analysis/EXP3_gene_signatures.tsv
- EXP3_analysis/EXP3_gene_signatures.md

