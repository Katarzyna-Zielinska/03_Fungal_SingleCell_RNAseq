# EXP2 --- Single-cell RNA-seq analysis of *Candida albicans*

## 1. Cel analizy

Celem było opisanie danych single-cell RNA-seq eksperymentu 2 zbioru
GSE251966, z uwzględnieniem sygnału *Candida albicans* i *Saccharomyces
cerevisiae*. Analiza ma charakter opisowy i eksploracyjny.

## 2. Selekcja komórek

  Próbka          Kandydaci   Tier A   Tier B   Tier C   Tier A + B
  ------------- ----------- -------- -------- -------- ------------
  exp2s1                 23       13        7        3           20
  exp2s2                 31       11        9       11           20
  **Łącznie**        **54**   **24**   **16**   **14**       **40**

Analiza główna obejmuje Tier A (primary_A), analiza wrażliwości Tier A+B
(extended_AB). Tier C pozostawiono do dokumentacji i ręcznej
weryfikacji. Kategorie Tier oznaczają względny priorytet weryfikacji, a
nie eksperymentalnie potwierdzoną tożsamość komórki. Walidacja selekcji:
PASS.

## 3. Sygnał międzygatunkowy i potencjalne doublety

  Wskaźnik                          exp2s1   exp2s2
  ------------------------------- -------- --------
  Kandydaci                             23       31
  Wykryty sygnał obu gatunków           23       31
  Co najmniej 5 genów SC288             14       27
  Co najmniej 10 genów SC288             3        9
  Co najmniej 20 zliczeń SC288           4        8
  Co najmniej 10% zliczeń SC288         11       19
  Mediana udziału SC5314             0,913    0,890

Wykrycie sygnału obu gatunków nie jest samo w sobie dowodem na doublet.
Możliwe źródła obejmują ambient RNA, podwójne komórki, mapowanie
międzygatunkowe lub inne źródła sygnału. Dostępne podsumowanie nie
pozwala jednoznacznie rozstrzygnąć ich udziału. Nie należy określać
wszystkich komórek Tier A jako potwierdzonych, czystych komórek *C.
albicans*.

## 4. Ekspresja genów

Analizę wykonano na surowych zliczeniach; nie przeprowadzano testu
różnicowej ekspresji.

  Wskaźnik                               exp2s1   exp2s2
  ------------------------------------ -------- --------
  Komórki Tier A                             13       11
  Geny w referencji                        6524     6524
  Łączna liczba zliczeń                    1450     1478
  Geny wykryte przynajmniej raz             785      755
  Mediana zliczeń na komórkę                106      129
  Mediana wykrytych genów na komórkę         94      111

W primary_A wykryto 1216 genów w co najmniej jednej z 24 komórek, 85
genów w co najmniej 6 komórkach oraz 19 genów w co najmniej 12
komórkach. Wykrycie transkryptu nie potwierdza samo w sobie aktywności
biologicznej genu.

## 5. Porównanie replikatów

  Zbiór           Geny wspólne   Jaccard   Spearman --- częstość wykrywania
  ------------- -------------- --------- ----------------------------------
  primary_A                324     0,266                              0,370
  extended_AB              491     0,303                              0,400

W primary_A wykryto 785 genów w exp2s1 i 755 w exp2s2. W extended_AB
wykryto odpowiednio 1033 i 1079 genów. Po dodaniu Tier B liczba
wykrytych genów wzrosła o 248 w exp2s1 i 324 w exp2s2.

Korelacje wskazują na umiarkowaną dodatnią zgodność opisowych profili
wykrywania genów. Należy je interpretować ostrożnie ze względu na małą
liczbę komórek i zależność wykrywalności od głębokości sekwencjonowania.
Wartości p korelacji genów nie są testem różnicowej ekspresji ani
niezależnym potwierdzeniem replikacji biologicznej. Różnice między
próbkami nie dowodzą różnicowej ekspresji. extended_AB należy traktować
jako analizę wrażliwości, a nie zamiennik analizy głównej.

## 6. PCA, UMAP i clustering

PCA, UMAP i clustering miały charakter eksploracyjny. Przy
rozdzielczości 0,2 uzyskano jeden klaster. Przy rozdzielczości 0,5
uzyskano dwa klastry.

W primary_A: - klaster 0: 9 komórek exp2s1 i 7 komórek exp2s2; - klaster
1: 4 komórki exp2s1 i 4 komórki exp2s2.

W extended_AB: - klaster 0: 9 komórek exp2s1 i 11 komórek exp2s2; -
klaster 1: 11 komórek exp2s1 i 9 komórek exp2s2.

Oba klastry zawierały komórki z obu próbek. Samo uzyskanie dwóch
klastrów nie potwierdza odrębnych stanów biologicznych. Procenty
wariancji PCA odnoszą się do sumy wariancji pierwszych 10 zapisanych
składowych, a nie do całkowitej wariancji macierzy ekspresji.

## 7. Markery klastrów

Dla primary_A porównano klastry 0 i 1 testem Wilcoxona (`min.pct = 0.1`,
`logfc.threshold = 0.25`). Przetestowano 662 geny. Żaden gen nie
osiągnął istotności po korekcji wielokrotnych porównań (adjusted p-value
\< 0,05). Nie ma zatem wystarczających podstaw do przypisywania klastrom
konkretnych stanów komórkowych lub funkcji biologicznych.

## 8. Adnotacja funkcjonalna

Referencja: *Candida albicans* SC5314, NCBI assembly GCA_000784635.1.

  ---------------------------------------------------------------------------------------
  Zbiór genów                    Geny Znalezione w         Brak   BLASTP hit Adnotacja GO
                            wejściowe         NCBI    mapowania              
                                                           NCBI              
  ---------------------- ------------ ------------ ------------ ------------ ------------
  stable_primary_A                 36            8           28            8            8

  stable_extended_AB               53           10           43           10           10

  variable_primary_A               50            9           41            9            9

  variable_extended_AB             50           12           38           12           12
  ---------------------------------------------------------------------------------------

Rozpatrywano 110 unikalnych genów kandydackich. Uzyskano sekwencje
zapytań dla 23 genów; dla wszystkich 23 znaleziono dopasowania BLASTP.
Brak mapowania nie dowodzi braku homologu --- może wynikać z ograniczeń
dostępnych plików referencyjnych. Dopasowanie sekwencji nie potwierdza
samo w sobie ortologii. Adnotacje GO opisują istniejącą wiedzę o funkcji
genów, a nie potwierdzoną aktywność w analizowanych komórkach.

Należy zachować rozróżnienie między referencją SC5314 a szczepem ATCC
3147 wskazywanym w opisie badania; nie należy zakładać, że są
identyczne. Ze względu na niekompletne mapowanie i ograniczoną liczbę
genów z adnotacjami nie wykonywano analizy wzbogacenia GO.

## 9. Ograniczenia

1.  Mała liczba komórek w analizie głównej: 24.
2.  Sygnał obu gatunków występował we wszystkich kandydujących
    barcode'ach; jego źródła nie rozstrzygnięto jednoznacznie.
3.  Kategorie Tier są poziomami priorytetu przeglądu, a nie potwierdzoną
    identyfikacją komórek.
4.  Analizy ekspresji i replikatów są opisowe; nie wykonano testu
    różnicowej ekspresji.
5.  PCA, UMAP i clustering są eksploracyjne.
6.  Żaden marker klastrów nie przeszedł korekcji wielokrotnych testów.
7.  Adnotacja funkcjonalna jest częściowa, a BLASTP nie potwierdza
    samodzielnie ortologii.
8.  Referencja SC5314 nie powinna być utożsamiana ze szczepem ATCC 3147
    bez dodatkowego uzasadnienia.

## 10. Wnioski

Dla eksperymentu 2 przygotowano primary_A (24 komórki Tier A) oraz
extended_AB (40 komórek Tier A+B). Zbiory umożliwiły opis wykrywania
genów, porównanie dwóch próbek oraz eksploracyjną analizę PCA, UMAP i
klastrów.

Wyniki wskazują na ograniczoną zgodność wykrywania genów między próbkami
i obecność sygnału obu gatunków we wszystkich analizowanych barcode'ach.
Analiza klastrów nie dostarczyła istotnych markerów różnicujących, a
częściowa adnotacja funkcjonalna nie uzasadnia wnioskowania o
wzbogaceniu szlaków biologicznych.

Najbardziej uzasadnionym rezultatem jest opisowy i eksploracyjny profil
eksperymentu 2 wraz z udokumentowanymi ograniczeniami. Na tej podstawie
nie można wiarygodnie potwierdzić odrębnych stanów komórkowych,
różnicowej ekspresji ani jednoznacznej czystości gatunkowej wszystkich
komórek.
