# EXP1 --- Analiza single-cell RNA-seq zbioru GSE251966

## 1. Cel i zakres

Celem analizy EXP1 było przygotowanie i kontrola macierzy ekspresji,
rozdzielenie sygnału gatunkowego *Saccharomyces cerevisiae* (SC288) i
*Candida albicans* (SC5314), przeprowadzenie kontroli jakości,
normalizacji, wyboru genów zmiennych (HVG), klasteryzacji Leiden oraz
opisanie markerów klastrów.

Wyniki należy interpretować jako analizę eksploracyjną. Klastry i
markery nie stanowią same w sobie dowodu na istnienie odrębnych stanów
fizjologicznych.

## 2. Budowanie i filtrowanie macierzy

Macierze surowe obejmowały 884 736 barcode'ów na próbkę. Dla próbek
exp1s1--exp1s3 przygotowano dwie gałęzie: - `A_common_sc288`: 6420
genów; - `B_full_exp1`: 12 944 geny.

Po filtrowaniu liczba barcode'ów wynosiła:

  Próbka     Barcode'y po filtrowaniu
  -------- --------------------------
  exp1s1                          645
  exp1s2                         1034
  exp1s3                         1535

Macierze zachowały całkowite zliczenia (`integer_counts = True`). W
gałęzi A suma zliczeń wynosiła 451 287 dla exp1s1, 1 158 192 dla exp1s2
oraz 777 440 dla exp1s3. W gałęzi B wartości wynosiły odpowiednio 547
219, 1 336 801 i 870 879.

## 3. Selekcja gatunkowa

Wśród barcode'ów przekazanych do selekcji gatunkowej uzyskano:

  -----------------------------------------------------------------------
  Próbka           Wejściowe      Dominacja      Dominacja     Wykluczone
                   barcode'y          SC288         SC5314  jako mieszane
  ----------- -------------- -------------- -------------- --------------
  exp1s1                 645            466            178              1

  exp1s2                1034            798            224             12

  exp1s3                1535           1244            267             24
  -----------------------------------------------------------------------

Wyniki wskazują, że w badanych próbkach występują barcode'y przypisane
do obu gatunków. W dalszej analizie gatunkowo-specyficznej należy
zachować rozdzielenie SC288 i SC5314.

## 4. Końcowa kontrola jakości i normalizacja

Końcowa kontrola macierzy wykazała brak barcode'ów z zerową sumą zliczeń
w macierzach po filtrowaniu. Mediana liczby wykrytych genów w gałęzi A
wynosiła: - exp1s1: 308; - exp1s2: 505; - exp1s3: 273.

W gałęzi B mediana wynosiła odpowiednio 375, 549,5 i 293.

Walidacja normalizacji v2 zakończyła się statusem PASS dla wszystkich
analizowanych próbek. Maksymalna różnica macierzy po walidacji wynosiła
0, a maksymalna różnica współczynników normalizacyjnych była rzędu
10⁻¹⁴. Dla exp1s1--exp1s3 mianowniki normalizacji pochodziły z pełnej
gałęzi `B_full_exp1_all_genes`.

## 5. Wybór genów zmiennych (HVG)

Porównano po 2000 genów HVG wybranych metodami Python, Seurat i scran.

  ------------------------------------------------------------------------------
  Próbka        Python--Seurat:   Python--scran:   Seurat--scran:    Wspólne dla
                        wspólne          wspólne          wspólne   wszystkich 3
                                                                           metod
  ----------- ----------------- ---------------- ---------------- --------------
  exp1s1                    933             1601              981            834

  exp1s2                    963             1527              979            828

  exp1s3                    887             1635              929            798
  ------------------------------------------------------------------------------

Wspólna część zbiorów wszystkich trzech metod wynosiła od 798 do 834
genów w próbkach exp1s1--exp1s3. Zgodność między metodami była różna, co
wskazuje, że wybór metody HVG wpływa na zestaw genów przekazywany do
dalszej analizy. Nie należy traktować jednej metody jako automatycznie
prawidłowej bez uwzględnienia celu analizy.

## 6. Klasteryzacja Leiden

### 6.1. *Saccharomyces cerevisiae* --- SC288

Podsumowanie rozdzielczości Leiden:

  --------------------------------------------------------------------------
      Resolution         Liczba    Najmniejszy     Największy     Modularity
                       klastrów        klaster        klaster 
  -------------- -------------- -------------- -------------- --------------
             0.2              3            515           1022          0.526

             0.4              4            298           1085          0.541

             0.6              6            169            788          0.596

             0.8              8            224            507          0.608

             1.0              9             92            518          0.595
  --------------------------------------------------------------------------

Dla dalszego opisu markerów wykorzystano wynik obejmujący sześć klastrów
(resolution 0.6).

### 6.2. *Candida albicans* --- SC5314

  --------------------------------------------------------------------------
      Resolution         Liczba    Najmniejszy     Największy     Modularity
                       klastrów        klaster        klaster 
  -------------- -------------- -------------- -------------- --------------
             0.2              1            669            669          0.000

             0.4              2            153            516          0.191

             0.6              3            125            324          0.350

             0.8              5             40            368          0.305

             1.0              6              9            336          0.321
  --------------------------------------------------------------------------

Dla dalszego opisu markerów wykorzystano wynik obejmujący trzy klastry
(resolution 0.6).

## 7. Skład klastrów według próbek

### 7.1. SC5314

  Klaster     exp1s1   exp1s2   exp1s3   Łącznie
  --------- -------- -------- -------- ---------
  0               84      164       76       324
  1               69       56       95       220
  2               25        4       96       125

Klaster 0 jest liczniej reprezentowany przez exp1s2, natomiast klaster 2
przez exp1s3. Skład klastrów nie jest więc równomierny względem próbek.

### 7.2. SC288

  Klaster     exp1s1   exp1s2   exp1s3   Łącznie
  --------- -------- -------- -------- ---------
  0              158      184      446       788
  1               97      162      275       534
  2               76      238      131       445
  3               57       83      175       315
  4               43        8      206       257
  5               35      123       11       169

Występują różnice w udziale próbek, szczególnie w klastrach 4 i 5. Część
sygnału klastrowego może zatem być związana z różnicami między próbkami.

## 8. Markery i interpretacja funkcjonalna

### 8.1. SC5314 --- *Candida albicans*

**Klaster 0 --- metabolizm węgla i składniki ściany komórkowej**

Wśród wysoko położonych markerów znajdują się: - `W5Q_06198` ---
heksokinaza; - `W5Q_03944` --- dekarboksylaza pirogronianowa; -
`W5Q_00418` --- syntetaza acetylo-CoA 2; - `W5Q_00233` --- komponent
syntazy 1,3-β-glukanu FKS1; - `W5Q_05146` --- fosforylaza glikogenu; -
`W5Q_03198` --- dehydrogenaza aldehydu 3-fosfoglicerynowego (GAPDH); -
`W5Q_02562` --- pompa protonowa błony komórkowej.

Ten zestaw wskazuje na powiązanie z metabolizmem węgla i energii oraz
funkcjami związanymi ze ścianą i błoną komórkową. Nie jest to dowód na
aktywację jednego konkretnego szlaku.

**Klaster 1 --- translacja i aparat rybosomalny**

Wśród markerów znajdują się białka rybosomalne 60S i 40S, m.in. L8-B,
S6, L24, S18, S17-B oraz L26-B, a także syntetaza serylowo-tRNA. Profil
jest związany z aparatem translacyjnym i syntezą białek.

**Klaster 2 --- ograniczona interpretacja**

Wśród pokazanych genów `W5Q_03198` (GAPDH) i `W5Q_00806` (czynnik
elongacyjny EF-1α) mają skorygowane wartości p poniżej 0,05. Pozostałe
pokazane pozycje nie osiągają tego progu po korekcji. Na podstawie
dostępnego zestawienia nie należy przypisywać temu klastrowi
jednoznacznego profilu funkcjonalnego.

### 8.2. SC288 --- *Saccharomyces cerevisiae*

**Klaster 0 --- translacja i białka rybosomalne**

Wśród markerów znajdują się `FUN12` (czynnik inicjacji translacji
eIF5B), `RPL24A`, `RPL38`, `RPL41A`, `RPS17B`, `RPL24B` i `RPS31`.
Wskazuje to na profil związany z translacją i aparatem rybosomalnym.

**Klaster 1 --- metabolizm centralny i ściana komórkowa**

Wśród markerów znajdują się `ENO2`, `TDH3`, `CDC19`, `FKS1` i `GAS1`. Są
to geny związane m.in. z glikolizą, metabolizmem pirogronianu i
syntezą/przebudową ściany komórkowej.

**Klaster 2 --- metabolizm aminokwasów, steroli i funkcje
błonowe/cytoszkieletowe**

Wśród markerów znajdują się `TUB2` (β-tubulina), `THR1` (homoserynowa
kinaza), `GLY1` (liaza/aldolaza treoninowa), `ERG13` (syntaza HMG-CoA)
oraz `PMP1` i `PMP2` (proteolipidy ATPazy). Wskazuje to na kilka grup
funkcji, ale nie na jeden jednoznaczny proces.

**Klaster 3 --- przebudowa ściany komórkowej i separacja komórek**

Wśród markerów znajdują się `PRY3`, `CTS1` (chitynaza), `EGT2`, `DSE2`,
`DSE4`, `HSP150` i `DSE1`. Zestaw jest związany z przebudową ściany
komórkowej i procesami separacji komórek.

**Klaster 4 --- geny metabolizmu węglowego, ale małe różnice**

Wśród pokazanych markerów znajdują się `ENO2`, `ADH1`, `CDC19` i `TAR1`.
Mimo istotnych wartości skorygowanych p różnice średniej ekspresji są
małe, a część genów jest wykrywana w bardzo dużym odsetku komórek w obu
grupach. Interpretację tego klastra należy więc ograniczyć.

**Klaster 5 --- translacja i białka rybosomalne**

Wśród markerów znajdują się `RPL29`, `RPS30B`, `RPL41B`, `RPL24B`, a
także `TMA7` i `CGR1`. Profil jest związany przede wszystkim z aparatem
rybosomalnym i translacją.

## 9. Ograniczenia interpretacyjne

1.  Skład klastrów różni się między próbkami, co wskazuje na możliwy
    wpływ efektu próbki.
2.  Klasteryzacja zależy od wybranej rozdzielczości Leiden; liczba
    klastrów zmienia się wraz z resolution.
3.  Adnotacje genów wskazują na znane funkcje produktów genowych, ale
    nie potwierdzają aktywności szlaków w analizowanych komórkach.
4.  Istotność statystyczna markerów nie oznacza automatycznie dużego
    efektu biologicznego. Przykładem jest klaster 4 SC288, gdzie różnice
    średniej ekspresji dla części markerów są niewielkie.
5.  Profile klastrów należy traktować jako hipotezy do dalszej
    walidacji, a nie jako potwierdzone typy lub stany komórkowe.
6.  Różnice między próbkami mogą wpływać zarówno na wybór HVG, jak i na
    klasteryzację oraz listy markerów.

## 10. Wnioski

Dla EXP1 przygotowano i zweryfikowano macierze ekspresji, przeprowadzono
filtrowanie barcode'ów, selekcję gatunkową, kontrolę jakości i walidację
normalizacji. Porównano trzy metody wyboru HVG oraz wykonano
eksploracyjną klasteryzację Leiden osobno dla SC288 i SC5314.

Dla SC5314 uzyskano trzy klastry przy resolution 0.6, a dla SC288 sześć
klastrów. Analiza markerów wskazuje na profile związane m.in. z
translacją, metabolizmem węgla, ścianą komórkową i separacją komórek.
Jednocześnie skład części klastrów jest nierównomierny względem próbek,
a sama adnotacja markerów nie potwierdza aktywności biologicznej
określonych szlaków.

Najbardziej uzasadnionym wynikiem EXP1 jest zestaw zweryfikowanych
macierzy, wyników QC i normalizacji oraz eksploracyjny opis klastrów i
ich markerów z wyraźnie zaznaczonym wpływem potencjalnego efektu próbki.


---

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


---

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



---

# EXP3 – Single-cell RNA-seq analysis

## Dataset
- Samples: exp3s1, exp3s2
- Species: Saccharomyces cerevisiae
- Reference gene set: 6420 genes
- Analysis performed separately for each sample.

## Results

| Metric | exp3s1 | exp3s2 |
|---|---:|---:|
| Cells | 5134 | 6835 |
| Genes | 6420 | 6420 |
| Highly variable genes | 2000 | 2000 |
| Leiden clusters (resolution 0.6) | 6 | 7 |
| Detected positive markers | 168 | 225 |

## Methods
- Existing normalized expression data were reused.
- Highly variable genes were reused.
- Scaling was performed on the 2000 HVGs.
- PCA was calculated using 30 components.
- UMAP was calculated using the first 20 PCs.
- Leiden clustering was performed at resolution 0.6.
- Positive cluster markers were identified using FindAllMarkers.

## Output files
- exp3s1_Seurat_final.rds
- exp3s2_Seurat_final.rds
- exp3s1_PCA_coordinates.csv
- exp3s2_PCA_coordinates.csv
- exp3s1_UMAP_coordinates.csv
- exp3s2_UMAP_coordinates.csv
- exp3s1_clusters.csv
- exp3s2_clusters.csv
- exp3s1_markers.csv
- exp3s2_markers.csv
- exp3s1_UMAP_clusters.png
- exp3s2_UMAP_clusters.png

## Limitations
- The mapping of exp3s1 and exp3s2 to the reported sampling time points has not been established.
- Samples were analyzed separately.
- Cluster identities require biological interpretation and should not be assigned based only on clustering.
- The number of detected markers does not by itself establish biological significance.

## Status
PCA, UMAP, Leiden clustering and marker detection completed for both samples.

## PCA variance and dimensionality assessment

PCA was calculated using 30 components based on 2000 scaled highly
variable genes.

The variance calculation in script 82 used the total variance of the
scaled feature matrix as the denominator.

| Metric | exp3s1 | exp3s2 |
|---|---:|---:|
| Total variance of scaled features | 1357.896 | 1357.015 |
| Cumulative variance explained by first 10 PCs | 5.59% | 5.13% |

Elbow plots and PCA variance outputs were generated to support
dimensionality assessment. UMAP and clustering used the first 20 PCs.

## Clustering resolution comparison

Cluster numbers were compared at resolutions 0.4, 0.6 and 0.8.

| Resolution | exp3s1 clusters | exp3s2 clusters |
|---|---:|---:|
| 0.4 | 5 | 6 |
| 0.6 | 6 | 7 |
| 0.8 | 7 | 9 |

Resolution 0.6 was retained for the main analysis.
This comparison assesses sensitivity to resolution but does not
constitute a formal cluster stability analysis.

## Significant marker genes

After filtering positive markers using adjusted p-value < 0.05:

| Metric | exp3s1 | exp3s2 |
|---|---:|---:|
| Significant positive markers | 135 | 198 |
| Top marker records annotated | 28/29 | 34/35 |

Marker annotations were obtained from NCBI RefSeq CDS records for
Saccharomyces cerevisiae S288C (GCF_000146045.2).

The marker interpretation is documented separately in
EXP3_BIOLOGICAL_INTERPRETATION.md.

## Additional output files

- exp3s1_PCA_variance.csv
- exp3s2_PCA_variance.csv
- exp3s1_ElbowPlot.png
- exp3s2_ElbowPlot.png
- exp3s1_resolution_comparison.csv
- exp3s2_resolution_comparison.csv
- exp3s1_top5_markers.csv
- exp3s2_top5_markers.csv
- exp3s1_top5_markers_annotated.tsv
- exp3s2_top5_markers_annotated.tsv
- exp3s1_annotation_summary.tsv
- exp3s2_annotation_summary.tsv
- EXP3_BIOLOGICAL_INTERPRETATION.md

## Updated status

PCA, UMAP, clustering, resolution comparison, marker detection,
FDR filtering, marker annotation and cautious functional interpretation
were completed for both EXP3 samples.

Formal cluster stability testing was not performed for EXP3.
Sampling-time assignment to individual samples remains unresolved.

## Marker heatmaps – uzupełnienie

Generated heatmaps using the top significant positive markers
(FDR < 0.05), with up to five markers per cluster.

| Sample | Significant markers selected | Genes present in scale.data |
|---|---:|---:|
| exp3s1 | 29 | 26 |
| exp3s2 | 35 | 31 |

Markers absent from the scaled expression matrix were excluded
from visualization.

Output files:
- exp3s1_marker_heatmap.png
- exp3s2_marker_heatmap.png
- exp3s1_heatmap_markers.csv
- exp3s2_heatmap_markers.csv

## Cluster stability analysis – Adjusted Rand Index

Cluster stability was assessed by comparing Leiden assignments
at resolutions 0.4, 0.6 and 0.8 using the Adjusted Rand Index (ARI).

### exp3s1

| Resolution comparison | ARI |
|---|---:|
| 0.4 vs 0.6 | 0.704 |
| 0.4 vs 0.8 | 0.619 |
| 0.6 vs 0.8 | 0.863 |

### exp3s2

| Resolution comparison | ARI |
|---|---:|
| 0.4 vs 0.6 | 0.612 |
| 0.4 vs 0.8 | 0.523 |
| 0.6 vs 0.8 | 0.770 |

The highest agreement was observed between resolutions 0.6 and 0.8
in both samples. Resolution 0.6 was retained as a compromise
between cluster granularity and consistency.

ARI measures agreement between cluster assignments and does not
establish biological validity of the clusters.

Output files:
- exp3s1_ARI_matrix.csv
- exp3s2_ARI_matrix.csv
- exp3s1_ARI_pairwise.csv
- exp3s2_ARI_pairwise.csv
- EXP3_cluster_stability_ARI_summary.csv

## Stage 7 – gene signatures and transcriptomic profiles

Gene signatures were generated from annotated positive cluster markers
with adjusted p-value < 0.05.

- exp3s1: 6 cluster signatures.
- exp3s2: 7 cluster signatures.
- Total: 13 cluster-associated gene signatures.

The signatures contain 4–5 genes per cluster and include functional
descriptions based on NCBI RefSeq annotation.

The profiles represent cluster-associated transcriptional patterns,
not definitive cell identities or experimentally validated cell states.

Files:
- EXP3_gene_signatures.tsv
- EXP3_gene_signatures.md



---

# EXP3 – Biological interpretation of marker genes

## Reference and annotation
Marker genes were annotated using NCBI RefSeq CDS records for
Saccharomyces cerevisiae S288C (GCF_000146045.2).
Of 29 marker records in exp3s1, 28 had annotations.
Of 35 marker records in exp3s2, 34 had annotations.

The interpretation is based on the top significant marker genes
identified for each cluster. It does not establish definitive cell
types or physiological states.

## exp3s1 – six clusters

| Cluster | Representative markers | Functional interpretation |
|---|---|---|
| 1 | RPL29, RPL11B, RPS30B, RPL40A | Ribosomal proteins and protein synthesis |
| 2 | SHM2, MET6, ADE17, GCV2 | Glycine, serine, methionine and purine metabolism |
| 3 | CDC19, CCW12, TAR1, SCR1 | Pyruvate metabolism and cellular components; non-coding RNA markers require cautious interpretation |
| 4 | HHF1, HTB2, HHF2, HHT2, FKS1 | Histones, chromatin and cell wall |
| 5 | CTS1, EGT2, DSE4, PRY3, SCW11 | Cell wall remodeling and cell separation |
| 6 | TDH1, HSP26, ADH4, LYS9, LYS1 | Energy metabolism, stress response and lysine metabolism |

## exp3s2 – seven clusters

| Cluster | Representative markers | Functional interpretation |
|---|---|---|
| 1 | RPS30B, RPL29, RPL40A, RPL37A, RPL41A | Ribosomal proteins and protein synthesis |
| 2 | CDC19, TAR1, SCR1, SED1, CCW12 | Pyruvate metabolism and cell wall-associated components |
| 3 | ADH1, HHT2, HTB2, HHF1, SIM1 | Alcohol metabolism and chromatin-associated proteins |
| 4 | EGT2, CTS1, PIR1, DSE4, HSP150 | Cell wall remodeling and stress-associated proteins |
| 5 | MET6, GCV2, PGM2, SHM2, ADE17 | Amino acid, carbon and nucleotide metabolism |
| 6 | LYS9, LYS20, ADH4, TDH1, LYS1 | Lysine biosynthesis and energy metabolism |
| 7 | RNR1, HO, CLN2, SVS1, PRY2 | DNA synthesis, cell-cycle regulation and cell wall-associated processes |

## Cross-sample observations

- Ribosomal protein markers occur in cluster 1 of both samples.
- Cell wall remodeling and cell separation markers recur in both samples.
- Glycine/serine/methionine and purine metabolism markers occur in both samples, although assigned to different clusters.
- Energy metabolism and lysine-associated markers are represented in both samples.
- Histone-associated markers are prominent in both samples.

## Limitations

- Functional descriptions are based on marker annotations and do not prove
  a specific physiological state or cell identity.
- Cluster numbers are sample-specific and should not be equated directly
  between exp3s1 and exp3s2.
- The analysis uses the top significant markers, not a complete functional
  enrichment analysis.
- SCR1 is not annotated in the local CDS protein FASTA and requires a
  separate non-coding RNA annotation source.
- EXP3 sampling-time mapping to individual samples has not been established.
- Differences in cluster composition may reflect biological or technical
  variation.

## Conclusion

EXP3 shows recurring transcriptional patterns associated with ribosomal
function, cell wall remodeling, amino acid and nucleotide metabolism,
energy metabolism, and chromatin-associated processes. These patterns
provide a cautious functional characterization of the identified clusters.
