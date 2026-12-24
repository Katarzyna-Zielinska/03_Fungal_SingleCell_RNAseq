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
