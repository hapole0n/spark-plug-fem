[English](README.md) | Polski

# spark-plug-fem

![Świeca zapłonowa w przekroju nagrzewa się od niebieskiego do żółtego, obok temperatura czubka ceramiki rośnie od 20 C do zakresu, w którym wypala się sadza](docs/assets/banner.webp)

[![CI](https://github.com/hapole0n/spark-plug-fem/actions/workflows/ci.yml/badge.svg)](https://github.com/hapole0n/spark-plug-fem/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-000080)](LICENSE)
![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-008080)

Świeca zapłonowa policzona w Pythonie metodą elementów skończonych: napięcie w jej wnętrzu, napięcie potrzebne do iskry i temperatura czubka ceramiki. Przy pełnym obciążeniu czubek przekracza 500 C po 6,4 s i dochodzi do 654 C. Przerwa 1 mm wymaga 15,0 kV w chwili zapłonu.

**Niczego nie zmierzono.** Wymiary są typowe dla świecy z gwintem M14, dane materiałów to typowe wartości z podręczników, a temperatura gazu i wymiana ciepła z gazem są założone ([wszystkie wartości](notes/values.md), po angielsku). Program jest sprawdzony na wzorach, z biblioteką scikit-fem i z obliczeniem w Ansysie.

Projekt zaczął się w czerwcu 2026 jako zadanie w Ansys Maxwell. W sprawozdaniu nazwałem obiekt świecą żarową. Gdy ponownie zajrzałem do pliku projektu, znalazłem w nim części Spark_plug, Center_Electrode i Resistor. Od początku była to świeca zapłonowa, więc i to repozytorium jest o świecy zapłonowej.

![Świeca z wyciętą ćwiartką i nazwami części](docs/assets/parts.png)

Podpisy na rysunku, od lewej: zacisk, izolator ceramiczny, stalowy korpus, miejsce osadzenia ceramiki, stożek izolatora, a na dole szkliwo z rezystorem, elektroda z rdzeniem miedzianym, przerwa i elektroda masowa.

## Gdzie w czerwcu kończyło się 12 V

![Dwa przekroje świecy: w górnym napięcie kończy się przed elektrodą środkową, w dolnym dochodzi do przerwy](docs/assets/voltage.webp)

Mapa z czerwca pokazuje mniej niż 0,4 V na końcu, na którym powinna przeskoczyć iskra. Przyczyna jest w pliku projektu. Cała elektroda środkowa, o długości 56 mm, miała przypisany materiał Ceramic5. Program traktuje go jak izolator, dlatego 12 V kończyło się na pręcie przed elektrodą. Górna część filmu przenosi materiały z czerwca do świecy z tego repozytorium: na czubku elektrody zostaje 0,07 V. W dolnej części elektroda przewodzi.

Ceramic5 to według biblioteki Ansysa magnes trwały. Miał go też izolator, i to z przenikalnością względną 1. Tlenek glinu ma około 9,5. Z tą wartością pojemność świecy rośnie z 2,6 do 15,7 pF.

![Napięcie obok świecy z obu obliczeń](docs/assets/june.png)

Żeby porównać oba programy, mapa z czerwca została policzona jeszcze raz, z głównymi wymiarami, materiałami i napięciami z pliku projektu. Obok świecy, gdzie da się odczytać rysunek ze sprawozdania, różnica wynosi 0,24 i 0,21 V (wartość skuteczna) przy 12 V. Niczego nie dopasowywano. Legenda Ansysa sięga od -0,038 do 12,066 V. Tutaj napięcie zostaje między 0 a 12 V, bo poza zakres napięć elektrod wyjść nie może.

Ustawienia, części i liczby z czerwca opisuje [notes/2026-06-ansys.md](notes/2026-06-ansys.md) (po angielsku).

## Napięcie potrzebne do iskry

![Dwie świece pod tym samym rosnącym napięciem, iskra pojawia się najpierw w wąskiej przerwie](docs/assets/gap.webp)

12 V to 1200 razy za mało na iskrę. Cewka musi dostarczyć kilowolty, i to coraz więcej, gdy elektroda się wypala, a przerwa rośnie. Dla chwili zapłonu przyjęto 10 bar i 600 K, czyli gaz 4,9 razy gęstszy od powietrza na stole.

| Przerwa | Na stole, 1 bar | W chwili zapłonu | Pole na krawędzi elektrody |
|---:|---:|---:|---:|
| 0,7 mm | 3,5 kV | 11,8 kV | 1,9 raza |
| 0,9 mm | 4,2 kV | 14,1 kV | 2,1 raza |
| 1,0 mm | 4,5 kV | 15,0 kV | 2,2 raza |
| 1,1 mm | 4,8 kV | 15,9 kV | 2,3 raza |
| 1,3 mm | 5,3 kV | 17,4 kV | 2,5 raza |
| 1,5 mm | 5,8 kV | 18,7 kV | 2,8 raza |

Ostatnia kolumna odnosi się do pola w środku przerwy. Zużyta świeca z przerwą 1,3 mm i krawędzią zaokrągloną do 0,4 mm wymaga 19,4 kV, o 29 % więcej niż nowa z przerwą 1 mm.

![Napięcie potrzebne do iskry w zależności od przerwy](docs/assets/spark.png)

### Jak program znajduje to napięcie

W silnym polu elektron wybija z gazu kolejne elektrony. Iskra przeskakuje, gdy jedna lawina urośnie do około exp(9,15), czyli mniej więcej 9400 elektronów, zanim dotrze na drugą stronę. Metoda elementów skończonych daje pole dla 1 kV. Potem program prowadzi przez przerwę pięć linii pola: jedną ze środka elektrody i cztery z jej zaokrąglonej krawędzi. Na każdej sumuje przyrost lawiny i szuka napięcia, przy którym suma osiąga 9,15. Decyduje linia z najniższym napięciem.

Na krawędzi pole jest 2,2 razy większe niż w środku, ale 0,2 mm dalej nie jest już silniejsze (1,0 raza). Dlatego ostra krawędź obniża napięcie o 7 %, a nie o połowę.

Dla płaskich płyt odległych o 1 mm ta sama reguła daje na stole 4,6 kV. Wzór dopasowany do zmierzonych napięć daje 4,3 kV. W gęstym gazie silnika różnica między nimi wynosi 2 %.

## Ciepło w stożku izolatora

![Trzy świece ze stożkami 8, 14 i 18 mm nagrzewają się, najkrótszy zostaje poniżej 500 C](docs/assets/noses.webp)

Stożek to część ceramiki, która stoi w gorącym gazie. Ciepło oddaje do korpusu dopiero w miejscu, w którym jest osadzony, więc dłuższy stożek jest gorętszy. Poniżej około 500 C zostaje na nim sadza, która odprowadza napięcie. Powyżej około 850 C zapala on paliwo przed iskrą. Dlatego świece mają różne stożki, a wartość cieplna w oznaczeniu mówi, z którym mamy do czynienia.

![Temperatura czubka w zależności od długości stożka dla trzech obciążeń](docs/assets/nose.png)

| Stożek, pełne obciążenie | Temperatura końcowa | 500 C po czasie |
|---:|---:|---:|
| 8 mm | 477 C | nigdy |
| 14 mm | 654 C | 6,4 s |
| 18 mm | 737 C | 5,6 s |

Dla pełnego obciążenia przyjęto gaz o temperaturze 1050 C, który oddaje 550 W/(m2 K), i głowicę o temperaturze 120 C. Przy częściowym obciążeniu żaden stożek nie osiąga w tym modelu 500 C, a ten o długości 14 mm dochodzi do 373 C. Liczy się też miedź w elektrodzie: bez niej czubek świecy ze stożkiem 14 mm miałby 781 C zamiast 654 C.

Te temperatury zależą od założeń. Gdy jedna wartość zmieni się o jedną piątą, wynik 654 C przesuwa się o:

| Założenie | -20 % | +20 % |
|---|---:|---:|
| temperatura gazu | -125 K | +123 K |
| wymiana ciepła z gazem | -62 K | +49 K |
| przewodność cieplna ceramiki | +23 K | -20 K |
| temperatura głowicy | -12 K | +12 K |
| wymiana ciepła przy osadzeniu | -4 K | +4 K |
| styk z głowicą | +2 K | -2 K |
| emisyjność | +4 K | -4 K |

## Czy program liczy dobrze

![Błąd w zależności od wielkości trójkątów oraz cztery wyniki świecy na coraz gęstszych siatkach](docs/assets/convergence.png)

- Dwie warstwy między współosiowymi walcami: błąd maleje z kwadratem boku trójkąta, aż do 0,00004 V na 1 V.
- Pręt ogrzewany i pręt stygnący: porównanie ze wzorami, w drugim przypadku z funkcjami Bessela.
- scikit-fem buduje na siatce świecy te same macierze, różnica jest mniejsza niż 1e-12.
- Ciepło, które wchodzi od strony gazu, wychodzi do głowicy i powietrza. Energia pola równa się C U^2 / 2. Pole zsumowane wzdłuż każdej linii daje z powrotem napięcie między elektrodami.
- Między zwykłą a najgęstszą siatką pojemność zmienia się o 0,8 %, napięcie iskry o 0,2 %, a temperatura o 0,1 %.

```mermaid
flowchart LR
    G[geometry.py: obrys świecy] --> M[mesh.py: trójkąty]
    M --> F[fem.py: macierze z czynnikiem 2 pi r]
    F --> E[electric.py: napięcie, pojemność, linie pola]
    F --> H[heat.py: temperatura w czasie]
    E --> B[breakdown.py: napięcie iskry]
    J[mapa z czerwca 2026] --> C[june.py: porównanie]
    F --> C
```

Trójkąty tworzy mały generator siatki z tego pakietu: punkty na wszystkich liniach, wewnątrz drzewo czwórkowe, kilka kroków wygładzania, a potem triangulacja z biblioteki scipy. Na końcu program sprawdza, czy każda granica materiału składa się z boków trójkątów.

## Co poszło źle i co zmieniłem

| Gdzie | Błąd | Teraz |
|---|---|---|
| sprawozdanie, czerwiec | świeca zapłonowa nazwana żarową | właściwa nazwa |
| model w Ansysie, czerwiec | elektroda środkowa nie przewodziła, w przerwie nie było napięcia | stop niklu z rdzeniem miedzianym |
| model w Ansysie, czerwiec | izolator z materiału magnesu o przenikalności 1 | tlenek glinu z wartością 9,5 |
| sprawozdanie, czerwiec | w tekście zacisk z miedzi, w pliku z aluminium, o Ceramic5 ani słowa | tabela w `data/` podaje to, co jest w pliku |
| pole przy elektrodzie | średnia z trójkątów jest przy metalu za mała, na gęstszych siatkach napięcie iskry spadało z 15,4 do 15,0 kV | prosta dopasowana do dwóch pierścieni trójkątów, 15,0 i 15,0 kV |
| elektroda masowa | ścięte krawędzie: pole w ich narożach rosło z każdą gęstszą siatką | krawędzie zaokrąglone promieniem 0,2 mm |
| prawo Paschena | stałe z podręcznika dotyczą silniejszych pól i w gęstym gazie dają o 17 % za dużo | wzór lawinowy, prawo Paschena zostaje na wykresie do kontroli |

## Uruchomienie

```bash
git clone https://github.com/hapole0n/spark-plug-fem
cd spark-plug-fem
python3 -m venv .venv && . .venv/bin/activate
pip install -e ".[test,plots]"
sparkfem spark --gap 1.1 --edge 0.2
sparkfem heat --nose 12 --load full --seconds 30
sparkfem june
pytest
```

`sparkfem results` liczy w kilka minut wszystkie liczby z tej strony i zapisuje je w [results.json](results.json). `python tools/films.py` rysuje obrazy. Filmy są też w [wydaniu](https://github.com/hapole0n/spark-plug-fem/releases/tag/v1.0.0) jako mp4. [notebooks/spark_plug.ipynb](notebooks/spark_plug.ipynb) prowadzi przez obliczenia krok po kroku.

```python
from sparkfem import Plug
from sparkfem.breakdown import density
from sparkfem.electric import Gap
from sparkfem.heat import Heat

print(Gap(Plug(gap=1.1)).spark(density(10, 600)).kv)
heat = Heat(Plug(nose=12))
print(heat.steady()[heat.nose])
```

## Struktura

```text
src/sparkfem  mesh, geometry, fem, electric, breakdown, heat, materials, june, verify, experiments, cli
tests         53 testów: pola części, wzory, scikit-fem, bilanse, przebicie, mapa z czerwca, liczby z tej strony
notes, data   obliczenie w Ansysie z czerwca 2026 jako tekst i tabele, wszystkie założone wartości
tools         widok w przekroju, filmy, wykresy, styl okien
```

## Ograniczenia

- Model jest obrotowy. Zagięta elektroda masowa jest w obliczeniu pola krążkiem, a w obliczeniu ciepła jej brakuje. Gwint, sześciokąt i zagięta elektroda na obrazach są tylko narysowane. Iskry też.
- Gaz ma jedną średnią temperaturę i jeden średni współczynnik wymiany ciepła na cały cykl silnika. Prawdziwy czubek lekko zmienia temperaturę przy każdym spalaniu.
- Głowica od początku ma temperaturę końcową. W zimnym silniku ona też się dopiero nagrzewa.
- Między ceramiką, uszczelką i korpusem nie ma oporu cieplnego styku. Prawdziwy stożek jest pewnie gorętszy.
- Napięcie iskry dotyczy suchego powietrza bez paliwa, wolno rosnącego napięcia i czystych elektrod. Cewka musi mieć zapas. 10 bar i 600 K to jeden punkt pracy: biegunowość, gorące elektrody i turbulencja są pominięte, a silnik doładowany potrzebuje wyższego napięcia, bo gaz jest gęstszy.
- Przy częściowym obciążeniu stożek 14 mm ma w modelu 373 C, a najdłuższy 445 C, czyli mniej niż temperatura wypalania sadzy. Prawdziwe świece zwykle się wtedy oczyszczają, więc przyjęte częściowe obciążenie jest prawdopodobnie za zimne.
- Mapa z czerwca jest odczytana z kolorów rysunku. Jeden kolor legendy obejmuje 1,4 V, więc część różnicy bierze się z odczytu.

## O projekcie

Przedmiot: Modelowanie i symulacja komputerowa urządzeń elektrycznych, studia magisterskie, Politechnika Lubelska. Obliczenie w Ansysie jest z czerwca 2026. Sprawozdania i pliku projektu tu nie ma, bo zawierają nazwisko, którego nie publikuję, i model CAD podpisany przez inną osobę. Z tego modelu odczytano około 25 zaokrąglonych wymiarów części metalowych w `june.py` i położenie części w `data/june_setup.csv`. Samej geometrii tu nie ma. Wszystko w tym repozytorium powstało w grudniu 2026.

Kod jest na licencji [MIT](LICENSE), czcionki w `tools/style/fonts` na licencji SIL Open Font License.

Oleh Kropyva, mail@kropyva.com
