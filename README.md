# Wlot powietrza zamiast reflektora: BMW E46 coupe przedlift

*Parametric 3D-printable air intake replacing the left headlight of a pre-facelift BMW E46 coupe, with a 70 mm hose outlet. Docs in Polish.*

![Wlot na skanie auta](img/okladka.png)

Wlot w miejsce lewego przedniego reflektora, z wyjściem na rurę fi 70. Dopasowany do skanu 3D auta, dzielony na dwie części pod drukarkę ze stołem 256 × 256 mm, z uchwytami przykręcanymi na wtopki M4.

> **Prototyp.** Nie był jeszcze drukowany ani przymierzany do auta. Zastępuje reflektor, więc przed jazdą po drogach publicznych sprawdź przepisy o oświetleniu. Przepływ policzono z pola przekrojów, bez symulacji i testów.

## Co gdzie jest

| Folder | Zawartość |
|---|---|
| `druk_stl` | 5 plików do druku, w milimetrach |
| `model` | `wlot_D1.blend` (model i skan okolicy lampy) oraz `wczesniejsze_warianty.blend` |
| `generator` | przeliczanie modelu z parametrów, start: `BUDUJ.bat` (Windows) |
| `rysunki_2d` | szkice kształtów i skrypty, które je rysują |

## Dane wlotu

| Parametr | Wartość |
|---|---|
| Otwór na rysunku | 234 × 79 mm, ok. 146 cm² |
| Króciec | fi 70 zewnątrz, fi 66 wewnątrz |
| Najmniejszy przekrój tunelu | 34,2 cm², równy rurze |
| Ścianka | ok. 3 mm, przy końcu rury 2 mm |
| Siatka modelu | same quady, modyfikator Subsurf |
| Program | Blender 4.5 |

![Rysunek z wymiarami](rysunki_2d/04_dysza_final.png)

## Druk

Drukarka: Bambu Lab P1S, stół 256 × 256 mm. Pliki są w milimetrach i leżą już na stole.

| Plik | Wymiary (mm) | Objętość | Sztuk |
|---|---|---|---|
| `D1_czesc_A_grill.stl` | 233 × 177 × 121 | 135 cm³ | 1 |
| `D1_czesc_B_rura.stl` | 205 × 220 × 121 | 185 cm³ | 1 |
| `D1_ramie_A.stl` | 46 × 132 × 32 | 21 cm³ | 1 |
| `D1_ramie_B.stl` | 47 × 105 × 48 | 16 cm³ | 1 |
| `D1_stopka.stl` | 32 × 16 × 16 | 7 cm³ | 1 |

- **Materiał:** ASA lub ABS. PLA zmięknie przy silniku.
- **Podpory:** potrzebne przy częściach A i B. Nie stawiaj ich na widocznym licu.
- **Ramiona:** drukuj na boku, tak jak leżą w pliku, bo wtedy nie pękną wzdłuż warstw.
- **Część A:** jeśli slicer ostrzeże o siatce, wybierz naprawę. W zakładce są nałożenia do 0,4 mm, niewidoczne po sklejeniu.

![Części A i B, widok od tyłu](img/czesci.png)

## Montaż

**Potrzebne:** 6 mosiężnych wtopek M4 o długości do 8 mm, 6 śrub M4×12 z łbem do fi 8 (do stopki imbusowe), klej do ASA/ABS, guma ok. 2 mm.

1. Wtop wtopki w 6 otworów z tyłu lampy. Otwory mają fi 5,6 mm i 9,5 mm głębokości. Najpierw sprawdź, jaki otwór zaleca producent Twoich wtopek.
2. Sklej części A i B. Część A ma z tyłu zakładkę 11 mm z luzem ok. 0,4 mm na klej.
3. Zaszpachluj linię klejenia i przeszlifuj lico.
4. Przykręć ramiona i stopkę. Otwory w ramionach są podłużne (4,6 × 7,6 mm przy lampie, 6,8 × 11,8 mm przy pasie), więc lampę ustawisz w aucie.
5. Pod stopkę podłóż gumę. Między nią a blachą zostaje ok. 2 mm.
6. Kierunkowskaz zostaje oryginalny. Ukryta zaślepka `D1_DYSZA_kierunkowskaz` jest w modelu.

![Uchwyty od tyłu: pomarańczowe gniazda są częścią lampy, zielone części są przykręcane](img/tyl.png)

## Do sprawdzenia przed drukiem

- **Maska:** nie ma jej w skanie. Luz nad ramionami trzeba zmierzyć w aucie.
- **Śruby do pasa:** ich średnicy nie dało się pewnie odczytać ze skanu.
- **Gniazdo od strony grilla:** jest w pasie, ale w skanie lampy nie ma przy nim uszka. Sprawdź, czy gniazdo jest wolne.
- **Kierunkowskaz:** sprawdź, na czym się trzyma po wyjęciu lampy. Model nie ma na niego zaczepu.
- **Przepływ:** policzony z pola przekrojów. Nie było symulacji ani testów.

## Edycja w Blenderze

Wlot jest w kolekcji `WLOT_D1`, a skan w `SKAN_OKOLICA`. Skan jest przycięty do okolicy lampy i ma zmniejszoną liczbę ścian. Skan samej lampy (`lampalewa`) jest ukryty i leży ok. 5 mm głębiej niż lampa zamontowana w aucie. Po ręcznej zmianie siatki wyeksportuj STL samodzielnie, bo generator liczy model od nowa z parametrów.

## Zmiana wymiarów generatorem

1. Zrób kopię `generator\dane\parametry.json`.
2. Zmień wartości w Notatniku.
3. Uruchom `BUDUJ.bat`. Pliki do druku trafią do `generator\wynik`, a model do `generator\dane\D1_M4.blend`.
4. Przeczytaj kontrolę na końcu. Skrypt sprawdza szczelność, samoprzecięcia i kolizje ze skanem.

| Parametr | Teraz | Znaczenie |
|---|---|---|
| `wtopka_fi_mm` | 5,6 | średnica otworu na wtopkę |
| `wtopka_glebokosc_mm` | 9,5 | głębokość otworu; głębszy może przebić blok |
| `luz_kleju_mm` | 0,4 | luz w zakładce między A i B |
| `ciecie_u` | -0,905 | miejsce podziału na A i B, w metrach |
| `dm` | 0,018 | głębokość zagłębienia panelu, w metrach |
| `lip` | 0,015 | szerokość zaokrąglenia krawędzi otworu, w metrach |
| `cha` | 0,015 | głębokość kanału, w metrach |
| `chw` | 0,021 | szerokość kanału (zanik na boki), w metrach |
| `gap` | 0,0008 | odsunięcie od krawędzi lampy, w metrach |
| `ex` | 0,562 | położenie króćca w poprzek auta, w metrach |
| `poly`, `ch` | punkty | kształt otworu i przebieg kanału |
| `rad` | 2 | wygładzenie narożników otworu, w mm |
| `sm`, `kb`, `un`, `rd`, `lg`, `th` | – | wygładzanie tunelu; zmieniaj ostrożnie |

Nie zmieniaj `name`. Pól `crease`, `l0`, `l1`, `relax` i `fins` ten model nie używa. Liczby zapisuj z kropką, np. `5.7`.

**Czego nie ma w parametrach:** średnica rury jest wpisana w `skrypty\1_lampa.py` jako promienie `.0330` (wewnątrz) i `.0350` (zewnątrz), w metrach. Wymiary uchwytów są w `skrypty\2_uchwyty.py`.

**Nowy kształt z rysunku:** popraw `obrys.py` lub `miks.py` w `rysunki_2d\skrypty`, a potem uruchom tam `python eksport.py`. Zapisze kształt do generatora. Potrzebny jest Python z pakietami numpy, scipy, shapely, matplotlib i pillow.

**Układ współrzędnych:** metry, Z w górę, przód auta w stronę −Y, lewa strona auta to +X. Oś `u` biegnie wzdłuż lampy, od grilla do błotnika, pod kątem 40° do osi X.

**Kolejność skryptów:** `0_skany` (wyciąga skany z modelu) → `1_lampa` → `2_uchwyty` → `3_podzial` → `4_naprawa` → `5_eksport`. Plik `klosz.npz` zawiera kształt klosza odczytany ze skanu, a `poza.npz` pozycję lampy w aucie.

## Wcześniejsze warianty

Plik `wczesniejsze_warianty.blend` zawiera kształty W1–W9 i V1–V5. Są tylko do podglądu: nie drukuj ich, bo wersje W6–W9 i V1–V5 mają błędny kontur przy kierunkowskazie.

![Warianty V1–V5](rysunki_2d/06_warianty_3d.png)

## Autor i prawa

Autor: **anonimov94**. Wszelkie prawa zastrzeżone. Projekt nie ma otwartej licencji, więc na używanie, przerabianie i rozpowszechnianie potrzebna jest zgoda autora.

Projekt prywatny, niezwiązany z BMW AG.
