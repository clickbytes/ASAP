# B0 · Czy informacja z kolejnego pasma zależy od galaktyki?

Plan lokalny utrwalony przed otwarciem wartości FITS, trenowaniem i oceną. Znane wcześniej były schemat i selekcja katalogu, publikacja o przewidywaniu metaliczności z fotometrii oraz kalibracja O3N2. Ten plik nie jest zewnętrzną prerejestracją. Jest osobnym pilotem powiązanym z ASAP 9de1e13.

## Hipoteza i zastosowanie

Mamy tanie dane o galaktykach i znany wcześniej redshift. Przy budżecie jednego dodatkowego pasma dla jednej czwartej obiektów można przewidzieć, dla których galaktyk i którego pasma warto dokupić obserwację. Nagrodą jest zmniejszenie błędu kwadratowego etykiety gazowego tlenu. To pojedyncza decyzja warunkowa z opcją pominięcia obiektu, możliwa do zbadania bez głębokiego RL. Obserwacje w archiwum są kompletne; kupowanie pasma jest symulacją decyzji na prawdziwych danych.

## Dane i cel

Dwie części SDSSspecgalsDR8 z astroML-data w commicie 869ca28294159d4c6302c1e63b9402bd54abf29f. Klasa galSpec BPT = 1, wszystkie cztery linie ([O III] 5007, Hβ, [N II] 6584, Hα) z S/N ≥ 3 i dodatnim błędem. O3N2 = log10(([O III]/Hβ)/([N II]/Hα)). Etykieta Y = 8,533 − 0,214 × O3N2 w dziedzinie −1,1 < O3N2 < 1,7 według Marino i in. Jest to wskaźnik z widma w aperturze, a jego błąd kalibracji jest odrębny od błędu przewidywania wskaźnika. Nie znamy rzeczywistej obfitości niezależnie od tej kalibracji. Linia celu, inne linie, masa, SFR, D4000 i parametry dopasowania widma nie są danymi wejściowymi. Wyjątkiem ze spektroskopii jest znany wcześniej redshift. Jednostką jest unikalny objID, przy duplikatach pierwsze widmo w kolejności MJD, plate, fiberID. Wszystkie pasma i błędy fotometryczne muszą być skończone, fizycznie użyteczne; wszystkie metody na tej samej próbie.

## Koszt i informacje

Na starcie dostępne są z, jasność r, kolor g−r, błędy fotometrii g i r, ekstynkcja pierwszoplanowa w r oraz promienie r50 i r90 z obrazu r. Można odsłonić jedno z pasm u, i lub Z fotometryczne (pasmo i jego błąd), lub zakończyć. Pasmo ma koszt 1. Na głównej próbie każdy oceniany plan z budżetem dostaje dokładnie floor(N/4) odczytów. W fizycznym teleskopie koszty, widoczność i czas przełączeń mogą być różne.

## Podział i porównania

Obszar główny: 0,02 < z < 0,12. Przesunięty zakres: 0,12 ≤ z < 0,22. Plate jest jednostką podziału i bootstrapu. Deterministyczny hash z solą ASAP-B0-v1 dzieli płyty na 50% do dopasowania predyktorów, 20% do nauki wartości akcji, 10% do wyboru pasma, prostych reguł i kalibracji, 20% do testu. Dla wysokiego z oceniamy wyłącznie płyty testowe. Żadna etykieta testowa nie wpływa na trening lub wybór. Wymaga się co najmniej 1000 galaktyk i 20 płyt w głównym teście.

1. Dopasować regresory gradientowe z tą samą rodziną ustawień dla danych początkowych i każdego dodatkowego pasma. Estymator wartości akcji uczy się przewidywać sparowaną poprawę błędu z obiektów z odrębnych płyt. Ranking na podstawie najlepszego przewidywanego zysku decyduje o alokacji. Procedura potrzebuje wyłącznie początkowych cech, aby wybrać obiekt i pasmo.
2. Główna kontrola: najlepsze globalne pasmo wybrane w walidacji, zamawiane dla losowych 25% galaktyk niezależnie od ich pomiarów. Raportować oczekiwany błąd tej randomizacji przy dokładnie takim samym budżecie. Mocniejsza kontrola: najlepsza na walidacji prosta reguła (najbardziej niebieskie/czerwone, najjaśniejsze/najsłabsze r, najniższe/najwyższe z albo najwyższy przewidywany błąd początkowy; jedno pasmo). Podać też brak zakupu i dostęp do wszystkich pasm.
3. Dla samego B0 porównać populację globalną, tylko z, tanie dane fotometryczne bez z i te same dane z z. Zysk z z mierzy warunkową predykcję w tym zbiorze. W próbie ograniczonej jasnością zależność może wynikać z odległości, apertury i selekcji.
4. Metryka główna: względna redukcja MSE na wszystkich galaktykach przy budżecie 25%, oraz wyniki RMSE w dex. Przedziały 95% z 2000 sparowanych losowań płyt. Dla prognoz także pokrycie i szerokość przedziału 90% skalibrowanego na walidacji, osobno według z i dla obiektów wybranych. Dodatkowo pokazać wyniki przy budżetach 10% i 50% oraz na wysokim z jako diagnostykę.
5. Kryterium wartego kontynuacji kierunku adaptacyjnego: główny zysk ≥ 1% względnego MSE względem strategii niezależnej od kontekstu, dolna granica 95% > 0 i pokrycie marginalne w granicach 87–93%. Osobna, silniejsza teza o potrzebie wyuczonej polityki ma te same progi względem najlepszej prostej reguły. Działanie także przy wysokim z wymaga dodatniej dolnej granicy zysku w tym zakresie. Porażki zostają w raporcie.
6. Kontrole: permutacja przypisania decyzji do obiektów przy zachowaniu liczby zakupów każdego pasma, sprawdzenie rozłączności obiektów i płyt, wrażliwość na koszt pasm i udział z w predykcji. Dalsze analizy rozpoczęte po pierwszym teście oznaczyć jako eksploracyjne. Dodatni wynik dotyczy wyboru obserwacji w opisanej populacji, bez wnioskowania o zmienności praw jądrowych.

## Źródła

- [astroML, zapytanie i dobór próby SDSS](https://www.astroml.org/_modules/astroML/datasets/sdss_specgals.html)
- [SDSS, pochodzenie klas i parametrów spektroskopowych](https://www.sdss3.org/dr8/spectro/galspec.php)
- [Marino i in., kalibracja O3N2](https://doi.org/10.1051/0004-6361/201321956)
- [Acquaviva, predykcja z pięciu pasm SDSS](https://doi.org/10.1093/mnras/stv2703)
- [Astudillo i in., adaptacyjny wybór obserwacji astronomicznych](https://www.ing.uc.cl/publicaciones/a-reinforcement-learning-based-follow-up-framework/)

