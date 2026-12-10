# ASAP B0 na rzeczywistych widmach galaktyk

**Kierunek wart dalszego badania to koszt i wiarygodność pomiaru obfitości tlenu.** W 1 948 identycznych ekspozycjach SDSS dwa sposoby wyznaczania strumieni linii dawały systematycznie różny wskaźnik O3N2. Jedna stała wyznaczona w polu G09 na 358 galaktykach zmniejszyła RMSE między katalogami o **59,85%** w odłożonych polach G12 i G15, z 0,03129 do 0,01256 dex. Przedział 95% wynosi 57,99–61,50%. Poprawa wystąpiła w obu polach osobno. Wynik uzasadnia kalibrację sposobu pomiaru przed interpretowaniem różnicy między populacjami galaktyk. [Agregaty kalibracji](kalibracja.json) · [Plan tego testu](KALIBRACJA.md)

![Kalibracja w dwóch polach nieba oraz wyniki wyboru obserwacji](wynik.png)

## Którą część ASAP sprawdzono

ASAP B0 stawia pytanie, ile przesunięcie ku czerwieni i obserwowane cechy galaktyki wnoszą do predykcji jej składu. Projekt GERG pokazuje, jak obserwacja wpływa na porównywalność obiektów. P21 w projekcie dessert dostarcza przykładu wyboru pomiaru według spodziewanej informacji. Przeniosłem te pytania na obserwacje galaktyk gwiazdotwórczych. Zmienną docelową jest wskaźnik obfitości tlenu w gazie wewnątrz apertury widma, wyznaczony ze strumieni czterech linii zgodnie z kalibracją Marino i in. w zakresie −1,1 < O3N2 < 1,7. Różnice opisano w dex, jednostkach logarytmu dziesiętnego. [ASAP B0](https://github.com/clickbytes/ASAP/blob/9de1e13bb34709cb96ac26b5c267cb955fc14a24/docs/REDSHIFT-MATTER-EVOLUTION.md) · [GERG](https://github.com/clickbytes/GERG/blob/fb958865da5adeff6cd497fa44f8e31014bd3939/claims/C-0077.md) · [P21](zrodla/dessert-P21.md) · [Marino i in.](https://doi.org/10.1051/0004-6361/201321956)

## Co faktycznie wnosi wybór filtra

Z 661 598 rekordów SDSS DR8 po deduplikacji, cięciach jakości, klasyfikacji źródła i ograniczeniu zakresu z pozostało 143 671 galaktyk. Główny test liczył 24 315 galaktyk z 388 płyt przy 0,02 < z < 0,12. Płyty użyte do trenowania prognozy, uczenia wartości akcji, walidacji i testowania były rozłączne. Decyzja korzystała wyłącznie z początkowych cech. Dostęp do u, i i pasma z odtwarzano w archiwum. Założyłem istniejący spektroskopowy redshift, koszt jednego odczytu równy dla pasm i dokładnie 6 078 zakupów. Losowanie w kontroli ma taki sam budżet, a podano jego dokładną oczekiwaną stratę. [Plan zapisany przed odczytem danych](PROTOKOL.md) · [Katalog astroML](https://www.astroml.org/_modules/astroML/datasets/sdss_specgals.html)

| Prognoza na odłożonych płytach | RMSE wskaźnika [dex] |
|---|---:|
| Bez dodatkowego pasma | 0,043862 |
| Najlepsze stałe pasmo u, obiekty losowane | 0,043728 |
| Pasmo i dla najbardziej niebieskich galaktyk | 0,043587 |
| Uczony wybór obiektu i pasma | 0,043512 |
| Wszystkie pasma dla każdego obiektu, inny koszt | 0,043047 |

Adaptacja zmniejszyła MSE względem stałego pasma o **0,987%** [0,546%, 1,419%]. Zapisany wcześniej próg wynosił 1%. Względem najlepszej prostej reguły zysk wyniósł **0,344%** [−0,171%, 0,818%]. Pokrycie nominalnego przedziału 90% wyniosło 89,64% ogółem i 85,79% dla obiektów wybranych. Przy budżetach 10% i 50% zysk względem stałego pasma wynosił 0,704% i 1,039%. Gdy u kosztowało dwu- lub czterokrotnie więcej, zysk spadł do 0,788% i 0,677%. Na 3 735 galaktykach o wyższym z efekt względem stałego pasma wyniósł 1,12% [0,07%, 2,25%]. [Wyniki główne i podgrupy](wyniki.json) · [Koszty i ocena przedziałów](kontrole.json)

Sam redshift wraz z tanią fotometrią zmniejszył MSE o 24,85% względem samej fotometrii. W osobnej kontroli z sześcioma cechami zysk z dodania z spadł z 25,87% do 5,30%, gdy jasność pozorną i promień kątowy przeliczono na wielkości absolutne i fizyczne. Te przeliczenia już wykorzystują z, przyjętą kosmologię i pomijają poprawkę K. Przy wyższym z analogiczne wartości to 14,25% i 14,30%. Wyniki opisują przewidywalność wskaźnika w tych próbach. Ewolucja składu, geometria, apertura i selekcja pozostają współzależne. Predykcję metaliczności z fotometrii badano wcześniej. [Kontrola odległości](odleglosc.json) · [Acquaviva](https://doi.org/10.1093/mnras/stv2703) · [Wpływ apertury](https://arxiv.org/abs/1605.03490)

## Skąd bierze się przesunięcie między katalogami

GAMA ponownie dopasowała profile do widm SDSS i niezależnie obserwowała część galaktyk instrumentem AAOmega. Rozróżnienie tych dwóch sytuacji pozwala zmierzyć osobno wpływ nowej analizy tej samej ekspozycji i różnic między obserwacjami. Wszystkie 1 948 dopasowań A–B miało identyczny pełny identyfikator widma, zgodną płytę, datę i światłowód oraz zgodną pozycję i redshift. [GAMA SpecLineSFR v05](https://www.gama-survey.org/dr4/schema/dmu.php?id=104) · [Gordon i in.](https://academic.oup.com/mnras/article/465/3/2671/2525976) · [SDSS galSpec](https://www.sdss3.org/dr8/spectro/galspec.php)

| Porównanie | Wynik |
|---|---|
| G12, 711 galaktyk | Stała z G09 zmniejszyła RMSE o 60,09% |
| G15, 879 galaktyk | Ta sama stała zmniejszyła RMSE o 59,65% |
| Oba pola, 53 płyty | GAMA Simple − SDSS ma średnią −0,02866 dex. Wkład zmiany log([O III]/Hβ) wynosi −0,03609 dex, a log([N II]/Hα) wnosi +0,00743 dex |
| 118 galaktyk z trzema odczytami | A = SDSS/MPA-JHU, B = GAMA Simple na tej samej ekspozycji SDSS, C = GAMA Simple na widmie AAOmega. Średnie B−A = −0,02799, C−B = −0,00594 i C−A = −0,03393 dex |
| Przepis z literatury, poprawka szerokości równoważnej 2,5 Å dla obu linii Balmera | Bez dopasowania w G09 zmniejszył RMSE B względem A o 60,19% [57,58%, 62,84%]. Dla C względem A poprawa wyniosła 40,96% [34,59%, 47,82%] |

Dużą część średniego przesunięcia w trójkach można więc odtworzyć bez zmiany teleskopu. Poprawka G09 wynosi −0,02831 dex w kierunku od A do B. Gdy ponownie losowano zarówno 14 płyt uczących poprawkę, jak i 53 płyty testowe, przedział zmniejszenia RMSE wyniósł 57,82–61,43%. [Niepewność kalibracji i oceny](niepewnosc.json)

Zgodność z przewidywaną poprawką absorpcji wspiera tę interpretację. Dokładność zależy również od sposobu wyznaczania kontinuum i strumieni. Autorzy GAMA sami opisują ten efekt i wcześniejsze porównania z SDSS. Wkładem pilota jest sprawdzalna wielkość efektu dla tego doboru galaktyk oraz konsekwencje dla przydziału obserwacji. [Wyniki poprawek 0,7 i 2,5 Å](balmer.json) · [Hopkins i in.](https://academic.oup.com/mnras/article/430/3/2047/980679) · [Lara-López i in.](https://doi.org/10.1093/mnras/stt1031)

## Co można wyprowadzić

Dla dwóch katalogowych etykiet a i b tego samego obiektu oraz jednej wspólnej prognozy p obowiązuje dokładna tożsamość

`[(p−a)² + (p−b)²]/2 = [p−(a+b)/2]² + (a−b)²/4.`

Przy równym ważeniu obu katalogów najmniejszy osiągalny RMSE wspólnej prognozy wynosi zatem połowę RMS różnicy etykiet. Nawet przy znajomości obu etykiet na 1 590 odłożonych ekspozycjach dolna granica przed kalibracją wynosi **0,01564 dex**. To twierdzenie o możliwości odtwarzania dwóch zapisów jedną liczbą. Fizyczna obfitość tlenu pozostaje odrębnym celem. [Dane do podstawienia](kalibracja.json)

Jest też ścisły związek z wyborem pomiaru. Jeśli X to dostępne dane, M to dodatkowy odczyt, a Y to cel o skończonym drugim momencie, to przy optymalnych prognozach średniej warunkowej oczekiwany spadek błędu kwadratowego po odczycie M wynosi **E[(E[Y|X,M]−E[Y|X])² | X]**. Wynika to z rozwinięcia kwadratu i zerowej warunkowej średniej reszty. Po odjęciu kosztu w tej samej skali otrzymujemy kryterium zakupu lub zakończenia. Wyuczony model może źle oszacować tę wartość, zwłaszcza w innym przeglądzie. Poniższe wyniki pokazują tę różnicę w praktyce.

## Czy warto ponownie analizować wybrane widma

| Co robi akcja | Wynik na G12/G15 |
|---|---|
| Po zapłacie odsłania katalogową etykietę referencyjną, idealizowany test rankingu | Przy 397 odczytach na 1 590 galaktyk priorytet dla małego EW Hβ dał o 38,29% mniejszy MSE niż losowanie [29,97%, 46,83%]. Przewaga płytkiego drzewa nad tą regułą wyniosła 0,05% [−2,57%, 1,77%]. [Wyniki](balmer.json) |
| Najpierw dostępna jest poprawka fizyczna i stała z G09, następnie można odsłonić referencję | Ta sama reguła dała 40,46% poprawy względem losowania na niższym z. Przy wyższym z na 219 galaktykach i 47 płytach uzyskano 22,30% [−4,82%, 51,77%]. Próg replikacji nie został osiągnięty. [Replikacja](replikacja.json) |
| Akcja odsłania realne, bardziej złożone dopasowanie GAMA i zastępuje tani odczyt | Dla niższego z 64,2% udanych nowych dopasowań oddaliło wynik od referencji. Uczony wybór pobił losowanie, lecz względem zakończenia zmiana MSE wyniosła −2,97% poprawy [−15,49%, 7,98%]. [Dopasowanie](dopasowanie.json) |
| Akcja zachowuje oba odczyty i umożliwia wcześniejsze zakończenie | Waga złożonego odczytu z G09 wyniosła 0,185. Dla niższego z wystarczyło 175 zakupów na 1 590 galaktyk, redukcja MSE wyniosła **7,32% [4,74%, 10,04%]** względem zakończenia. Drzewo wybrało te same obiekty co prosta reguła Hβ. Przy wyższym z było 14 odczytów na 219 i **0,19% [−5,73%, 4,97%]**. Oba pola były już wcześniej badane. [Łączenie pomiarów](laczenie.json) |
| Sprawdzian na rzeczywistym widmie z innego sezonu AAOmega | W 219 innych galaktykach z dwiema kwalifikującymi się obserwacjami żaden pierwszy odczyt nie spełniał progu EW Hβ ≤2,399 Å wyuczonego w G09. Przy zerze zakupów monitorowana procedura odtworzyła bazowy RMSE 0,0330 dex. Próba nie identyfikuje skutku zakupu dla słabych Hβ. [Powtórne obserwacje](powtorzenia.json) |

To zastosowanie **jednokrokowego wyboru z kosztem**, czyli problemu typu bandyta kontekstowy odtwarzanego na pełnych danych archiwalnych. Wykonane testy nie wykazują potrzeby wielokrokowego RL. Miernikiem docelowym jest tu zgodność z referencją, a koszty liczymy w odczytach. Porównanie z brakiem zakupu chroni przed polityką, która jedynie rzadziej szkodzi od losowania.

## Zakres wniosku i następny eksperyment

W teście między przeglądami niezależna spektroskopia AAOmega po usunięciu pokrywających się pozycji dała 625 jasnych i 5 333 słabszych galaktyk. Nominalne pokrycie 90% dla przeniesionej prognozy fotometrycznej spadło do **67,2%** i **24,1%**. Pierwsza grupa nie spełniła także minimum 1 000 obiektów. Obrazowanie GAMA w tym teście pochodzi z SDSS. W planie podano „InputCatAv46”. Wykonane zapytanie używa prawidłowej nazwy tabeli InputCatAv07 należącej do produktu EqInputCat v46. Wariant bez niedostępnych błędów pasm miał inny wynik wewnątrz SDSS. [Transfer i liczebności](transfer.json) · [Wykonane SQL](gama.sql) · [Opis fotometrii](https://www.gama-survey.org/dr4/schema/table.php?id=468)

W katalogu bezpośrednich oznaczeń metodą temperatury elektronowej Izotova i in. było 309 wierszy. Dopasowanie w promieniu 3″ dało jeden obiekt w całej naszej próbie i zero w odłożonej próbie głównej. Stąd nie da się ustalić, czy poprawa zgodności między katalogami zwiększa trafność względem fizycznej obfitości. Przedziały w raporcie pochodzą z 2 000 sparowanych losowań płyt lub komórek nieba i odnoszą się do ustalonych modeli oraz wybranych prób. Kolejne eksploracje wielokrotnie korzystały z G12/G15. Sumy kontrolne dokumentują treść lokalnych planów, bez zewnętrznego poświadczenia czasu. [Dopasowanie Tₑ](kontrole.json) · [Katalog Izotova i in.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/448/955)

**Rozstrzygający następny eksperyment** powinien zebrać w nowym polu widma po obu stronach progu Hβ, z celowym włączeniem słabych linii, zmierzyć koszt pełnego dopasowania i odłożyć niezależny pomiar referencyjny. Przed jego otwarciem trzeba zamrozić tanią korektę, regułę Hβ i politykę łączenia. Wyniki należy zważyć do populacji docelowej i osobno podać efekt w próbie słabych Hβ. Pierwsze kryterium to poprawa nad zakończeniem przy tym samym lub ograniczonym koszcie. Dopiero przewaga nad prostą regułą uzasadniłaby dalszą pracę nad uczoną polityką.

Do takiego testu znalazłem **401 galaktyk AAOmega z EW Hβ ≤2,399 Å** poza próbą par SDSS, w tym 222 przy niższym z i 179 przy wyższym z. Lista zawiera publiczne identyfikatory CATAID. W pełnym katalogu MaNGA DR17 po ograniczeniu do drp3qual = 0, zgodności pozycji do 3″ i |Δz| < 0,001 żadna z tych 401 nie miała dopasowania. Oddzielnie, wśród 2 212 galaktyk porównanych na tych samych ekspozycjach SDSS znalazłem 10 dopasowań MaNGA, w tym jedno w grupie słabego Hβ. Można na nim sprawdzić wpływ apertury przed zaplanowaniem większej replikacji. [Identyfikatory celów i obserwacji MaNGA](kandydaci.json) · [Katalog MaNGA DRPall](https://www.sdss4.org/dr17/manga/manga-tutorials/drpall/)

## Pomysł na późniejszy etap: jakie ślady pozostawiają układy przedbiologiczne?

**Otwarte pytanie badawcze.** Czy obserwacja pozwala rozróżnić dwie historie materii, które doprowadziły do podobnego składu? Punktem wyjścia jest zestawienie 16 przypadków w *Steps towards life*. Autorzy podają, jaki etap rzeczywiście zaobserwowano, co było jednostką pomiaru i czy materiał pochodził ze znanej biosfery. Te informacje powinny przejść do katalogu śladów razem z każdym przypadkiem. [Klasyfikacja źródłowa](https://github.com/clickbytes/recurrent-abiogenesis/blob/4d637283051de654c8c49683b509cd9db6d7e199/build/companion.md)

| Przypadek startowy | Co zmierzono lub opisano | Co warto zapisać jako ślad |
|---|---|---|
| Morskie mikrożele ENT-023 | Polimery pochodzące z biosfery tworzą żel bez żelu macierzystego. | Zmianę rozkładu rozmiarów cząstek w próbce. Przypisanie mikrożelowi emisji konkretnego gazu wymagałoby osobnego pomiaru. [Karta ENT-023](https://github.com/clickbytes/recurrent-abiogenesis/blob/4d637283051de654c8c49683b509cd9db6d7e199/entities/ENT-023.md) |
| Cząstki mineralno-organiczne ENT-041 | W naturalnej wodzie obserwowano powstawanie cząstek opisywanych jako nieożywione. | To kontrola dla mikrożeli. Sam wzrost liczby cząstek w próbce jest zgodny z obiema historiami. [Karta ENT-041](https://github.com/clickbytes/recurrent-abiogenesis/blob/4d637283051de654c8c49683b509cd9db6d7e199/entities/ENT-041.md) |
| Fotogranula ze znanymi mikroorganizmami | W całej, nienaruszonej granuli zmierzono profil O₂ i oszacowano lokalną produkcję tlenu. | To biologiczny punkt odniesienia. Taki sam późny odczyt O₂ może oznaczać, że fragment zachował aktywność albo ją odzyskał. Wczesny odczyt tego samego fragmentu mógłby rozdzielić te historie. [Pomiar i brakująca obserwacja](https://github.com/clickbytes/recurrent-abiogenesis-supplement/blob/53d6c6b6d9b0011d456dcea05cc93923dbc8b74a/manuscript/granule-history.md) |

**Jak ograniczyć liczbę kombinacji.** Dla każdego przypadku zapisać proces, środowisko, substancję uwalnianą lub pochłanianą, jednostkę obserwacji i konkurencyjne wyjaśnienie. Przy wielkości mierzonej podać metodę, jednostkę, niepewność i źródło. Rozróżnić pomiar, górne ograniczenie, przewidywanie modelu i brak danych. Lokalna produkcja gazu, jego strumień do atmosfery i wykrywalne pasmo w widmie to trzy osobne wielkości. Przejście między nimi wymaga uwzględnienia zużycia, transportu i czułości instrumentu.

**Pierwszy test.** Zacząć od tych trzech kart. Dla wybranej pary historii sprawdzić, czy przewidywany odczyt różni się bardziej niż niepewność pomiaru i zmienność tła. Historie dające ten sam odczyt przy dostępnej rozdzielczości zachować jako jedną grupę dla tego pomiaru. Dopiero wtedy dodać obserwację, która może je rozdzielić. Gdy pojawi się kilka takich decyzji o znanym koszcie, można porównać stałą kolejność pomiarów z wyborem zależnym od poprzedniego wyniku. Widma galaktyk SDSS/GAMA z obecnego pilota służą jako przykład kontroli instrumentu. Walidacja hipotezy o przedżyciu wymaga danych z właściwej próbki lub środowiska planetarnego.

### Jak pozwolić obserwacjom kierować poszukiwaniem

Trzy karty są punktami startowymi. Przy każdej zapisujemy jedną konkretną obserwację i pytanie, które z niej wynikło. Nowa gałąź może wyrosnąć z różnicy, której dotychczasowe wyjaśnienia nie przewidziały, także z zaniku sygnału albo z podobnego wyniku w próbce kontrolnej. Przy gałęzi zachowujemy źródło, wcześniejsze pytanie i przewidywanie, po którym będzie można odróżnić ją od konkurencyjnej historii. Jeśli dostępne dane jednakowo pasują do kilku historii, zapisujemy, czego brakuje do ich rozróżnienia, i możemy przejść do innego przypadku.

Przykład pochodzi z cząstek materii organicznej w wodzie jeziornej. Po dodaniu wapnia badacze zaobserwowali ponowne składanie się cząstek. W projekcie zwrócono uwagę, że odczyt dotyczył średniej wielkości cząstek w próbce. Nasuwa się więc pytanie, czy do odbudowy posłużyły fragmenty wcześniejszych cząstek, czy nowe cząstki złożyły się z rozpuszczonej materii. Zarejestrowanie losu rozpoznawalnego fragmentu w czasie mogłoby rozdzielić te możliwości. Pytanie o pochodzenie materiału pojawia się tu przed pytaniem o emisję gazu. [Badanie źródłowe](https://link.springer.com/article/10.1007/s10533-025-01284-x) · [Ponowna analiza w projekcie](https://github.com/clickbytes/recurrent-abiogenesis/blob/4d637283051de654c8c49683b509cd9db6d7e199/analysis/lake_particles.py)

Ten sam sposób pracy można przenieść na widma. Powtarzalna reszta po dopasowaniu znanych linii otwiera pytanie o jej pochodzenie. Gdy w widmach obiektów o różnym redshifcie reszta wypada przy stałej długości fali obserwatora, warto sprawdzić atmosferę i instrument. Gdy przesuwa się wraz z obiektem, można szukać drugiej linii przewidywanej przez tę samą interpretację. To kryterium wyboru dalszego pomiaru. Jeśli w przyszłości obserwacje będzie wybierał agent, część budżetu powinna pozostać na sprawdzenie powtarzalnych sygnałów, których żadna z zapisanych hipotez nie przewidziała.

### Wykonane 100 permutacji obserwacji wody z jeziora Hummingbird

**Pytanie.** Czy z dwóch odczytów wielkości cząstek da się odtworzyć znaną historię chemiczną próbki? Wybrałem jeden przypadek z projektu o przedżyciu, w którym odpowiedź można porównać z rzeczywistą etykietą. Pięć historii zapisanych w suplemencie Reche i in. to dwa warianty z wapniem, dwa z żelazem i jeden z oboma jonami. Dla każdej historii arkusz zawiera dwa powtórzenia i pięć zbliżonych terminów. Opis artykułu koncentruje się na kontroli oraz jednym wariancie każdego jonu. Dodatkowe stężenia i mieszanina pochodzą z arkusza. [Publikacja i suplementy](https://link.springer.com/article/10.1007/s10533-025-01284-x) · [Pochodzenie i sumy kontrolne arkuszy](https://github.com/clickbytes/recurrent-abiogenesis/blob/4d637283051de654c8c49683b509cd9db6d7e199/analysis/lake-particles/README.md)

**Co oznacza budżet 100.** Jedna permutacja to kolejność ujawniania pięciu zarchiwizowanych pomiarów. Spośród 120 możliwych wykonano 100 różnych kolejności. Dołączono kolejność chronologiczną i odwrotną. Pozostałe wybrano deterministycznie w grupach cyklicznych z użyciem sumy kontrolnej, bez dostępu do wyników pomiaru. Każdy termin występuje dokładnie 20 razy na każdej pozycji. Po dwóch odczytach pozostaje 10 różnych par terminów. Wszystkie zestawienia poniżej pochodzą z tych samych dwóch powtórzeń. Kolejność ujawniania zapisów w archiwum może być dowolna. Nowe próbki trzeba obserwować chronologicznie.

**Sposób rozpoznania.** Pierwsze powtórzenie dostarcza pięciu wzorców, po jednym na historię. W drugim etykieta jest ukryta. Dla każdego terminu bierzemy medianę pięciu odczytów technicznych w obrębie powtórzenia. Wybieramy wzorzec o najmniejszej średniej bezwzględnej różnicy logarytmów średnic. Następnie zamieniamy powtórzenia rolami jako kontrolę wrażliwości. Klasyfikator zna numer terminu i rozmiar cząstek. Dokładna godzina i nazwa ramienia pozostają poza cechami. T1–T5 oznaczają kolejno 140–144, 169–173, 215–221, 239–244 i 287–293 godzin od początku doświadczenia. Próba kontrolna z EDTA ma inną siatkę czasu. Jej ostatni odczyt zachowano w wynikach jako odniesienie opisowe.

| Pierwsza para ujawnionych terminów | Liczba kolejności | Trafienia na powtórzeniu 2, z 5 | Trafienia po zamianie powtórzeń, z 5 |
|---|---:|---:|---:|
| T1 + T2 | 11 | 4 | 3 |
| T1 + T3 | 10 | 3 | 2 |
| T1 + T4 | 10 | 3 | 4 |
| T1 + T5 | 9 | 2 | 2 |
| T2 + T3 | 10 | 0 | 1 |
| T2 + T4 | 9 | 1 | 1 |
| T2 + T5 | 10 | 1 | 1 |
| T3 + T4 | 10 | 1 | 2 |
| T3 + T5 | 10 | 1 | 1 |
| T4 + T5 | 11 | 0 | 1 |

Najwcześniejszy odczyt jest wspólny dla obu najmocniejszych par. Na pierwszym powtórzeniu reguła maksymalizująca odległość dwóch najbliższych wzorców wybrała T1 + T3. Na drugim trafiła 3/5 wobec 4/5 dla T1 + T2. Przy zamianie powtórzeń reguła wybrała T1 + T5 i trafiła 2/5 wobec 3/5 dla T1 + T2. Użycie wszystkich pięciu terminów dało 2/5 w obu kierunkach przy tej samej wadze każdego terminu. Szczegóły wartości bezwzględnych zależą od klasyfikatora i dwóch dostępnych powtórzeń. Pięć odczytów technicznych w jednym powtórzeniu nie zwiększa liczby niezależnych próbek.

Sprawdzono także możliwość wcześniejszego zakończenia. Po co najmniej dwóch odczytach dopuszczamy historie, dla których każda ujawniona mediana mieści się w zakresie pięciu odczytów technicznych wzorca. Pozostawienie jednej pasującej historii to decyzja, pusty zbiór to brak dopasowania. W głównym kierunku wśród 500 decyzji lub wstrzymań (100 kolejności × te same 5 przypadków) uzyskano 35 trafień, 169 błędnych rozpoznań i 296 wstrzymań. Taki zakres techniczny okazał się zawodnym sposobem oceny pewności dla innego powtórzenia. [Wszystkie kolejności, predykcje i wstrzymania](permutacje-jezioro.json) · [Skrypt odtworzeniowy](permutacje_jezioro.py)

**Plan po tym wyniku.** W nowych niezależnych próbkach porównać przy budżecie dwóch odczytów pary T1 + T2, T1 + T4 oraz późną T4 + T5. Zrównać terminy między wariantami względem chwili dodania jonów i włączyć kontrolę bez dodatku na tej samej osi czasu. Ustalić regułę wyboru przed oceną nowych próbek. Jeśli wczesny odczyt ponownie pomoże, sprawdzić, czy wnosi informację o pochodzeniu materiału. Do tego potrzebna jest osobna obserwacja ciągłości fragmentu albo wymiany materiału. Ten sam rozmiar końcowy może wynikać zarówno z zachowania fragmentu, jak i z ponownego złożenia cząstki. Brak przewagi wczesnych odczytów w replikacji osłabi tę gałąź poszukiwań. Na razie prosta kolejność chronologiczna pozostaje punktem odniesienia dla uczenia ze wzmocnieniem.

## Odtworzenie

Dołączony raport P21 pochodzi z pliku `studies/P16-witness-matrix/REPORT.md` w repozytorium `clickbytes/dessert`, z lokalnej rewizji `483d74c38e9974794bd3c5a07f824d6439d0e983`. Identyfikator Git blob kopii to `efdc943e918a2f489123c638a544f0bd89857d7c`. [Raport P21](zrodla/dessert-P21.md)

Z katalogu tego raportu, w środowisku Python 3.14 z zależnościami zapisanymi w pliku requirements.txt, wykonać kolejno poniższe polecenia. Skrypty pobierają oryginalne FITS, CSV GAMA i tabelę VizieR do podkatalogu asap-b0-20261210 systemowego katalogu tymczasowego. W raportach JSON zapisano sumy kontrolne wejść. Zapytania SQL i plany poszczególnych prób są obok skryptów.

```text
python -m pip install -r requirements.txt
python analysis.py
python transfer.py
python distance_control.py
python calibration.py
python balmer.py
python replication.py
python refit.py
python combine.py
python repeats.py
python sensitivity.py
python uncertainty.py
python candidates.py
python figure.py
python permutacje_jezioro.py
```

[Graf repozytoriów i wyników](../graf-wiedzy.html#w-pilot) · [Plik GraphML](../graf-wiedzy.graphml) · [Wersje bibliotek](requirements.txt)
