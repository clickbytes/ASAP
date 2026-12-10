# Kontrola odległości i apertury

Analiza eksploracyjna podjęta po zobaczeniu zysku modelu z redshiftem na SDSS. Plan zapisany przed obliczeniem poniższych modeli i przed odczytem wyników transferu do GAMA. Dotychczasowy wynik SDSS nie jest niezależnym potwierdzeniem nowej interpretacji. Przed tym testem znane są prace o relacji metaliczności z jasnością i o różnicach aperturowych.

## Rozstrzygalne pytanie

Czy część poprawy po dodaniu z znika, kiedy tę samą fotometrię zapiszemy w jednostkach zależnych od odległości? Stały model odniesienia to płaski ΛCDM z H0 = 70 km/s/Mpc i Ωm = 0,3. M* = r − A_r − 5 log10(D_L/Mpc) − 25 jest przybliżoną jasnością absolutną bez korekty K. R50 w kpc = D_A × promień kątowy w radianach. Osobno ująć stosunek promienia włókna do promienia kątowego r50. To przybliżenie pokrycia apertury, a nie zmierzony ułamek światła. We wszystkich porównaniach kolor g−r, koncentracja i ekstynkcja są dostępne, a błędy pasm wyłączone dla przenoszenia między przeglądami.

1. Porównać E_app z r i r50 w sekundach łuku, E_app + z, E_abs z M* i fizycznym R50 oraz E_abs + z. W E_abs obie wielkości zostały pośrednio wyprowadzone z z. Różnica E_abs + z względem E_abs mierzy dodatkową użyteczność jawnego z po zmianie reprezentacji. Warianty E_abs + pokrycie apertury i E_abs + pokrycie + z traktować ostrożnie: ze stosunku promieni i z rozmiaru fizycznego można w zasadzie odtworzyć odległość. Nie interpretować przyrostu jako pomiaru ewolucji z czasem.
2. Te same płyty, ten sam model gradientowy i ten sam budżet strojenia dla wszystkich modeli. Dla GAMA identyczne parametry wytrenowane na SDSS. Przed poznaniem wyników stawiam przewidywanie: w głównym teście SDSS względna poprawa z jawnego z zmaleje przynajmniej o połowę po przejściu z E_app na E_abs. Pokazać liczby nawet przy niepowodzeniu. Podawać RMSE, błąd systematyczny, zakres i pokrycie przedziałów oraz sparowane przedziały po grupach.
3. Dwa wyjaśnienia o identycznych rozkładach obserwabli są nierozróżnialne dla polityki adaptacyjnej korzystającej tylko z tych obserwabli. W ustalonej kosmologii zarówno odległość, jak i czas emisji są funkcjami z. Dodatkową informację może dać niezależna zmiana apertury na tej samej galaktyce lub pomiar obfitości inną metodą.
4. Kierunek do kontynuacji: ocenić proste reguły i modele na SDSS i GAMA oraz zaproponować test, w którym można odróżnić efekt zależny od apertury od resztowego trendu z. Gdy transfer kalibracji zawodzi, raportować ten wynik bez dostrajania rozkładu zewnętrznego.

