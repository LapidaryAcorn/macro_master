# S4: dane o majątku potrzebne do kalibracji na Polskę

Stan: 2026-12-27. **Tu nie ma żadnych wartości dla Polski**, tylko co wziąć i skąd. Kolumna
„Sprawdzone” mówi, czy otworzyłem źródło i widziałem w nim tę zmienną lub tabelę.

## Trzy rzeczy, które trzeba wiedzieć najpierw

1. **Polska jest w HFCS tylko w falach 2014 i 2017.** W 2021 i 2023 jej nie ma (tablice fali
   2023, noty krajowe). Najnowsza jest fala 2017: wywiady 09–11/2016, stany na dzień wywiadu,
   dochód z ostatnich 12 miesięcy. To rok, który mieści się w oknie GRID (2001–2016).
2. **W polskich danych HFCS 2017 nie ma osobno debetu w rachunku.** Jest wliczony do pożyczek
   niezabezpieczonych (noty krajowe Polski). Odsetka gospodarstw z b < 0 nie da się więc policzyć tak jak u KMV.
3. **Dochód brutto w polskim HFCS jest szacowany modelem**, bo zbierany jest netto. Dlatego skalę
   (PKB na gospodarstwo) lepiej wziąć z rachunków narodowych.

Podział na majątek płynny i niepłynny jest taki jak w tabeli 2 KMV (2018). Płynny: depozyty, obligacje
skarbowe i firmowe, minus odnawialny dług konsumencki. Niepłynny: nieruchomości minus hipoteka, dobra
trwałe minus pozostały dług konsumencki, udziały w firmach (notowanych i prywatnych).

## A. Cele kalibracji (konieczne)

| # | Cel w modelu (wartość dla USA) | Zmienna i definicja | Źródło, tabela | Rok | Sprawdzone |
|---|---|---|---|---|---|
| A1 | Majątek płynny / roczny PKB (0,26) | gotówka i depozyty F2 + dłużne papiery F3 **minus** kredyt odnawialny (B1); sektor S14 | Eurostat `nasa_10_f_bs`, na_item F2, F3, finpos ASS, CP mln PLN | 2016 | tak, PL 1995–2025 |
| A2 | Majątek niepłynny / roczny PKB (2,92), część finansowa | udziały i fundusze F5; **decyzja**, czy F6 (ubezpieczenia, emerytury) | Eurostat `nasa_10_f_bs`, F5, F6 | 2016 | tak, PL 1995–2025 |
| A3 | jw., nieruchomości | mieszkania netto N111N + grunty N211N; sektor S14_S15 (z NPISH, bo S14 osobno nie sprawdzałem) | Eurostat `nama_10_nfa_bs` | 2016 | tak, PL 1995–2023 |
| A4 | jw., minus dług | kredyty F4 (finpos LIAB) **minus** kredyt odnawialny z B1 | Eurostat `nasa_10_f_bs`, F4 | 2016 | tak, PL 1995–2025 |
| A5 | jw., dobra trwałe | KMV liczą je netto; dla Polski brak stanu w rachunkach. Zastępczo pojazdy DA1130 | HFCS 2017, tabele B1 (posiadanie), B2 (mediana), D2 (udział) | 2016 | tak, tabele i kod |
| A6 | Mianownik | PKB w cenach bieżących, B1GQ | Eurostat `nama_10_gdp` | 2016 | tak, PL 1995–2025 |

## B. Dług odnawialny i ograniczeni płynnością (konieczne)

| # | Cel w modelu | Zmienna i definicja | Źródło, tabela | Rok | Sprawdzone |
|---|---|---|---|---|---|
| B1 | Kredyt odnawialny do A1 i A4 | należności od gospodarstw domowych: karty kredytowe, kredyty w rachunku bieżącym | NBP, statystyka monetarna i finansowa: „Należności i zobowiązania monetarnych instytucji finansowych i banków” | 12/2016 | **częściowo**: definicje tak, plik i nazwy kolumn nie |
| B2 | Udział z b w przedziale ±1000 USD, w tym z a ≈ 0 (dziś cel z modelu KMV: 49,5% i 21,2%) | b = DA2101 + DA2103 − DL1220 (jak KMV, bez debetu); a = DN3001 − b | HFCS 2017, **mikrodane** (nie ma w tablicach) | 2016 | kody tak, mikrodane wymagają wniosku |
| B3 | Udział z b < −1000 USD (dziś 13,7%) | jw.; w Polsce tylko karty DL1220, debet niewidoczny | HFCS 2017, mikrodane; pomocniczo E1 (udział z długiem) | 2016 | tak, z zastrzeżeniem nr 2 |
| B4 | Alternatywa: hand-to-mouth jak Kaplan, Violante, Weidner (2014) | majątek płynny ≤ połowa dochodu na okres wypłaty; biedni: majątek niepłynny ≤ 0, zamożni: > 0 | HFCS 2017, mikrodane; dochód DI2000 (szacowany modelem) | 2016 | definicja z pamięci, **sprawdź w artykule** |

Definicje HFCS 2017 (dokumentacja „Core and derived variables”):

- DA2101 depozyty = HD1110 (rachunki bieżące) + HD1210 (oszczędnościowe). Gotówki w domu nie obejmuje.
- DNNLA majątek płynny netto = DA2101 + DA2102 (fundusze) + DA2103 (obligacje) + DA2104 (firmy bez
  własnej pracy) + DA2105 (akcje) + DA2106 (rachunki zarządzane) − DL1210 (debet) − DL1220 (karty) −
  DL1230 (inne pożyczki).
- **DNNLA to nie jest definicja KMV:** zawiera akcje, fundusze i firmy, a odejmuje pożyczki ratalne.
  Najbliżej KMV jest b = DA2101 + DA2103 − DL1210 − DL1220, w Polsce bez DL1210. B2 używa
  tej wersji; DNNLA tylko jako wrażliwość.
- DN3001 = majątek netto bez emerytur publicznych i zakładowych.

## C. Parametry, które też mogą być polskie (do decyzji)

| # | Parametr (dziś, USA) | Zmienna | Źródło | Rok | Sprawdzone |
|---|---|---|---|---|---|
| C1 | realna stopa z b (2% rocznie) | oprocentowanie depozytów gospodarstw minus inflacja HICP | NBP, statystyka stóp procentowych; Eurostat `prc_hicp_aind` | średnia, np. 2005–2016 | nie |
| C2 | marża od długu (kalibrowana) | oprocentowanie kart i kredytu w rachunku minus depozyty; tylko do porównania | NBP, statystyka stóp procentowych | jw. | nie |
| C3 | limit długu (16 500 USD) | limit na karcie lub w rachunku względem dochodu | HFCS 2017, mikrodane; zmienna do znalezienia | 2016 | nie |
| C4 | transfery / PKB (6%) i podatek (30%) | świadczenia D62 otrzymane przez S14; podatki od pracy | Eurostat `nasa_10_nf_tr`, D62; podatki: do wybrania | 2016 | D62 tak, podatki nie |

## D. Kontrola, nie cel

- Udziały górnych 10% i Gini majątku netto: HFCS 2017, tabela J4.
- Udział z depozytami i mediana: HFCS 2017, tabele C1, C2.
- Majątek płynny do dochodu, mediana: HFCS 2017, tabela F1 (DNNLA, więc definicja szersza niż KMV).
- NBP, „Badanie zasobności gospodarstw domowych 2016”
  ([raport](https://nbp.pl/wp-content/uploads/2022/09/Raport_BZGD_2016.pdf),
  [aneks](https://nbp.pl/wp-content/uploads/2022/09/Raport_BZGD_2016_-_aneks_metodologiczny.pdf)).
  Strona NBP blokuje automatyczne pobieranie, więc **numerów tabel nie znam**. Do sprawdzenia
  ręcznie: aktywa finansowe według rodzaju, karty i debet, czy pytano o gotówkę.
  Nie znalazłem późniejszej edycji niż 2016; to też sprawdź.

## Przeliczenie przedziału ±1000 USD

W modelu 1000 USD to 1000 / 115 000 = 0,87% rocznego PKB na gospodarstwo. W Polsce próg w
złotych = 0,87% × (PKB / liczba gospodarstw) w 2016 r. Liczba gospodarstw: GUS lub Eurostat, zgodnie z
populacją badania. Nie przeliczaj po kursie walutowym.

## Co jest potrzebne od Ciebie

1. **Mikrodane HFCS 2017:** wniosek do EBC (formularz, CV, kopia dokumentu; adres na
   [stronie HFCS](https://www.ecb.europa.eu/stats/ecb_surveys/hfcs/html/index.en.html)). Bez nich B2–B4 nie da się policzyć.
2. **Decyzja:** czy emerytury i ubezpieczenia (F6) wchodzą do majątku niepłynnego.
3. **Decyzja:** które parametry z części C zostają amerykańskie.
4. Jeśli mikrodanych nie będzie: S4 tylko z celami A (majątek płynny i niepłynny), a udziały wokół zera
   jako wynik, nie cel. Wtedy celów jest mniej niż parametrów i część z nich trzeba ustalić z S1.

## Źródła

- [HFCS, tablice fali 2017](https://www.ecb.europa.eu/home/pdf/research/hfcn/HFCS_Statistical_Tables_Wave_2017.pdf)
- [HFCS, zmienne fali 2017](https://www.ecb.europa.eu/home/pdf/research/hfcn/HFCS_2017_Wave_Core_and_Derived_Variables.pdf)
- [HFCS, tablice fali 2023](https://www.ecb.europa.eu/home/pdf/research/hfcn/HFCS_Statistical_Tables_Wave_2023_October_2026.pdf)
- Eurostat, API, zapytania z 2026-12-27; [statystyka NBP](https://nbp.pl/statystyka-i-sprawozdawczosc/)
