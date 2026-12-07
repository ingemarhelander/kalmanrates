# TATA85 – systematisk krav- och testtäckningsanalys

**Uppdaterad:** 2026-12-07. **Verifierad kodversion:** `main`, `9b09d820ded0510fd4917c571038e69b2eca72f0`.

Kravbaslinjen är fortsatt v1.1 (2026-11-13), som användes vid första inventeringen 2026-11-16; ingen ny kravversion har granskats. Uppdateringen följer merge av [#111](https://github.com/ingemarhelander/kalmanrates/pull/111) och [#112](https://github.com/ingemarhelander/kalmanrates/pull/112) samt aktuell kod och [main-CI](https://github.com/ingemarhelander/kalmanrates/actions/runs/47856652606): **188 godkända, 0 misslyckade, 0 ofullständiga**, MATLAB R2026b på Ubuntu 26.04, 15 testfiler. Ingen ny lokal MATLAB- eller MEX-körning gjordes vid dokumentuppdateringen.

Uppdateringen gäller främst optimering, linjesökning, SD/CG, multistart/resume, svepning och periodval. Övriga krav behåller tidigare bedömning och är inte nyverifierade. Aktuell operativ status och historiska körningar finns i [TEST_STATUS.md](TEST_STATUS.md).

## Resultat och tolkning

- **54 numrerade krav** i v1.1, varav **4 är uttryckligen överstrukna** (#4, #5, #36 och #42). Dessa fyra är inte aktiva acceptanskriterier utan versionshistorik.
- **50 aktiva krav**. Preliminär klassning: **Approved: 1**, **In testing: 39**, **Not implemented: 10**. Krav 35, 49 och 52 har flyttats från Not implemented till In testing eftersom implementation nu finns. Full acceptans återstår; inga krav flyttas till Approved enbart på grund av merge eller grön CI.
- Prioritet för de aktiva kraven: **P1: 34**, **P2: 12**, **P3: 4**. Statusarna nedan beskriver *belagd testtäckning*, inte en fullständig kvalitetssäkring.
- **Approved är medvetet restriktivt.** Ett passerat CI-test bekräftar ett begränsat testscenario; det räcker inte ensamt till full acceptans för hela kravområden.
- Kravspecifikation **v1.0 och v1.1 skiljer sig materiellt**: #52–54 är tillägg; #19–20 och #27 har ändrats; #4, #5, #36, #42 är överstrukna. Följ v1.1 tills en ännu nyare godkänd version finns.

## Viktiga iakttagelser före nya tester

1. **Rättningar på main:** #111 rättar poltransformerad krökning och normalisering av stora gradienter i SD/CG. #112 bevarar historik och bästa resultat vid återstart samt rapporterar bästa punkt i parametersvepningen. Alla 188 CI-tester passerar efter båda mergarna.
2. **Newton:** Analytiska och numeriska derivatkontroller samt syntetiska maximeringstester passerar. Det visar inte att Newton förbättrar hela Kalmanoptimeringen. Jämförelse med/utan Newton med samma verkliga data och startpunkt återstår.
3. **Multistart finns:** Syntetiska integrationstester täcker startpunkter, ogiltiga starter, bästa resultat och återstart. Krav 35:s minst 9/10 giltiga körningar på verkliga data är ännu inte verifierat.
4. **Out-of-sample finns i kod:** Modellbygge, periodval och utvärdering är implementerade. Period- och dataurval testas, men en fullständig marknadsdata-/MEX-körning utan dataläckage återstår.
5. **Stoppkriterier:** `testEvaluate.m` saknas i aktuell main. `testLineSearchMain.m` testar integrationen. Tidigare frågor i #36/#38 och krav 31/54 behöver stämmas av mot aktuell design; deras ärendestatus har inte omgranskats här.
6. **Denoising:** Båda lösningsmetoderna testas, inklusive jämförelse mellan deras riktningar, avståndsviktning, rankbrist och gränser. Explicit acceptans mot ekvation 86/96/97 och faktisk brusreduktion i både f och g återstår.
7. **CI-avgränsning:** 15 MEX-oberoende filer körs. Verkliga data, MEX/AD och fulla systemtester kräver separat verifiering. Licensfelet (-1.2) blockerade inte senaste körningen. Runnern varnar dock om stöd för R2026b på Ubuntu 26.04; följ upp miljön separat.

## Fullständig kravmatris

Kolumnen **Status** är en konservativ bedömning; uppdaterade testbelägg avser main-versionen ovan. **In testing** omfattar både belagd implementation utan full verifiering och funktioner där kvarvarande täckning måste kontrolleras. **Not implemented** betyder att den efterfrågade funktionen eller leveransen *inte har kunnat identifieras i granskade källor*, inte ett definitivt påstående om all gruppens lokala kod.

| Req. | Prio | Funktion / krav | Status | Implementation / belägg | Testbelägg | GitHub Issue | Nästa verifiering |
|---|:---:|---|---|---|---|---|---|
| **1** | 1 | Dokument följer anvisad standard | **In testing** | Projektets TeX-dokument | — | — | Dokumentgranskning mot kursens formalia |
| **2** | 1 | Användarvänligt gränssnitt | **In testing** | README och körskript | — | — | Definiera användartest: installera, konfigurera, starta, tolka fel |
| **3** | 1 | Stoppa vid konvergens | **In testing** | kalmanOptimizeMain.m: gradient, maxIter, stalls | — | [#19](https://github.com/ingemarhelander/kalmanrates/issues/19) | Testa alla stopporsaker på styrda funktioner och riktig modell |
| **4** | 1 | Gränssnitt likelihood + gradient [struket] | **Struket** | kalmanObj.m | MEX-kontroller utanför CI | — | Ingen separat acceptans enligt v1.1 |
| **5** | 2 | Generiskt objektivgränssnitt [struket] | **Struket** | Stubb i tests/stubs/kalmanObj.m | testLineSearchMain.m | — | Ingen separat acceptans enligt v1.1 |
| **6** | 1 | Valbar tidsperiod för marknadsdata | **In testing** | modelRunConfig.m, selectObservations.m | testDataLimit.m – CI | [#1](https://github.com/ingemarhelander/kalmanrates/issues/1) | Verifiera på riktiga data och tidsgränser |
| **7** | 1 | OIS-data från handledare | **In testing** | measurement/, data/raw/ | — | — | Spåra datakälla, konventioner, saknade värden och instrumentpriser |
| **8** | 3 | Jämföra antal PCA-komponenter | **Not implemented** | PCA-kod finns, studie ej belagd | PCA-del i testDataLimit.m | — | Parameterstudie: komponentantal kontra likelihood, runtime, stabilitet |
| **9** | 3 | UKF eller alternativt Kalmanfilter (prio 3) | **In testing** | clsKalmanIr.m, MEX-kod | MEX-regression (manuell) | — | Bekräfta vald filtervariant och testa mot liten referensmodell |
| **10** | 1 | Modifierad CG med Gram–Schmidt | **In testing** | `find_search_direction.m`; skalning före projektion rättad i #111 | `testFindSearchDirection.m`: normalisering, ortogonalitet, gallring, nollgradient, stora tal och gränser; CI godkänd | [#111](https://github.com/ingemarhelander/kalmanrates/pull/111) | Längre integration med verklig målfunktion och denoising |
| **11** | 2 | BFGS-benchmark med båda linjesökningar | **Not implemented** | Ingen BFGS-väg identifierad | — | — | Beslut om prioritet; implementera och jämför mot baslinje |
| **12** | 1 | Steepest descent utan denoising | **In testing** | `find_sd_direction.m`, SD-val i `kalmanOptimizeMain.m`; #111 stabiliserar normalisering | `testFindSdDirection.m`, `testSdLineSearch.m`; CI godkänd med polynomial och backtracking | [#111](https://github.com/ingemarhelander/kalmanrates/pull/111) | Jämför på verkliga data med båda linjesökningarna |
| **13** | 2 | Jämföra sökriktningsalgoritmer | **Not implemented** | Flera alternativ i kod; ingen studie belagd | — | [#5](https://github.com/ingemarhelander/kalmanrates/issues/5) | Jämför kvalitet, evalueringsantal, tid, brus på samma data |
| **14** | 3 | Alternativ BFGS (prio 3) | **Not implemented** | Ingen identifierad implementering | — | — | Besluta om det prioriteras eller skjuts upp |
| **15** | 3 | Filtrera f och g i denoising (prio 3) | **In testing** | denoise.m innehåller lokal anpassning | test_denoise_quadratic_approximation.m | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Klargör om denna filtrering avses och verifiera separat |
| **16** | 2 | Välja lämplig delrumsdimension | **In testing** | config.noisy_size i kalmanOptimizeMain.m | — | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Studie över dimension, runtime, robusthet, felreduktion |
| **17** | 1 | Välja lämpligt w (ändrat från sigma) | **In testing** | denoise.m och config | Test av riktning, ej parameterstudie | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Definiera w och acceptanskriterium enligt v1.1 |
| **18** | 1 | Projicera till/från delrum | **In testing** | B' * X och B * qsmall i denoise.m | Indirekt denoise-test | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Direkt round-trip-test för ortonormalt basrum |
| **19** | 1 | Lös eq. 96–97 med fixed-point | **In testing** | `denoise.m`, `fixed_or_exact=0` | Båda metoderna körs i denoise-testerna; `testFixedPointMatchesDirect` jämför riktningarna; CI godkänd | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Explicit ekvationsresidual och acceptanstolerans |
| **20** | 1 | Lös eq. 96–97 med invers/pseudoinvers | **In testing** | `denoise.m`, `fixed_or_exact=1` | Jämförelse med fixed-point samt rankbrist-/regulariseringstester; CI godkänd | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Explicit ekvationsresidual och acceptanstolerans |
| **21** | 1 | Sökriktning i delrum | **In testing** | denoise.m returnerar d_prime | test_denoise_quadratic_approximation.m – CI | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Kontrollera riktningsvinkel, ascent och randvillkor |
| **22** | 1 | Första extra punkt i linjesökning | **In testing** | `initial_step_length_main.m` | Indirekt `testLineSearchMain.m`; CI godkänd | [#11](https://github.com/ingemarhelander/kalmanrates/issues/11) | Stäm av gränsfall och aktuell design |
| **23** | 1 | ML-anpassa polynom till f och g | **In testing** | `poly_fit_ml.m`, `select_poly_degree.m` | `testSelectPolyDegree.m`, `testPolyFitDerivatives.m`; CI godkänd | [#17](https://github.com/ingemarhelander/kalmanrates/issues/17) | Oberoende facit för residualer, variansvikter och rankbrist |
| **24** | 1 | Hitta polynommaximum i 1D | **In testing** | `find_step_length.m` söker första lutningsbyte med steg h; `find_step_length_newton.m` använder krökning, rättad i `poly_curvature.m` genom #111 | `testFindStepLength.m`, `testFindStepLengthNewton.m`, `testPolyFitDerivatives.m`; CI godkänd | [#111](https://github.com/ingemarhelander/kalmanrates/pull/111) | Jämför metoderna på verklig Kalman-målfunktion; mät kvalitet och kostnad |
| **25** | 1 | Dynamiskt polynomgradval | **In testing** | `select_poly_degree.m`, LR-baserat gradval | `testSelectPolyDegree.m`; CI godkänd, inklusive `tooLowDegreeIsRaised` | [#14](https://github.com/ingemarhelander/kalmanrates/issues/14) | Kontrollera kravkoppling, kalibrering och runtime |
| **26** | 1 | Residualer för f och riktningsderivata | **In testing** | `poly_fit_ml.m` | Indirekt gradvals- och derivattestning i CI | [#17](https://github.com/ingemarhelander/kalmanrates/issues/17) | Kontrollera residualer mot explicit beräkning |
| **27** | 1 | Statistiskt residualkriterium (reviderat) | **In testing** | LR-kriterium i `select_poly_degree.m` | `testSelectPolyDegree.m`, inklusive falsklarmstest; CI godkänd | [#14](https://github.com/ingemarhelander/kalmanrates/issues/14) | Bekräfta kravnivå och kalibrering över fler scenarier |
| **28** | 1 | Fallback grad 2 vid få punkter | **In testing** | `qMin=2` i `select_poly_degree.m` | `testSelectPolyDegree.m/fewPointsDoNotCrash`; CI godkänd | [#17](https://github.com/ingemarhelander/kalmanrates/issues/17) | Fullständigt beteende vid få eller ogiltiga punkter och singularitet |
| **29** | 2 | Bestäm tröskel för gradval | **In testing** | LR-gränser i `select_poly_degree.m` | `testSelectPolyDegree.m/falseAlarmRateIsNearLevel`; CI godkänd | [#14](https://github.com/ingemarhelander/kalmanrates/issues/14) | Verifiera statistisk nivå över frön och antal punkter |
| **30** | 2 | Hysteresis vid minskande grad | **In testing** | Tidigare lag1-bedömning behöver stämmas av mot nuvarande LR-gradval | Ingen aktuell dedikerad CI-verifiering identifierad | [#15](https://github.com/ingemarhelander/kalmanrates/issues/15) | Bekräfta avsedd design och om kravet kvarstår |
| **31** | 2 | Minsta avstånd mellan punkter | **In testing** | `line_search_main.m` | Indirekt `testLineSearchMain.m`; separat `testEvaluate.m` saknas | [#38](https://github.com/ingemarhelander/kalmanrates/issues/38) | Stäm av aktuell stoppregel och direkt testtäckning |
| **32** | 2 | Minneskrav för fjärrdator | **In testing** | 250-dagarsläge; remote-instruktioner | Ingen mätning i CI | [#1](https://github.com/ingemarhelander/kalmanrates/issues/1) | Protokollera peak RAM och tid med fulla data på simhall |
| **33** | 2 | Dokumentation möjliggör vidareutveckling | **In testing** | README, docs/utveckling.md, kodoversikt | — | — | Praktiskt återuppbyggnadstest på ny miljö |
| **34** | 1 | Full optimering utan manuella steg | **In testing** | `kalmanOptimizeMain.m` | Syntetiska integrationstester i `testOptimizerMultistartResume.m`; CI godkänd | [#112](https://github.com/ingemarhelander/kalmanrates/pull/112) | End-to-end med verklig modell/MEX till dokumenterad stopporsak |
| **35** | 2 | Minst 9 av 10 startpunkter fungerar | **In testing** | Multistart och hantering av ogiltiga starter finns i `kalmanOptimizeMain.m` | Syntetiska tester passerar; 9/10 på verkliga data är inte verifierat | [#19](https://github.com/ingemarhelander/kalmanrates/issues/19) | Definiera 10 startpunkter, kör och dokumentera utfall |
| **36** | 1 | Giltiga startpunkter [struket] | **Struket** | — | — | — | Ersatt/sammanfört med Req. 35 |
| **37** | 2 | Rapportera ogiltig indata | **In testing** | En del validering i selectObservations.m | testDataLimit.m täcker begränsningar | — | Negativa varianser, dimensioner, tomma dataset och NaN |
| **38** | 1 | Total tidsinsats 2160 h ±10% | **In testing** | Tidsrapport i Drive | Administrativ kontroll | — | Jämför rapporterad tid med krav |
| **39** | 1 | Leverans genom Git | **In testing** | Repo finns och används | — | — | Verifiera slutleverans/tagg och installationsanvisning |
| **40** | 1 | Slutpresentation | **Not implemented** | Ingen slutpresentation granskad | — | — | Administrativ leveranskontroll |
| **41** | 1 | Slutrapport | **Not implemented** | Ingen slutrapport granskad | — | — | Administrativ leveranskontroll |
| **42** | 1 | Ändliga värden för giltig indata [struket] | **Struket** | — | — | — | Följs praktiskt av Req. 35 |
| **43** | 1 | Denoising minskar numeriskt brus | **In testing** | denoise.m | Syntetiskt riktningstest i CI | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Mät faktiskt brus i f/g, inte enbart riktningsvinkel |
| **44** | 1 | Reproducerbarhet samma start och data | **In testing** | Seedstyrd multistart, kompatibilitetskontroll vid resume | Samma seed, historik och upprepade återstarter testas i `testOptimizerMultistartResume.m`; CI godkänd | [#112](https://github.com/ingemarhelander/kalmanrates/pull/112) | Repetera hela optimeringen med verklig modell och jämför parametrar/målfunktion |
| **45** | 1 | Git används för versionshantering | **Approved** | Aktivt Git-repository och commits | Git-historik | — | Bibehåll repo-spårning |
| **46** | 1 | Tester och definition of done per delsystem | **In testing** | `tests/`, `TEST_STATUS.md` och denna matris | 15 CI-testfiler, 188/188 godkända på `9b09d82`; inte alla delsystem täcks | — | Definiera återstående DoD för prissättning, Kalman och full optimering |
| **47** | 1 | Denoising på kända brusiga testfunktioner | **In testing** | `test_denoise_quadratic_approximation.m` | Kvadratisk, kubisk och sinusfunktion för båda metoderna samt numeriska specialfall; CI godkänd | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Fler brusnivåer/frön och mått för faktisk brusreduktion |
| **48** | 1 | Jämförelse med AI-kodad referens | **Not implemented** | Inget motsvarande jämförelsetest identifierat | — | — | Avgränsa delsystem, oberoende referens, matchande indata |
| **49** | 1 | Utanför träningsperioden (out-of-sample) | **In testing** | `buildKalmanModel.m`, `experimentPeriods.m`, `evaluateOutOfSample.m` och optimeringsskript | `testExperimentPeriods.m`, `testDataSelection.m` passerar; full OOS-körning ej verifierad här | — | Verkliga holdout-data, läckagekontroll, mått och baslinje |
| **50** | 2 | Verifiera ekvation 86 | **Not implemented** | Inget riktat testsuite-test identifierat | — | — | Syntetiskt jämviktsresidualtest för y, Sbar, alpha |
| **51** | 2 | Verifiera ekvationer 96–97 | **Not implemented** | Ingen explicit residualassertion identifierad | — | [#2](https://github.com/ingemarhelander/kalmanrates/issues/2) | Testa stationaritet i båda lösningsmetoderna |
| **52** | 1 | Starta optimering från flera startpunkter | **In testing** | Konfigurerbar multistart i `kalmanOptimizeMain.m` | Seed, perturbationer, gränser och bästa körning testas i `testOptimizerMultistartResume.m`; CI godkänd | [#112](https://github.com/ingemarhelander/kalmanrates/pull/112) | Integration med verkliga data och krav 35:s 10 starter |
| **53** | 1 | Pre-filtrering med Kalman | **Not implemented** | Design anger planerad pre-filtrering | Inga identifierade tester | — | Avgränsa interface/algoritm och planera syntetiskt referenstest |
| **54** | 1 | Stoppkriterium för ny linjesökning | **In testing** | `line_search_main.m` | `testLineSearchMain.m`, inklusive bästa uppmätta punkt; CI godkänd. Separat `testEvaluate.m` saknas | [#38](https://github.com/ingemarhelander/kalmanrates/issues/38) | Stäm av design och direkt täckning av varje stopporsak |

## CI-täckning och återstående verifiering

Exakt urval och testkommando finns i [TEST_STATUS.md](TEST_STATUS.md) och `.github/workflows/matlab-tests.yml`. Workflowen körs vid push till main, pull request mot main och manuellt.

| Kategori | Område | Verifiering |
|---|---|---|
| Aktuell MEX-oberoende CI | 15 testfiler: data/perioder, linjesökning/gradval/derivator/Newton, SD/CG, denoising, multistart/resume och sweep | [188/188 godkända på `9b09d82`](https://github.com/ingemarhelander/kalmanrates/actions/runs/47856652606), 2026-12-07, MATLAB R2026b, Ubuntu 26.04 |
| Historiska CI-resultat | Äldre femfilerssvit och tidigare misslyckanden | Historik i TEST_STATUS.md; ska inte användas som aktuell status |
| MEX/AD och marknadsdata | `testAdCounts.m`, `checkMexRegression.m`, verkliga modell-/datafiler | Separat kompatibel miljö behövs; inte verifierat genom denna CI |
| Direkt stoppkriterietest | `testEvaluate.m` saknas på aktuell main | Stäm av aktuell design och behov av separat test |
| Full optimering och prestanda | Med/utan Newton, backtracking/polynomial, denoise och verkliga data | Kontrollerad jämförelse återstår; förbättring är inte visad av enbart grön CI |

## Prioriterade åtgärder

| Prio | Åtgärd | Krav |
|---|---|---|
| **P0** | Kör hela kedjan med en liten realistisk modell och kompatibel MEX. Dokumentera start, data, inställningar, stopporsak och bästa resultat. | 3, 34, 44 |
| **P0** | Jämför med/utan Newton och backtracking/polynomial med samma data, start och budget. Mät bästa värde, gradientnorm, antal utvärderingar och tid. | 12–13, 24 |
| **P1** | Kör 10 verkliga starter; kontrollera resume, historik och sweepens rapportering från bästa punkt. | 35, 44, 52 |
| **P1** | Verifiera OOS-kedjan och frånvaro av dataläckage på verkliga data. | 6, 49 |
| **P1** | Stäm av stoppregler och kvarvarande krav-/designbeslut. | 31, 54 |
| **P1** | Verifiera denoising mot ekvationsresidualer och faktisk brusreduktion i f/g. | 17–21, 43, 50–51 |
| **P2** | Följ upp övriga tidigare luckor: BFGS, PCA-studie, AI-referens, pre-filtrering och dokumentleveranser. Dessa har inte nyverifierats här. | Se kravraderna ovan |

## Föreslagen metod när designen ändras

1. Ändra **inte** godkännandestatus direkt baserat på en stängd Issue. Koppla först krav → kod → test → faktisk testlogg/commit.
2. Markera berörda krav som **Design pending** (notering) och behåll **In testing** tills beteendet är fastställt.
3. Dokumentera i befintligt Issue vilka testfall som blir ogiltiga och vilka som ska läggas till.
4. Vid ny implementering: definiera testfall, tolerans och reproducerbar indata innan funktionen får **Approved**.
5. För varje godkännande: logga commit, MATLAB/MEX-version, data, testkommando, resultatlänk och kvarvarande undantag i `docs/TEST_STATUS.md`.

## Avgränsningar / öppna frågor

- Uppdateringen bygger på aktuell källkod och en faktiskt genomförd CI-körning. Ingen ny lokal MATLAB-/MEX-körning gjordes här. Övriga krav behåller den äldre inventeringens begränsningar.
- Version 1.1 från ursprungsinventeringen används som norm. Senaste godkända kravbaslinje behöver bekräftas med dokumentationsansvarig; inga nya specifikationer har granskats här.
- För Req. 19–20 och 50–51 måste ekvationsreferenserna och avsedd numerisk tolerans bekräftas innan de markeras som godkända.
- Den här filen är en separat *analysmatris*. Behåll `docs/TEST_STATUS.md` som kortfattad operativ statusöversikt; länka hit därifrån för detaljer.
