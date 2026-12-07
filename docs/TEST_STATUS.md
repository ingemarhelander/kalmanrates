# TATA85 – teststatus och verifieringsplan

**Testansvarig:** Isak Ekbom

**Senast uppdaterat:** 2026-12-07

**Verifierad kodversion:** `main`, `9b09d820ded0510fd4917c571038e69b2eca72f0`

**Underlag:** aktuell kod, workflow och faktisk CI-logg samt tidigare rapporterade lokala körningar. Se även [kravmatrisen](TATA85_REQUIREMENTS_TEST_MATRIX.md).

> **Aktuell CI-status: 188 godkända, 0 misslyckade, 0 ofullständiga**, i 15 MEX-oberoende testfiler. Körningen gjordes efter merge av både [PR #111](https://github.com/ingemarhelander/kalmanrates/pull/111) och [PR #112](https://github.com/ingemarhelander/kalmanrates/pull/112), i den ordningen. [Verifierad körning](https://github.com/ingemarhelander/kalmanrates/actions/runs/47856652606).
>
> Detta verifierar testfallen, inte hela Kalmanoptimeringen med verklig marknadsdata/MEX eller att Newton ger bättre optimeringsresultat.

## Statusdefinitioner

| Status | Betydelse |
|---|---|
| **Approved** | Verifierat mot definierat beteende med relevant passerat test, dokumenterad miljö och commit. |
| **In testing** | Implementerat men ännu inte fullständigt verifierat. |
| **Fix required** | Ett reproducerbart problem eller relevant misslyckat test är dokumenterat. |
| **Not implemented** | Den avsedda funktionaliteten saknas fortfarande. |

Testningen fokuserar på gruppens egna implementationer, förändringar av Jörgens ursprungskod och integrationen mellan dessa. Oförändrad ursprungskod kvalitetssäkras inte från grunden. `Design pending` är en extra notering när förväntat beteende behöver beslutas.

## Funktionsöversikt

Statusen gäller hela funktionsområdet. Godkända syntetiska testfall räcker inte ensamma för full acceptans av ett krav.

| Funktion | Status | Verifierat på aktuell main | Återstående verifiering |
|---|---|---|---|
| Dataurval, kort PCA-historik och experimentperioder | **In testing** | `testDataLimit.m`, `testDataSelection.m`, `testExperimentPeriods.m` passerar. | Modellbygge och tidsuppdelning på verkliga data. |
| Linjesökning | **In testing** | `testLineSearchMain.m` passerar, inklusive exakt växande funktion och separat brusigt fall. #111 uppdaterar det föråldrade monotonitetstestet. | Verklig Kalman-målfunktion. |
| ML-anpassning och LR-baserat polynomgradval | **In testing** | `testSelectPolyDegree.m` och `testPolyFitDerivatives.m` passerar. Även det tidigare misslyckade `tooLowDegreeIsRaised` passerar nu. | Statistisk kalibrering och koppling till krav/design. |
| Polynommaximum och Newtonsteg | **In testing** | `testFindStepLength.m`, `testFindStepLengthNewton.m`, `testPolyFitDerivatives.m` passerar. #111 rättar krökningen efter poltransformationen. | Jämför med/utan Newton med samma verkliga data och startpunkt. |
| SD och CG/sökriktning | **In testing** | `testFindSdDirection.m`, `testFindSearchDirection.m`, `testSdLineSearch.m` passerar. #111 rättar normalisering vid stora ändliga gradienter. Ortogonalitet, gallring och gränsskalning testas. | Längre körningar med verklig målfunktion. |
| Denoising/kvadratisk approximation | **In testing** | `test_denoise_quadratic_approximation.m` passerar för båda lösningsmetoderna; bland annat riktning, avståndsviktning, rankbrist och gränser testas. | Ekvationsresidualer, faktisk brusreduktion i f/g och full integration. |
| Multistart | **In testing** | Syntetiska tester i `testOptimizerMultistartResume.m`: reproducerbara startpunkter, ogiltiga starter och val av bästa punkt. | Minst 9/10 giltiga körningar på verkliga data enligt krav 35. |
| Återstart (resume) | **In testing** | #112 bevarar historik och bästa punkt separat, fortsätter från sista iterationen och kontrollerar kompatibilitet. Upprepade återstarter, äldre filer och ändrad iterationsbudget testas. | Verkliga modell-/progressfiler och MEX. |
| Parametersvepning | **In testing** | `testKalmanOptimizeSweep.m`, `testOptimizerSweepResults.m` passerar. #112 rapporterar värde och gradientnorm från bästa sparade punkt. | Jämförelser på samma verkliga data och kontroll av rapporterade resultat. |
| Stoppkriterier | **In testing** / Design pending | Linjesökningsintegration testas; separat `testEvaluate.m` finns inte i main. | Stäm av design mot #36/#38 och krav 31/54. |
| AD/MEX-gradient | **In testing** | Ingår inte i den MEX-oberoende CI-sviten. | `testAdCounts.m`, `checkMexRegression.m` och finit differens med kompatibel MATLAB/MEX. |
| Full optimeringsloop och out-of-sample | **In testing** | Syntetisk optimeringsintegration och validering av perioder finns. Ingen ny fullständig marknadsdata-/MEX-verifiering beläggs här. | Hela kedjan med verkliga data, utan dataläckage, med dokumenterad konvergens. |

## Automatisk testning

Workflow: `.github/workflows/matlab-tests.yml`. Körs vid push till main, pull request mot main och manuellt via Actions. Aktuellt kommando:

```matlab
setupPaths;
testFiles = {
    'tests/testDataLimit.m'
    'tests/testLineSearchMain.m'
    'tests/testSelectPolyDegree.m'
    'tests/testPolyFitDerivatives.m'
    'tests/test_denoise_quadratic_approximation.m'
    'tests/testFindSearchDirection.m'
    'tests/testFindSdDirection.m'
    'tests/testSdLineSearch.m'
    'tests/testFindStepLength.m'
    'tests/testFindStepLengthNewton.m'
    'tests/testKalmanOptimizeSweep.m'
    'tests/testOptimizerMultistartResume.m'
    'tests/testOptimizerSweepResults.m'
    'tests/testDataSelection.m'
    'tests/testExperimentPeriods.m'
};
results = runtests(testFiles);
disp(table(results));
assertSuccess(results);
```

**Senaste verifierade körning:** 2026-12-07, MATLAB R2026b, GitHub Actions, Ubuntu 26.04, commit `9b09d82`: **188/188 godkända**, inga ofullständiga. Resultattabellen och körningens success-status har kontrollerats. Ingen ny lokal MATLAB-körning gjordes vid dokumentuppdateringen.

Det tidigare MATLAB-licensfelet (-1.2) är historiskt; senaste main-körningen startade MATLAB och körde testerna. Loggen innehåller dock en varning om att R2026b inte stöds på runnerns Ubuntu 26.04. Följ upp runner-versionen separat trots godkänt resultat.

**Utanför urvalet:** verklig marknadsdata, MEX/AD-regression, full optimering, längre denoise-/CG-körningar och prestationsjämförelse med/utan Newton.

## Verifieringslogg

| Datum | Kodversion / ändring | Miljö och underlag | Resultat / slutsats |
|---|---|---|---|
| 2026-11-16 | `61f05edf`, äldre begränsat urval | Ubuntu, MATLAB R2026b, [CI](https://github.com/ingemarhelander/kalmanrates/actions/runs/43884499822) | Godkänd historisk körning; inte full funktionell verifiering. |
| 2026-11-16 | `79214cf9`, äldre femfilerssvit | Ubuntu, MATLAB R2026b, [CI](https://github.com/ingemarhelander/kalmanrates/actions/runs/43886139997) | Godkänd historisk körning. |
| 2026-11-16 | `84a475d`, äldre sexfilerssvit med `testEvaluate.m` | Ubuntu, MATLAB R2026b, [CI](https://github.com/ingemarhelander/kalmanrates/actions/runs/43897123079) | Historiskt godkänd; testfilen finns inte på aktuell main. |
| 2026-11-22 | `794a49ef`, äldre CI | [CI](https://github.com/ingemarhelander/kalmanrates/actions/runs/45042917181) | Fyra CG-tester passerade, men `tooLowDegreeIsRaised` misslyckades. Det testet passerar på aktuell main. |
| 2026-12-07 | #111, head `c8b8431`, merge `f45b17d` | Tidigare rapporterad lokal körning: Windows, MATLAB R2026b. Även [PR-CI](https://github.com/ingemarhelander/kalmanrates/actions/runs/47830841472) verifierad. | 148/148 godkända. Rättad transformerad krökning, SD/CG-normalisering och föråldrat linjesökningstest. |
| 2026-12-07 | #112 före merge, head `0d6a4ec` | Tidigare rapporterad lokal körning: Windows, MATLAB R2026b; [PR-beskrivning](https://github.com/ingemarhelander/kalmanrates/pull/112) | 40/40 berörda tester godkända; dåvarande hela urvalet 125/126. Enda felet rättas i #111. Detta är inte aktuell main-status. |
| 2026-12-07 | Main efter #111 och #112, `9b09d820ded0510fd4917c571038e69b2eca72f0` | Ubuntu 26.04, MATLAB R2026b, [CI och resultattabell](https://github.com/ingemarhelander/kalmanrates/actions/runs/47856652606) | **188 godkända, 0 misslyckade, 0 ofullständiga.** Sammanslaget urval passerar; marknadsdata/MEX återstår. |

## Godkännandekriterier

Ett krav får byta till **Approved** när beteendet är fastställt mot gällande krav/design, relevanta tester har passerat på aktuell kod och väsentliga numeriska egenskaper är verifierade. Bevis ska ange commit, testkommando, miljö, datum och resultatlänk. Merge och grön CI innebär inte automatiskt att hela kravområdet är godkänt.

## Testplan framåt, i prioritetsordning

1. Kör hela optimeringskedjan på en liten realistisk modell med kompatibel MEX och dokumenterade indata.
2. Jämför med/utan Newton samt backtracking/polynomlinjesökning från samma startpunkt och med samma data, budget och inställningar. Mät bästa målfunktionsvärde, gradientnorm, antal utvärderingar och tid. Någon prestandaförbättring är ännu inte visad.
3. Verifiera multistart, upprepade återstarter och parametersvepning med verkliga filer. Kontrollera bästa resultat och historik; kör 10 definierade starter för krav 35.
4. Verifiera AD/MEX-gradient, tidsuppdelning och out-of-sample utan dataläckage.
5. Följ upp designbeslut för stoppkriterier, denoisingens ekvationsresidualer och övriga luckor i kravmatrisen.

När en design ändras: identifiera berörda tester och behåll **In testing** tills det nya beteendet verifierats.
