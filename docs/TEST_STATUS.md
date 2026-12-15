# TATA85 – teststatus och verifieringsplan

**Testansvarig:** Isak Ekbom. **Uppdaterad:** 2026-12-14.

**Dokumentsammanställning 2026-12-14:** statusunderlaget från main den 10 december har bevarats och kompletterats med historiska lokala Newton-/gradientresultat från 7 december. Ingen ny testkörning eller omprövning av kravstatus har gjorts.

**Bedömningsbas för publiceringspaketet:** senaste main `c8d87131f51d49f2a9d7b332930916c3a86b87df` med nio nya P1-testklasser, två fixtures och `checkP1Acceptance.m`. Den samlade publiceringskontrollen beskrivs längst ned. Äldre resultat längre ned anger sin egen historiska bas; de har inte flyttats mellan versioner utan omkörning. Produktionskod, CI-lista och Idas befintliga tester är oförändrade av detta paket.

**Kravbaslinje:** användarens PDF v1.1 (versionshistorik 2026-11-13, export 2026-12-09), läst och kontrollerad. Se [fullständig kravmatris](TATA85_REQUIREMENTS_TEST_MATRIX.md). Dessa två filer är nu den löpande statusen; tidigare fristående rapporter är historik och uppdateras inte. Den andra worktreens lokala ändringar bevaras.

## Aktuell status

**P1: 22 tekniskt godkända, 11 ej verifierade och 1 underkänt mot kravtexten (21).** Krav 18 har tillkommit som tekniskt godkänt efter oberoende projektionsfacit. Krav 43 har nu direkt numeriskt delbevis men är inte fullt verifierat; fyra nya modell-f-kontroller är röda, se senaste noteringen. Dessa är inte fyra konstaterade nya produktionsbuggar. Krav 21 behöver krav/design-avstämning med ansvariga; se reproduktionen nedan. Detta är inte ett formellt leveransbeslut. Slutrapport och presentation är ännu inte färdiga enligt användaren.

Följande tabell är den tidigare breda körningen på `7290f82`, före det nya ekvationspaketet; se senaste resultat längst ned.

| Körning, MATLAB R2026b Update 1 / Windows PCWIN64 | Totalt | Godkända | Misslyckade | Ofullständiga |
|---|---:|---:|---:|---:|
| Idas befintliga denoise-fil | 14 | 14 | 0 | 0 |
| Nytt avgränsat delrumstest för krav 21 | 12 | 4 | 8 | 0 |
| Aktuellt P1-urval | 43 | 35 | 8 | 0 |
| Hela `tests/`, inklusive AD-MEX | 234 | 226 | 8 | 0 |
| `AI_Tests/` | 4 | 4 | 0 | 0 |
| **Alla unika automatiska testfall** | **238** | **230** | **8** | **0** |

P1-urvalet och denoise-filerna ingår i hela sviten och ska inte dubbelräknas. Alla 226 testfall som passerade före detta paket passerar fortfarande. De åtta felen är samma delrumsegenskap i åtta parametriseringar, inte åtta separata produktionsbuggar. `assertSuccess` ger förväntat felstatus; inga tester filtreras bort och inga toleranser har försvagats. Kandidatens CI-lista innehåller även de röda fallen och ska inte beskrivas som grön.

## Krav 21: reproducerad avvikelse efter ascent-korrigering

Kravspecifikationen s.9 kräver en sökriktning inom delrummet. Det nya testet använder ett tvådimensionellt delrum av R³, deterministiska kvadratiska observationer och en störd aktuell gradient med komponent utanför delrummet. En ascentriktning inom delrummet finns i samma fall.

- Relativ delrumsresidual är `norm(d-B*(B'*d))/norm(d)` för ortonormalt B.
- Samma data med enbart ascent-korrigeringen avstängd ger residual **0**.
- Med default `denoise_min_cos_angle=1e-7` blir residualen **0.526265331977**.
- Med `minCos=0.1` blir den **0.590293994236**.
- Både fixed-point (`0`) och direkt metod (`1`) samt xy- och xz-delrum ger samma avvikelse. Toleransen är 1e-12. De fyra fallen med konsistent gradient passerar.

Orsaken är att `denoise.m` efter modellsteget normaliserar **hela g** och vrider riktningen i planet mellan denna och d. Har g en normaldel kan vridningen lämna span(B). Detta är långt över avrundningsnivå och isolerat till efterbehandlingen i dessa kontrollfall. Det visar inte att ekvation 96–97 är felaktigt lösta.

Ascent-vridningen är en avsiktlig design i commit `9ad18b0` av Sebbe. [#53:s sista kommentar](https://github.com/ingemarhelander/kalmanrates/issues/53#issuecomment-7193160230) nämner ett handledarbeslut om ascent/linjesökning, men inget uttryckligt undantag från delrumskravet. Därför dokumenteras en **krav/design-avvikelse**: slutriktningen uppfyller inte den bokstavliga delrumsegenskapen. Inga produktionsrättningar har gjorts på antagandet att handledarbeslutet saknar betydelse. [#102](https://github.com/ingemarhelander/kalmanrates/issues/102) gäller Newtonriktningen och Juliana har bett om tester i ärendet.

**Nästa rättning att granska:** arbeta med projicerad gradient/riktning i delrummet; hantera explicit noll projicerad gradient och om önskad minCos inte går att nå. Behåll både delrums- och ascent-assertions. Att projicera slutresultatet utan ny kontroll räcker inte som verifierad lösning. Detta behöver stämmas av med Sebbe/Juliana/Ida; inga meddelanden har skickats.

## Inventering av Idas arbete – återanvändning

| Befintligt underlag | Vad som redan täcks | Kvarvarande P1-bevis |
|---|---|---|
| `test_denoise_quadratic_approximation.m`, 14/14 passerar | Kvadratisk/kubisk/sinus med brus; båda metoderna; metodjämförelse; distance weighting; ascent-vinkel; gränser; otillräckliga/kollineära punkter; spread/regularisering; delad historik | Slutriktning i strikt mindre delrum (21, nu reproducerat); explicit ekvationsresidual (19–20); motiverat w (17); direkt f/g-brusmått (43) |
| Idas oförändrade `demo_denoise.m`, återkörd | 100 försök, seed 42, direkt metod: medelvinkel **30.9638° → 3.7356°**, förbättring i **100%** | Demonstrationen mäter riktning, inte f/g-fel. Centrumgradientens störning är samma konstruerade vinkel varje försök; resultatet ska inte generaliseras till godtyckligt brus |
| [Öppna #94](https://github.com/ingemarhelander/kalmanrates/issues/94) | w, distance weight scale, fixed/exact, check spread, spread removal method, noisy_size är Idas befintliga studieområde | Inga kommentarer/resultatlänkar vid inventeringen. Be om hennes befintliga resultat innan kompletterande parameterstudier planeras |
| `origin/ida-experimentation`, `a69958c` | Experimentgren inventerad; ingen implementation eller studie kopierad | Inga nya studie-CSV:er identifierade i grenens träd; detta säger inget om Idas lokala arbete |

Idas testfil och produktionskod är byte-för-byte oförändrade mot main. Det nya testet är en smal komplettering till de befintliga vinkeltesten, inte en ny brus-/parameterstudie.

## Övrigt verifierat P1-underlag

- **Krav 24:** avser lokalt maximum enligt användarens förtydligande. Tester för första lokala maximum även när ändpunkt/senare topp är högre passerar. De tidigare två globala maximumfelen var felaktig testförväntan, inte aktuella kodfel.
- **Marknadsmodell:** tidigare 13 verkliga körningar med SD, CG/denoise och backtracking passerade; upprepningar gav exakt samma starter, historik och optimum. Sparat f/g återutvärderades med riktig MEX. De stoppade på iterationsbudget: numerisk konvergens är inte visad.
- **Out-of-sample:** en ny modell byggdes med 20 IS-dagar (2005-08-15–2005-09-09) och 5 OOS-dagar (2005-09-12–2005-09-16), PCA-cutoff 2005-09-10. Två starter, villkorad OOS-likelihood och normalisering verifierades; ändrade holdout-kurvor ändrar inte PCA-träningskomponenterna i separat test. Ingen generell prestandagaranti ges.
- **AI-referens:** CG jämförd med befintlig AI/SVD-kod på matchande indata; återstående delsystem behövs för hela krav 48.

Tidigare bevis: [P1-/marknads-/OOS-resultat](validation/p1-spec-followup-2026-12-09/). Aktuella bevis: [P1-resultat](validation/denoise-subspace-2026-12-09/targeted.csv), [hela sviten](validation/denoise-subspace-2026-12-09/full.csv), [befintliga demoresultat](validation/denoise-subspace-2026-12-09/existing-demo-results.csv), [helkörningens logg](validation/denoise-subspace-2026-12-09/matlab-full.log). Filhashar och oförändrad test-/produktionskod kontrolleras i samma katalog.

## Automatisk testning och CI-avgränsning

Från reporoten:

```matlab
setupPaths;
[targeted, allResults] = checkP1Acceptance(absoluteOutputDirectory);
```

Köraren sparar CSV för P1, hela `tests/` och `AI_Tests/` **före** `assertSuccess`. Förväntad felstatus för de kända krav-21-avvikelserna och de starkare modell-f-kontrollerna för 43. Inga sådana assertions filtreras bort. Snabb reproduktion av delrumsfallet:

```matlab
setupPaths;
results = runtests({'tests/test_denoise_quadratic_approximation.m', ...
    'tests/testP1DenoiseSubspace.m'});
assertSuccess(results);
```

Workflow `.github/workflows/matlab-tests.yml` använder en explicit portabel fillista och är oförändrad i detta publiceringspaket. De nya P1-klasserna och det redan publicerade delrumstestet ingår inte i ordinarie CI-urval; kör `checkP1Acceptance` för hela paketet, inklusive de kända röda diagnostiska testerna. AD-MEX-testet ingår i hela lokala `tests/` och kräver en lokalt byggd test-MEX. Senast verifierad main-CI före paketpubliceringen är [success på c8d8713](https://github.com/ingemarhelander/kalmanrates/actions/runs/48563330592); det betyder inte att alla P1-tester passerar.

Actions historiska licensfel **-1.2** reproducerades inte. De kända röda fallen är numeriska delrums-/modellassertions, inga uppstarts-/licensfel. Köraren återställer Windows PowerShells modulsökväg temporärt för `Get-FileHash`; ingen produktionskod ändras. Verkliga PCT-processworkers har inte verifierats.

## Historiska lokala Newton- och gradientförsök, 2026-12-07

Dessa resultat kompletterar den senare P1-verifieringen ovan och gäller kodversion `9b09d820ded0510fd4917c571038e69b2eca72f0`, inte en ny körning på aktuell main. De ändrar inga kravstatusar och räknas inte in i publiceringskontrollens 297 testfall. Rapporter och mätunderlag bevaras lokalt och ingår inte i denna dokumentationsuppdatering; senare CG-/denoise-/OOS-verifiering redovisas i detta statusdokument.

Åtta SD-körningar med verklig data och lokal MEX genomfördes: 20 respektive 50 datum, grid/Newton, tio iterationer och två upprepningar per kombination. Samma startpunkt och inställningar användes inom varje jämförelse, utan denoising.

| Antal datum | Bästa värde, grid / Newton | Målfunktionsanrop, grid / Newton | Slutsats |
|---|---|---|---|
| 20 | 4714.046201 / 4714.046201 | 175 / 169 | Samma bästa värde, 3.43 procent färre anrop med Newton. |
| 50 | 11669.019705 / 11669.339033 | 176 / 172 | Marginellt högre bästa värde, 2.27 procent färre anrop med Newton. |

Bästa värden och anropsantal var identiska mellan upprepningarna. Ny MEX-utvärdering av alla åtta sparade optimum gav exakt samma värde och gradient som lagrats. Alla stannade vid iterationsgränsen; konvergens är inte visad. PCA/modellinitialisering återanvändes från bredare historik och OOS testades inte i just detta försök. Newtonrapport, inställningar och mätunderlag bevaras lokalt och ingår inte i repot.

En separat kontroll av samma försöks fyra start-/slutpunkter gav stabil överensstämmelse mellan MEX-gradient och finita differenser i 117 riktade koordinat-/riktningsprov, med felmått och tolerans 1e-4 enligt rapporten. Två steglängdskänsliga fall följdes upp med tätare steg och oförändrad tolerans. Detta är stickprov, inte full verifiering av alla gradientkomponenter eller AD/MEX-regressionen.

Variansparametrarna dominerade den råa gradienten, medan thetaF nästan inte ändrades under tio iterationer. Små kontrollerade thetaF-perturbationer förbättrade målfunktionen vid båda slutpunkterna. Punkterna var alltså inte stationära. Ingen Rosenbrock-liknande krökning undersöktes och ingen produktionskod eller optimeringsinställning ändrades. Gradientrapport, metod och mätunderlag bevaras lokalt och ingår inte i repot. Resultaten motiverar ett separat försök med konsekvent parameterskalning; någon effekt av en sådan ändring verifierades inte här.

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
| 2026-12-09 | Main `7290f82` + tidigare P1-testpaket | Windows, MATLAB R2026b Update 1, verklig marknadsmodell/MEX och ny IS/OOS-modell | 226/226 automatiska testfall godkända; 13 riktiga körningar och två riktiga OOS-starter passerade. Kort budget är inte konvergens. |
| 2026-12-09 | Samma produktionskod + `testP1DenoiseSubspace` | Idas 14 befintliga tester återanvända, smalt 3D-delrumstest och 100 försök i befintlig demo | **230 godkända, 8 misslyckade, 0 ofullständiga av 238**. Alla tidigare fall passerar; en reproducerad krav/design-avvikelse för 21 i åtta parametriseringar. |

## Godkännandekriterier och nästa steg

Godkänt kräver förankrat beteende, relevanta passerade tester och bevis med kodversion, miljö, datum och resultat. Det är en teknisk bedömning, inte en formell beställaracceptans. Se kravmatrisen för alla 34 P1; äldre In testing motsvarar i huvudsak Ej verifierat.

1. Stäm av och rätta krav 21:s slutliga delrumsegenskap med berörda ägare, utan att försvaga testet.
2. Projektions-/ekvationsfacit för 18–20 finns nu och passerar. Vikternas definitioner är hittade; den tidigare läsningen som tilde-vikter var felaktig. Användaren har uttryckligen angett att Jörgens bekräftelse inte behövs nu. Återanvänd Idas fall/#94 för 17/43; komplettera direkt f/g-brusmått utan en parallell parameterstudie.
3. Följ prefilter-arbetet #68 för 53; komplettera AI-/DoD-underlag för 48/46.
4. Användartest, dataproveniens, tidsrapport, slutrapport/presentation och Git-slutleverans återstår. Krav 35:s 9/10 är P2 och är inte automatiskt uppfyllt av tre testade starter.

Inga nya Markdown-filer har skapats. Endast dessa två statusdokument uppdateras löpande. Övriga P1-ändringar är fortfarande lokala; endast delrumstestet har committats och pushats efter användarens nya klartecken. Inga PR:er, issues, gruppmeddelanden eller merges har gjorts av oss. Produktionskod, Idas testfil och den andra worktreens lokala ändringar är bevarade.

## Publicering av delrumstestet på main, 2026-12-09

Efter användarens begäran att lägga testet på main publicerades **enbart** [`tests/testP1DenoiseSubspace.m`](https://github.com/ingemarhelander/kalmanrates/blob/26e482f194dee3277482036f24587b39eeff9459/tests/testP1DenoiseSubspace.m) i commit [`26e482f`](https://github.com/ingemarhelander/kalmanrates/commit/26e482f194dee3277482036f24587b39eeff9459). Committen innehåller en fil, 68 tillagda rader. Publicerat innehåll har lästs tillbaka från GitHub och jämförts med den testade filen. Inga assertions ändrades.

Basen uppdaterades först till `367b774` efter Idas PR #121, som ändrar Newton-/q-val och riktningshistorik. Ny lokal kontroll på denna bas: **15/15 befintliga denoise-tester passerar**; det nya testet ger **4 godkända och 8 misslyckade**. Hela `tests/`: **196 godkända, 8 misslyckade, 0 ofullständiga av 204**, alltså alla 192 befintliga fall godkända. Detta är den isolerade main-versionens svit; övriga opublicerade P1-testfiler ingår inte. [CSV och logg](validation/req21-publication-2026-12-09/).

Den befintliga portabla CI-listan är oförändrad och inkluderar **inte** det nya testet. Det publiceras som ett explicit diagnostiskt reproduktionstest för gruppens granskning. `setupPaths; runtests('tests/testP1DenoiseSubspace.m')` och hela `runtests('tests')` visar de åtta kända kravet-21-felen. [Publiceringens CI-körning](https://github.com/ingemarhelander/kalmanrates/actions/runs/48329415990) har verifierats **completed / success** på `26e482f`. Detta gäller befintligt CI-urval och innebär inte att det nya testet eller krav 21 är godkänt.

Den breda P1-bedömningen och de tidigare marknads-/OOS-körningarna ovan avser fortfarande `7290f82`; de är inte automatiskt nyverifierade efter alla ändringar i #121. Delrumsavvikelsen har däremot reproducerats även på `367b774`.

## Oberoende modell-/brusfacit för 19–20, 2026-12-09

`tests/testP1DenoiseNoiseEquations.m` ger **14/14 godkända, 0 ofullständiga**. Sex fall per metod återanvänder Idas kvadratiska/kubiska/sinusfunktioner, moln och seeds 11/22/33, med standardvikter samt ett fast fall med olika funktions-/gradientvikter. Ett ytterligare fall per metod återanvänder hennes nästan kollineära punktmoln. Detta är ett deterministiskt ekvationsfacit, ingen parameterstudie.

Facit löser gemensamt `min ||sqrt(W)*(z-H*y-e)||^2 + ||e||^2` med en rektangulär LS-design i fysiska koordinater. Det använder inte produktionskodens Schurkomplement, fixed-point-iteration, skalning eller dupliceringsmatris. Både modellkoefficienter och brus jämförs med facit i de tolv välkonditionerade fallen. Alla fjorton kontrollerar modellstationaritet `H'*W*(H*y+e-z)=0` och brusstationaritet `W*(H*y+e-z)+e=0`. För funktionsdelen är den senare `-w_xi*f + w_xi*a'*y + (1+w_xi)*e = 0`, med motsvarande gradientekvation.

- Fast normaliserad residualtolerans: **2e-10**; relativ koefficient-/brustolerans: **2e-9**, fastställda före körning.
- Välkonditionerade fall: största residual **5.149e-14**, största relativa avvikelse från LS-facit **1.148e-12**.
- Nästan kollineärt fall: residual **1.096e-11** (fixed-point), **1.203e-10** (direkt). Inget koefficientfacit används för det nästan oidentifierbara fallet.
- Fixed-point ger samma redan kända `fixed_point:noConvergence` efter 1 000 iterationer, sista ändring **2.562e-09**. Residualen passerar trots varningen; detta är inte ett nytt bevis på felaktig lösning. Varningen döljs inte.

Produktionsfunktionens privata anpassningsdel exponeras i en temporär testkopia, med enbart namnbyte av ingångsfunktionen; samtliga beräkningsfunktioner hämtas oförändrade från `denoise.m`. Kopian och sökvägsändringen städas av testet. Hela denna funktionssvans är kontrollerad identisk mellan QA-basen och senaste `origin/main`, **26e482f**, med normaliserad SHA256 `fdd4ac21503fc1de65d25009cb9372b846731469a8e1fd9716af73549b1420e7`. Ingen produktionsfil eller befintligt test behöver ändras för åtkomst.

**19–20 är tekniskt godkända för den implementerade lokala modellen:** båda metoderna uppfyller målfunktionens stationaritetsvillkor i de körda fallen. Användaren har angett att bekräftelse från Jörgen inte behövs nu; den dokumenterade teckenrättningen i källan är därför inget vänteläge. Direkt lösning via Cholesky är ett numeriskt sätt att tillämpa inversen utan att bilda den explicit. Någon generell garanti för singulära problem/pseudoinvers påstås inte; produktionens spread-reduktion/regularisering och fixed-point-varningen dokumenteras fortsatt som begränsningar. Detaljer om källans notation och det exakta motexemplet finns nedan.

Ändrat i denna omgång: den nya testfilen, tillägg i `scripts/checkP1Acceptance.m` och dessa två statusdokument. Inga nya Markdown-filer, produktionsändringar, commits, pushar eller meddelanden. [CSV, loggar och källverifiering](validation/denoise-equations-2026-12-09/).

Slutförd helkörning i den rena main-worktreen på `26e482f`, samma MATLAB/Windows-miljö:

| Urval | Totalt | Godkända | Misslyckade | Ofullständiga |
|---|---:|---:|---:|---:|
| Hela main `tests/`, inklusive AD-MEX | 204 | 196 | 8 | 0 |
| Nytt separat ekvationspaket | 14 | 14 | 0 | 0 |
| Main `AI_Tests/` | 4 | 4 | 0 | 0 |
| **Unika fall i denna körning** | **222** | **214** | **8** | **0** |

Alla åtta fel har kontrollerats i CSV och är `testP1DenoiseSubspace/ascentCorrectionMustNotLeaveSubspace`; inga nya regressioner reproducerades. Körningen avslutas med kod 1 av `assertSuccess` på dessa kända fel, efter att alla CSV-filer sparats. Inget licensfel -1.2 inträffade. Denna main-svit inkluderar inte QA-branchens övriga opublicerade P1-testpaket; deras tidigare resultat ovan är fortsatt separat historik. Main-worktreen är oförändrad/ren efter körningen.

## Originalhärledning identifierad i Drive, 2026-12-09

Rätt källa är [kalmanRante.pdf – Jörgen Blomvall, Forward Rates Futures](https://drive.google.com/file/d/1KfGo2uJkNViACs463tPT6PFJZbBS1mJ0/view?usp=drivesdk), daterad 2026-08-19, 8 sidor. Sidorna 6–8 har lästs och kontrollerats visuellt. Den tidigare benämningen **tilde-vikter var felaktig**: här står `w^xi` respektive `wbar^xi`, alltså superskriptet ξ och streck för gradientdelen. Den faktiska tilde-symbolen på s.6 avser bland annat matrisen A i (68), inte någon dold teckenkonvention i vikterna.

Vikterna definieras i (62)–(65), exempelvis `w_xi=1/sigma^2`, `wbar_xi=1/(n*sigmabar^2)` och båda mätbrusvikterna 1. Sammanlagda vikter definieras i (84)–(85). Detta stöder testfacitens enhetsstraff för mätbruset. Parametrarnas lämplighet i verkliga data (17) följer inte av dessa definitioner.

**Matematisk inkonsistens i källdokumentet:** från (71)–(72) är Taylorresidualerna `f-a'*y-e` respektive `g-A*y-ebar`. Differentiering av (61)/(76) ger därför negativa observationstermer, `-w_xi*f` och `-wbar_xi*g`, i brusstationariteten. I (81), (92), (94), (96) och (97) står dessa observationstermer med plus. Det motsäger också de negativa korstermerna `-f*e` och `-g'*ebar` i (73)/(75). Bedömningen att detta är ett skriv-/teckenfel bygger på egen härledning, inte ett besked från författaren.

Exakt motexempel: ett delrum, punkter `[-1,0,1]`, `f(x)=1+x`, `g=1`, modell `Q=0,q=1,c=1` centrerad i 0, samtliga brus/Taylorfel 0 och vikter 1. Målfunktionen är 0 och därmed globalt minimal. Korrekt brusgradient är 0; tryckta (96) ger `[0,2,4]` och (97) `[2,2,2]`. Ingen avrundning, iteration eller MATLAB-implementation behövs för denna motsägelse. [Exakt kontroll och källhash](validation/denoise-equations-2026-12-09/source-equation-check.json).

Produktionskoden och de 14 passerade testerna följer den ursprungliga residualmålfunktionen med minustecken. Detta är **inte ett nytt konstaterat kodfel**. Användaren har därefter uttryckligen valt att inte invänta Jörgens bekräftelse. Verifieringen använder de stationaritetsvillkor som följer av målfunktionen, och 19–20 bedöms tekniskt godkända inom dokumenterad testomfattning. Inga assertions eller produktionsfiler har ändrats för att passa de tryckta plustecknen. Ingen ny MATLAB-körning behövs för enbart denna dokument-/notationskontroll.


## Krav 18: projektion till/från delrum, 2026-12-09

Den befintliga testklassen `testP1DenoiseNoiseEquations` har kompletterats med **12 nya parametriserade projektionsfall**, utan ny åtkomstkod till produktionsfunktionerna. Hela klassen ger **26 godkända, 0 misslyckade, 0 ofullständiga** i riktad körning. De tidigare 14 ekvationsfallen passerar oförändrade.

| Testmetod | Oberoende facit / egenskap | Omfattning |
|---|---|---|
| `exactAmbientQuadraticProjectsAndLifts` | En analytisk kvadratik i R3 inskränks till ett affint plan. Projektorn beräknas från planets kända normal, `P=I-n*n'`. Kontroll av `Q=P*H*P`, `q=P*gradient(center)`, centrumvärde, noll brus samt rekonstruerade funktionsvärden/projicerade gradienter i samtliga punkter. | Båda metoderna, xy-plan och lutande plan; centrum har även en normalförskjutning. |
| `noisyModelIsInvariantUnderBasisChanges` | Samma brusiga kubiska observationer ska ge samma Q/q/c/brus i originalrummet vid basrotation 0.37 rad, teckenbyte och permutation. | 4 parametriserade fall, med 3 basbyten per fall; båda metoderna och planen. |
| `normalComponentsDoNotChangeProjectedModel` | Samma projicerade sinusdata, med varierande oberoende normaldelar tillagda till X/G, ska ge oförändrad modell och inga normalkomponenter i Q/q/projicerat gradientbrus. | Båda metoderna och planen. |

Punktmoln, funktioner, brus och seeds återanvänds från befintliga denoise-fall. Ingen parameterstudie dupliceras. Fast modell-/invarianstolerans **2e-9**, fast normaldelstolerans **1e-12**, valda före körning. Största analytiska modellavvikelse **4.160e-15**, basbytesavvikelse **3.997e-15**, normalstörningsavvikelse **2.554e-15** och kvarvarande normaldel **1.241e-16**. De analytiska förutsägelserna kontrollerar koordinatprojektion och återföring tillsammans; inget fristående projektions-API har lagts till.

**Krav 18 är tekniskt godkänt för modellsteget** med fullrangig ortonormal 2D-bas i R3. Spread-reduktion/rangbrist är inte föremål för en ny studie här. Slutriktningens ascent-korrigering testas fortsatt separat under 21 och är fortfarande underkänd; modellgodkännandet döljer inte den avvikelsen.

För helkörningen skapades en isolerad export av senaste `origin/main`, **26e482f**, med samtliga nio lokala P1-testklasser och OOS-fixturen tillagda, samt det redan byggda AD-MEX-testbiblioteket. Inga experimentfiler eller lokala produktionsändringar kopierades. Anpassningsfunktionerna är identiska mellan QA-basen, main-exporten och main. Helkörningen verifierar även övriga lokala P1-testklasser mot aktuell main; de tidigare verkliga marknads-/OOS-körningarna behåller däremot sin ursprungliga kodbas och har inte körts om här. Exakta käll-/testhashar och reproducerbar snapshot-sökväg finns i [källverifieringen](validation/denoise-projection-2026-12-09/source-verification.json). Riktad körning: [CSV](validation/denoise-projection-2026-12-09/targeted.csv), [logg](validation/denoise-projection-2026-12-09/targeted.log).

Ändringar i denna omgång: tre nya testmetoder i den befintliga testklassen samt de två statusdokumenten och körbevis. Ingen produktionskod, Idas tester, CI-lista eller experimentbranch ändrad. Inga nya Markdown-rapporter, commits, pushar, PR:er eller meddelanden.


Slutförd helkörning, MATLAB **R2026b Update 1 / PCWIN64**, main `26e482f` plus hela lokala P1-testpaketet:

| Urval | Totalt | Godkända | Misslyckade | Ofullständiga |
|---|---:|---:|---:|---:|
| Projektions-/ekvationsklass, del av hela tests/ | 26 | 26 | 0 | 0 |
| P1-urval, del av hela tests/ | 69 | 61 | 8 | 0 |
| Hela tests/, inklusive AD-MEX | 261 | 253 | 8 | 0 |
| AI_Tests/ | 4 | 4 | 0 | 0 |
| **Alla unika automatiska testfall** | **265** | **257** | **8** | **0** |

P1-urvalet har extraherats ur samma helkörnings-CSV och dubbelräknas inte. Samtliga åtta fel är exakt `testP1DenoiseSubspace/ascentCorrectionMustNotLeaveSubspace`, samma residualer som tidigare. **Inga nya regressioner reproducerades.** Exitkod 1 kommer från avslutande `assertSuccess` på dessa kända fel efter att CSV har sparats. Det är inte ett licensfel -1.2; MATLAB och AD-MEX startade och körde. Den tidigare fixed-point-varningen i det illa konditionerade ekvationsfallet kvarstår och residualkontrollen passerar.

Bevis: [hela sviten](validation/denoise-projection-2026-12-09/full.csv), [P1-urval](validation/denoise-projection-2026-12-09/p1-subset.csv), [AI-referens](validation/denoise-projection-2026-12-09/ai-reference.csv), [helkörningens logg](validation/denoise-projection-2026-12-09/full.log), [maskinläsbar sammanfattning](validation/denoise-projection-2026-12-09/results-summary.json).

Aktuell P1-bedömning: **21 tekniskt godkända, 12 ej verifierade, 1 underkänt (21)**. Nästa numeriska prioritet är 43: direkta f/g-brusmått med Idas befintliga funktioner/brusfall. 17 kräver motivering av lämpliga vikter utifrån hennes studie. Krav 21 inväntar separat design-/kodhantering, utan försvagade assertions. Inget har committats eller publicerats i denna omgång.


## Krav 43: faktisk f/g-brusreduktion, 2026-12-09

Kravspecifikationen s.12 säger att denoising ska minska effekten av numeriskt brus i både funktionsvärden och gradienter jämfört med de ursprungliga evalueringarna. Den befintliga klassen `testP1DenoiseNoiseEquations` kompletteras med **8 parametriserade fall**. `existingCloud` lämnar nu även ut de brusfria värdena före störningen; de tre ursprungliga utdata och RNG-sekvensen är oförändrade.

- Sex fall återanvänder Idas kvadratiska/kubiska/sinusfunktioner, moln, seeds 11/22/33 och ursprungliga brus inklusive den konstruerade stora centrumgradientstörningen. Båda metoderna, standardvikter 1/1 och avståndsskala 1. Ingen vikt-/seedjakt eller ny parameterstudie.
- Två fall beräknar kvadratikens f/g i faktisk enkelprecision (`single`) och jämför med brusfri dubbelprecisionsutvärdering vid samma ursprungliga punkter. Detta innehåller både avrundning av indata och aritmetik. Kvadratiken isolerar avrundningsbrus från Taylortrunkeringsfel; det är ingen högprecisionsverifiering av marknads-MEX.
- Separat, oviktad RMSE över **31 funktionsvärden** respektive **62 gradientkomponenter**. Fyra kvoter: korrigerat f, korrigerat g, anpassad modell f, anpassad modell g; alla relativt ursprunglig RMSE. Funktions-/gradientfelen slås aldrig ihop till ett poängtal. Inget punktvis förbättringslöfte görs.
- Före körning sattes det strikta testvillkoret att samtliga fyra kvoter ska vara <1. Det starkare modellprediktionsvillkoret behålls även när det fallerar; inget hoppas över och ingen tolerans eller assertion har ändrats för att få grönt.

| Fall | Korrigerat f / rått f | Korrigerat g / rått g | Modell f / rått f | Modell g / rått g |
|---|---:|---:|---:|---:|
| Kvadratik, injicerat brus | 0.650857 | 0.591995 | **1.011302** | 0.307732 |
| Kubik, injicerat brus | 0.616083 | 0.578789 | 0.640748 | 0.292421 |
| Sinus, injicerat brus | 0.655563 | 0.569402 | **1.098830** | 0.305246 |
| Kvadratik, enkelprecisionsaritmetik | 0.772325 | 0.739687 | 0.369915 | 0.548302 |

Tabellen visar direktmetoden; fixed-point ger samma slutsatser och kvoter till visad avrundning, utom enkelprecisionsfallet där skillnaden är några 1e-6 i kvoten. Exakta råa RMSE, korrigerade RMSE och båda metodernas kvoter finns i [noise-metrics.csv](validation/denoise-noise-reduction-2026-12-09/noise-metrics.csv).

**Riktat resultat: 30 godkända, 4 misslyckade, 0 ofullständiga av 34.** Alla tidigare 26 fall passerar. Av de 8 nya fallen passerar kubik och enkelprecisionskvadratik med båda metoderna. Kvadratik/sinus med injicerat brus fallerar endast på modellens funktionsvärden, med cirka **1.13%** respektive **9.88%** större RMSE än råa f. Interna bruskorrigerade observationer `F-e_f` och `G-e_g` förbättras i samtliga åtta fall, ungefär 34–38%/41–43% i injicerade fallen och 23%/26% i enkelprecisionsfallet.

**Tolkning och integration:** bruskorrigerade observationer är inte samma sak som prediktionerna `.5*dx'*Q*dx+q'*dx+c` och `Q*dx+q`. Bruskorrektionens RMSE förbättras här, men modellen gör samtidigt en kompromiss mellan funktions- och gradientdata med givna vikter. En enskild brusrealiserings sämre modell-f-RMSE bevisar inte att ekvationslösaren är felaktig eller att den statistiska medelprestandan är sämre. De oberoende LS-/ekvationskontrollerna för samma indata passerar fortsatt. Idas konstruerade centrumgradientstörning och valda vikter begränsar generalisering av resultaten.

Vidare returnerar main-versionens `denoise.m` bara `d_prime`: Q/q används till riktningen, medan c/e varken returneras eller ersätter optimerarens f/g. `kalmanOptimizeMain.m` anropar därefter linjesökningen med ursprungliga f/g och uppdaterar dessa från nya evalueringar. Senare kontroll mot protokollet 24/11 klargör att denoisade värden uttryckligen inte ska användas i linjesökningen. Den tidigare invändningen om att f/g måste returneras eller ersättas var därför ett felaktigt tillagt acceptansvillkor och ska inte blockera 43; se viktanalysen nedan. **Krav 43 kvarstår som ej fullt verifierat med ett tydligt positivt delbevis och fyra röda, starkare modellkontroller.** Ingen ny produktionsbugg påstås på detta underlag och ingen produktionsrättning har gjorts.

Issue #94 har lästs igen: den enda aktuella kommentaren var användarens redan publicerade delrumsreproduktion, inga nya parameterstudieresultat identifierades i kommentarerna. Inget meddelande har skickats av oss. Nästa steg är att använda Idas befintliga w-studie för att bedöma f/g-balansen och dokumentera vilket f/g-mått produktionsflödet avser. Vikter har inte justerats i denna verifiering.

Bevis: [riktad CSV](validation/denoise-noise-reduction-2026-12-09/targeted.csv), [riktad logg](validation/denoise-noise-reduction-2026-12-09/targeted.log), [källhashar/metrikdefinition](validation/denoise-noise-reduction-2026-12-09/source-verification.json). Helkörningen använder en ny isolerad export av samma senaste main `26e482f` plus samtliga lokala P1-testklasser och OOS-fixturen, utan experimentkod. Tidigare snapshot och dess bevis har lämnats oförändrade.


Slutförd helkörning på main **26e482f** + samtliga lokala P1-testtillägg, MATLAB **R2026b Update 1 / PCWIN64**:

| Urval | Totalt | Godkända | Misslyckade | Ofullständiga |
|---|---:|---:|---:|---:|
| Projektions-/ekvations-/brusklass, ingår i hela tests/ | 34 | 30 | 4 | 0 |
| P1-urval, ingår i hela tests/ | 77 | 65 | 12 | 0 |
| Hela tests/, inklusive AD-MEX | 269 | 257 | 12 | 0 |
| AI_Tests/ | 4 | 4 | 0 | 0 |
| **Alla unika automatiska testfall** | **273** | **261** | **12** | **0** |

CSV-verifierat: **8 kända krav-21-fel + 4 nya starkare modell-f-kontroller**, inga andra misslyckanden. Ingen ny regression i tidigare testfall har reproducerats. De fyra modellkontrollerna är empiriska motexempel mot det starkare testvillkoret, inte fyra bevisade nya produktionsbuggar. Korrektions-RMSE förbättras för f/g i alla åtta nya fall. Avslutande `assertSuccess` ger förväntat exitkod 1 efter sparade resultat; inget licensfel -1.2 och inga ofullständiga testfall.

[Hela sviten](validation/denoise-noise-reduction-2026-12-09/full.csv), [P1-urval](validation/denoise-noise-reduction-2026-12-09/p1-subset.csv), [AI-referens](validation/denoise-noise-reduction-2026-12-09/ai-reference.csv), [helkörningens logg](validation/denoise-noise-reduction-2026-12-09/full.log), [resultatsammanfattning](validation/denoise-noise-reduction-2026-12-09/results-summary.json).

Ändrade filer i denna omgång: `tests/testP1DenoiseNoiseEquations.m`, `docs/TEST_STATUS.md`, `docs/TATA85_REQUIREMENTS_TEST_MATRIX.md`, samt körbevis. Inga nya Markdown-filer, inga produktions-/workflowändringar, inga ändrade vikter/assertionstoleranser, inga commits/pushar/PR:er eller skickade kommentarer. P1-status kvarstår **21 tekniskt godkända, 12 ej fullt verifierade, 1 underkänt (21)**.


## Krav 17 kopplat till 43: viktbalans och Idas befintliga arbete

**Ingen färdig, identifierbar viktparsanalys har hittats.** Issue [#94](https://github.com/ingemarhelander/kalmanrates/issues/94) beskriver vad som ska undersökas, men den enda kommentaren är användarens delrumstest. Alla **42 faktiska remote-brancher** efter fetch har inventerats utan checkout; auditfilen har dessutom den symboliska origin-aliasen, totalt 43 referenser. Inga spårade resultattabeller med testade viktpar identifierades. All-history-sökning efter kandidatfilnamn hittade även Idas äldre `scripts/tests/benchmark_denoise_noise_sweep.m`, tillagd i `9a695ac` 2026-11-09 och borttagen i `29ee19c` 2026-11-11: den varierar brusnivå/antal punkter och mäter riktning, inte viktpar. Den har inte återkörts eller återinförts.

Drive-mapparna Resultat/old, 6/12, 7/12 och 9/12 har inventerats. De äldre Denoise_plot1/2-bilderna visar riktningsdemo; loggarna i 6/12 och 7/12 jämför `searchDirection = default/SD`, utan viktpar. Idas sweep-verktyg (`de6dfb7`, 2026-11-25) finns och kan variera config, men verktygets existens är inte bevis på en genomförd viktstudie. Användaren känner inte till var resultaten ligger. Detta säger inget om lokala, ignorerade, ej pushade eller ej åtkomliga resultat hos Ida. [Spårbar söksammanfattning](validation/denoise-weight-balance-2026-12-09/source-search-summary.json), [branchinventering](validation/denoise-weight-balance-2026-12-09/remote-branch-audit.json).

**Förtydligad avsikt för 43:** i [protokollet 24/11](https://docs.google.com/document/d/1w96SAEa0OA29Vqe2wq-8Wg_D5C3owfpU/edit) besvaras uttryckligen att denoisade värden inte ska användas i linjesökningen; relativa vikter och avståndsvikter diskuteras. [Protokollet 3/12](https://docs.google.com/document/d/1zwokorjXwpOMoiXN1octPPdc5GvHfgWc/edit) beskriver q vid aktuell Taylorpunkt som gradientunderlag. Filen [7/12 m Jörgen](https://docs.google.com/document/d/1n84jIBPnD0WBGmYFv_2wgOCIR1EnQ7rj/edit) föreslår jämförelse mellan kvadratik och linjesökning i samma punkter och listar separat filtrering av f/g bland P3-uppgifter. Filnamn och mötesdatum i den sistnämnda filens rubrik skiljer sig; ingen datumtolkning behövs för sakuppgiften. **Avsaknad av returnerade filtrerade f/g är alltså inte i sig ett P1-fel.** Tidigare integrationsinvändning har korrigerats. De fyra röda modellkontrollerna är starkare än ett generellt påstående om minskad bruseffekt och innebär inte att varje brusrealisering måste förbättras för att en statistisk metod ska fungera.

### Vad standardvikterna faktiskt gör

Balansanalysen återanvänder de fyra redan verifierade fallen vid **oförändrat w_xi=wbar_xi=1**, avståndsskala 1 och direkt metod. Ingen ny vikt-/parameterstudie har utförts. För en observation med Taylorvikt a och enhetsvikt på mätbrus minimeras `a*(z-model-e)^2 + e^2` analytiskt i e. Då blir `e=a/(1+a)*(z-model)` och den reducerade modellkostnadens koefficient **a/(1+a)**. Här är `a=w_xi*distanceWeight`, med motsvarande uttryck för gradientdelen.

- Lika w betyder lika koefficient per skalär residual, inte lika total påverkan från f och g. Det finns två gradientkomponenter per f-värde i dessa fall, och g-bruset är större, inklusive en stor konstruerad centrumstörning.
- Att höja båda vikterna samtidigt innebär inte att f/g-balansen kalibreras. Den effektiva koefficienten mättas mot 1; vid centrum ger a=1 koefficient 0.5. Avståndsvikten påverkar även hur mättnaden varierar mellan punkter.
- w_xi/wbar_xi är Taylorresidualvikter i målfunktionen. De ska inte utan vidare ersättas av inversen av observerad mätbrusvarians när mätbrusstraffen samtidigt är fixerade till 1.
- Gradientdelens kvarvarande viktade residualkostnad är **99.65–99.73%** av totalen för de tre injicerade fallen. Det är en kostnadsandel, inte en procentsats av parameterinflytande eller ett bevis på optimala vikter.

En separat linjär LS-dekomposition ger dessutom ett direkt mått på hur f-brus och g-brus påverkar modellens f-prediktioner vid samma vikter. En brusfri modell anpassas med exakt samma design, och modelländringen från respektive brusblock beräknas var för sig. Summan verifieras mot den gemensamma lösningen. RMSE-bidragen nedan kan motverka varandra och ska inte adderas som procentandelar.

| Befintligt fall | f-modellens RMSE-bidrag från f-brus | RMSE-bidrag från g-brus | Kvot g-brus/f-brus | Modell-f-RMSE / rå f-RMSE |
|---|---:|---:|---:|---:|
| Kvadratik | 0.002359 | 0.007975 | 3.38 | 1.011302 |
| Kubik | 0.001052 | 0.006187 | 5.88 | 0.640748 |
| Sinus | 0.001752 | 0.011002 | 6.28 | 1.098830 |

I sinusfallet ger bara centrumgradientens konstruerade störning ett f-RMSE-bidrag 0.011127, jämfört med 0.011002 för hela gradientbrusblocket; övriga störningar motverkar alltså en del av det. Modellbias utan brus är cirka 0 för kvadratiken, 0.000474 för kubiken och 0.000051 för sinus. Detta ger en konkret förklaring till de observerade trade-off-fallen: gradientbrus kan fortplanta sig till f-modellen genom den gemensamma anpassningen. Det bevisar inte hur mycket någon annan viktinställning skulle förbättra resultatet.

Den analytiskt reducerade, rektangulära LS-lösningen överensstämmer med produktionsmodellens koefficienter till högst **1.675e-15 relativ skillnad** i de fyra fallen. Den viktade gemensamma kostnaden sjunker för de kända exakt representerbara kvadratikerna, även i det injicerade fall där f-RMSE blir 1.13% högre. Detta stöder bedömningen att avvägningen är förenlig med den valda målfunktionen, snarare än ett identifierat fel i lösaren.

**Bedömning:** 1/1 är en fungerande referens men ännu inte dokumenterat lämpliga vikter för krav 17. Ingen särskild ny vikt rekommenderas utifrån dessa fyra realiseringar. När Idas befintliga resultat blir tillgängliga bör viktpar kopplas till samma kod/config, avståndsskala, dimension/bas, seed/observationer och q-/Newtonval. Utvärdera separat f-/g-RMSE, modellens punktvisa överensstämmelse med linjesökningen och faktisk förbättring längs riktningen från samma startpunkt. En ensam slutlig likelihood eller riktningsvinkel kan inte visa hela f/g-avvägningen. Krav 17 och full bedömning av 43 kvarstår som ej fullt verifierade; den tidigare invändningen om f/g-utdata används inte längre som skäl.

Körbevis: [analysfunktion](validation/denoise-weight-balance-2026-12-09/analyzeExistingWeightBalance.m), [balans-/inflytandemått](validation/denoise-weight-balance-2026-12-09/default-weight-balance.csv), [MATLAB-logg](validation/denoise-weight-balance-2026-12-09/balance-influence-analysis.log), [analysverifiering](validation/denoise-weight-balance-2026-12-09/analysis-verification.json). MATLAB-analysen avslutades med **exitkod 0**. Produktionsfiler och samtliga testklasser/assertions är oförändrade och kontrollerade mot tidigare hashmanifest. Ingen ny helsvit behövdes för denna dokument-/diagnosomgång; senast körda svit är fortsatt **261 godkända, 12 misslyckade, 0 ofullständiga av 273**. Inga nya Markdown-filer, inga commits/pushar eller skickade kommentarer.


## Krav 48: versionslåst AI-denoise på identiska observationer

Den AI-märkta Huber-implementationen identifierades på Alvas branch `origin/84-ai-funktionsimplementering`, commit **27524f365c84f8e0243a7b10f436d5b208b054b0** (2026-11-29). Den finns inte på main. Endast `AI_Implementations/denoise_robust.m` kopieras byte-för-byte till testfixturen `tests/fixtures/ai/denoise_robust.m`; inga andra experimentändringar eller produktionsfunktioner tas in. Commitmeddelandet anger AI-denoise med Huber-regression. Källhash/proveniens finns i [ai-reference-source.json](validation/ai-denoise-2026-12-09/ai-reference-source.json).

**Rättvis huvudjämförelse:** AI returnerar anpassad q-riktning, medan main efter #121 normalt returnerar en regulariserad Newtonriktning. Huvudtesten använder därför main med `denoise_use_newton_direction=false`. Båda använder samma X/F/G, historik, aktuella punkt och dataordning, full 2D-bas, standardparametrar och obegränsade variabler. Ascent-korrigering sätts till -1 för båda för att isolera modellsteget. AI accepterar samma argumentsignatur men använder inte produktionens `fixed_or_exact` eller w_xi/wbar_xi i sin anpassning; det är ingen identisk objektivfunktion. Huber använder egen robust radskalning och iterativ residualviktning, så skillnader kan inte tillskrivas enbart Huber-förlusten.

Ny klass `testP1AiDenoiseComparison` ger **17/17 godkända**:

- 16 parametriseringar: båda produktionslösarna mot samma AI, för Idas tre funktioner/seeds samt Alvas rena kvadratik och fyra outlier-mönster (en gemensam, tre f-only, tre g-only, fem gemensamma). Detta är åtta olika datamängder, inte sexton oberoende brusförsök.
- Modell-f-RMSE, modell-g-RMSE, q-riktningens vinkel mot sann gradient och sann funktionsförändring för ett gemensamt enhetssteg registreras separat för båda implementationerna. Ingen universell vinnare förutsätts i assertions.
- Rena kvadratiken kontrolleras mot analytiskt Q/q/c-facit för båda metoderna. Publika q-riktningar kontrolleras mot respektive extraherade modell, och den temporära AI-diagnostikkopians riktning jämförs med den orörda referensfilen. Endast extra utdata exponeras i den temporära kopian; inga beräkningssteg ändras.
- Ett separat rent fall kontrollerar mains standard-Newtonriktning mot `H\g` och AI:s q-riktning mot g. Riktningarnas skillnad **0.380564** är avsiktlig algoritmskillnad, inte en regression. Sann förbättring vid ett enhetssteg: main Newton **1.503522**, AI q **1.456068**.

| Idas befintliga fall | Main q: f-RMSE | AI q: f-RMSE | Main q: g-RMSE | AI q: g-RMSE | Vinkel main / AI |
|---|---:|---:|---:|---:|---:|
| Kvadratik | 0.007943 | 0.004682 | 0.040885 | 0.026880 | 1.502° / 0.581° |
| Kubik | 0.006191 | 0.004335 | 0.040582 | 0.028929 | 2.046° / 1.340° |
| Sinus | 0.011505 | 0.004359 | 0.044733 | 0.019804 | 2.011° / 0.509° |

Tabellen visar direkt metod; fixed-point ger samma slutsatser. AI har lägre f/g-modellfel och vinkel i samtliga **7 brus-/outlier-fall**, medan sann enhetsstegsvinst är större för AI i **4 av 7**. I gradient-only-outlierfallet ger main större enhetsstegsvinst trots sämre vinkel. De kraftiga 1e4-outlierfallen återanvänds från Alvas tester och ska inte beskrivas som realistiskt avrundningsbrus i marknads-MEX. Enhetssteget är ett diagnostiskt, gemensamt steg, inte respektive linjesöknings optimum eller ett konvergens-/prestandabevis. [Samtliga mätvärden](validation/ai-denoise-2026-12-09/comparison-metrics.csv).

Alvas två äldre `testDenoiseRobust` har också körts oförändrade: **2/2 godkända** på main-exporten. Första försöket hade en felaktig testsökväg och gav UndefinedFunction för referensen, vilket inte var ett kod- eller licensfel; den initiala CSV:n/loggen är bevarad. Referensfixturens sökväg lades till i körmiljön och båda testerna passerade. Dessa äldre tester jämför olika standardriktningar (main Newton/AI q), så de är kompletterande historik; huvudjämförelsen ovan använder matchat q-läge. [Ny körning](validation/ai-denoise-2026-12-09/historical-ai-tests.csv), [logg](validation/ai-denoise-2026-12-09/historical-ai-tests.log).

Tillsammans med den tidigare CG/AI-SVD-jämförelsen finns nu konkret kod-/resultatjämförelse för de två identifierade AI-optimeringsdelsystemen. Det är inte en AI-omskrivning eller verifiering av hela Kalman-/MEX-systemet. Båda referensfunktionerna finns på AI-branchen; jämförelsen omfattar dess identifierade optimeringsdelsystem, utan krav på att AI ska vara bättre. Begränsningar: full 2D-bas i denoise-jämförelsen; inga nya projektions-/gräns-/spread-studier, ingen parameterstudie, och inga påståenden om att AI löser krav 21:s ascent-avvikelse.

Ändrat lokalt i denna omgång: ny jämförelseklass, den versionslåsta AI-testfixturen, tillägg av klassen i `checkP1Acceptance.m`, dessa två statusdokument och körbevis. Ingen produktionskod, tidigare assertions eller CI-workflow ändrad. Inga nya Markdown-rapporter, commits/pushar, merges, PR:er eller skickade kommentarer. [Käll-/jämförelsemanifest](validation/ai-denoise-2026-12-09/comparison-source-verification.json), [riktad CSV](validation/ai-denoise-2026-12-09/targeted.csv).


Slutförd helkörning, main **26e482f** + lokalt P1-paket + versionslåst AI-fixtur, MATLAB **R2026b Update 1 / PCWIN64**:

| Urval | Totalt | Godkända | Misslyckade | Ofullständiga |
|---|---:|---:|---:|---:|
| Ny AI-denoise-jämförelse, del av tests/ | 17 | 17 | 0 | 0 |
| P1-urval, del av tests/ | 94 | 82 | 12 | 0 |
| Hela tests/, inklusive AD-MEX | 286 | 274 | 12 | 0 |
| AI-referenssvit | 6 | 6 | 0 | 0 |
| **Alla unika testfall i körningen** | **292** | **280** | **12** | **0** |

AI-referenssvitens sex fall består av mains fyra CG-referenstester och Alvas två oförändrade historiska Huber-tester, tillagda enbart i den isolerade körkopian. De två senare finns som arkiverat testunderlag i validation, inte som en extra publicerad AI-testfil. CSV kontrollerar att samtliga tolv fel är samma åtta krav-21-fel och fyra tidigare modell-f-kontroller under 43. **Inga nya regressioner reproducerades.** Exitkod 1 kommer från avslutande assertSuccess på dessa tolv efter sparade CSV:er; inget licensfel -1.2.

**Krav 48 är tekniskt godkänt för jämförelsen av de två identifierade AI-optimeringsdelsystemen CG och denoise.** Resultat för båda implementationerna, samma indata, analytiska kontrollfall och redovisade algoritmskillnader finns nu. Godkännandet innebär inte att AI alltid är bättre, att algoritmerna löser samma objektivfunktion eller att hela Kalman/MEX har en AI-referens. Testpaketet som helhet är fortfarande rött av de dokumenterade andra kraven/diagnostiska villkoren.

Aktuell P1-bedömning: **22 tekniskt godkända, 11 ej verifierade, 1 underkänt (21)**. Nästa oblockerade verifiering är 46: samla tester och tydliga definitioner av klart för delsystemen i dessa befintliga dokument. 17/43 har fortsatt vikt-/balansunderlag att komplettera; inga nya viktvärden har valts här.

Reproduktion av AI-jämförelsen kräver main efter #121 eftersom q-läget måste kunna väljas. QA-branchens äldre HEAD är inte en giltig jämförelsebas för denna nya klass; körningen gjordes i den verifierade main-exporten, vars sökväg finns i manifestet. Körmiljön lägger dessutom `tests/fixtures/ai` på sökvägen när de två historiska testerna körs. Den vanliga produktionens setupPaths lägger inte till fixturen och ingen produktionsfunktion ersätts.

Bevis: [hela tests/](validation/ai-denoise-2026-12-09/full.csv), [P1-urval](validation/ai-denoise-2026-12-09/p1-subset.csv), [AI-referenser](validation/ai-denoise-2026-12-09/ai-reference.csv), [helkörningens logg](validation/ai-denoise-2026-12-09/full.log), [sammanfattning](validation/ai-denoise-2026-12-09/results-summary.json). Alla ändringar är lokala och ingen commit/push/PR/merge har gjorts.


## Krav 53 återupptaget: kan det godkännas på main?

Aktuell prioritering enligt användaren är **17,21,43,53**. Krav 46 lämnas tills vidare. Efter fetch är main **26e482f**. Krav 53 v1.1 avser att implementera förfiltrering med Kalman; bättre likelihood efter filtrering är inte ett uttryckligt krav.

Befintligt arbete finns på brancher och ska återanvändas: `68-pre-filtration-with-kalman` vid **cfa30f8** har LOO-innovationer, flaggning/borttagning av priser och tester `testPrefilter`/`testInnovationsLOO`. Den senare `pre-filtration-again` vid **a0af2a6** har `model/kalmanPrefilterPca.m`, två filterpass med rekonstruerade observationer, ombyggd PCA samt filtrerad modell och modellval i bygg-/optimeringsskripten. Den senare funktionens integrerade väg finns inte på main. Dess ursprungliga tillägg ligger i `57c3fe7` och `10a77e7`; inga sådana produktionsändringar har gjorts av oss.

Äldre quote-cleaning-tester kan inte räknas som godkännande av den senare PCA-rekonstruktionen. Issue #68 är fortfarande öppet och saknar kommentarer, men ärendestatusen är inte i sig avgörande acceptansbevis. I denna kontroll har inget versionsmatchat MATLAB-körbevis för den senare implementeringen verifierats, och ingen ny körning har gjorts.

**Bedömning: 53 är fortsatt ej verifierat för aktuell main.** Det betyder inte att branchkoden har konstaterats felaktig. Nästa konkreta verifiering är vald befintlig implementation isolerat, med korrekt rekonstruerade data och dimensioner/datum, ombyggd modell samt faktisk laddning/användning i optimeraren på aktuell kodbas. Därefter kan man skilja tekniskt godkänd branchfunktion från levererad funktion på main. Inga extra krav på förbättrad likelihood läggs till och ingen parallell förfiltrering implementeras.

[Branchversioner, main-relation och granskade filer](validation/requirement53-review-2026-12-09/review-summary.json). Endast dessa två statusdokument och versionsunderlaget uppdaterade i denna omgång. Ingen produktionskod, tester eller befintliga lokala ändringar har ersatts; inga commits, pushar, PR:er eller merges.


## Branchreview: pre-filtration-again a0af2a6

Den fördjupade granskningen har körts på exporterade, oförändrade kopior av branchens `kalmanOptimizeMain.m` och `kalmanPrefilterPca.m`; källhashar är kontrollerade. Inga brancher har checkats ut, ändrats eller mergats.

**Bra grund:** den senare branchen har tydligt tvåpassflöde, rekonstruerar observationer från filtrerade tillstånd, räknar om kurvor/PCA, sparar en separat `_prefiltered` modell och väljer denna när flaggan är på. `onCleanup` återställer z och EfInt. Isolerade kontroller bekräftar återställning både vid lyckad körning och om andra passet kastar ett fel. Modellval med flagga på och init-körning med flagga av passerar.

**Reproducerade integrationsfel:**

- [kalmanOptimizeMain.m, rad 39–50](https://github.com/ingemarhelander/kalmanrates/blob/a0af2a6ecdcfa005ddf8115a055f6e4e63fc4d77/scripts/kalmanOptimizeMain.m#L39-L50): `preFiltration` tilldelas bara om confignyckeln finns men används alltid. En befintlig config utan nyckeln ger `Unrecognized function or variable preFiltration`, på rad 50, innan optimeringen kan börja. Byggskriptet har redan en false-default; optimeraren behöver motsvarande beteende och validering.
- [setup_problem, rad 469–527](https://github.com/ingemarhelander/kalmanrates/blob/a0af2a6ecdcfa005ddf8115a055f6e4e63fc4d77/scripts/kalmanOptimizeMain.m#L469-L527): startpunktsswitchen har init/saved men saknar data/resume. Med `pre_filtration=0` och `start_point=resume` återanvänds inte sparad körning. Det linjära testproblemet går först 0.4→1.4; fortsättning ska ge 2.4 och längre historik, men branchen ger 1.4 igen och samma tvåpunktsbana. QA-baslinjen (`7290f82`, samma resume-kontrakt som senaste main) passerar kontrollen. Den fulla main-sviten på 26e482f verifierade redan resume tidigare. `data`-fallets bortfall är konstaterat vid kodläsning men har inte reproducerats separat i denna omgång. Rekommendationen är att behålla aktuellt startpunkts-/resume-flöde och lägga till modellvalet utan att ersätta det.

**Brusfaktor att precisera:** [kalmanPrefilterPca.m, rad 22–23](https://github.com/ingemarhelander/kalmanrates/blob/a0af2a6ecdcfa005ddf8115a055f6e4e63fc4d77/model/kalmanPrefilterPca.m#L22-L23) dividerar variansen med 100 och tar sedan kvadratroten: tillagd standardavvikelse blir sigma/10. Byggskriptets kommentar på rad 35 säger sigma/100. Det kontrollerade fallet har originalsigma 0.2 och tillagd sigma 0.02. Om sigma/100 avses ska variansen delas med 10000; annars ska kommentar/avsikt rättas. Den exakta faktorn är inte angiven i krav 53 och bedöms därför inte som en separat formell kravöverträdelse här.

Testresultat, MATLAB R2026b Update 1/Windows: **7 fall, 5 godkända, 2 misslyckade**. Ett av de två misslyckade fallen är även ofullständigt därför att config-kraschen avbryter testet; det är samma fel och ska inte dubbelräknas. Avslutande assertSuccess ger exitkod 1, inget licensfel. Testerna använder befintlig syntetisk OptimizerSandbox för optimeringsintegrationen, och en kontrollerad handle-modell/prisfunktion för hjälpfunktionens livscykel och rekonstruktion. De ersätter inte en verklig Kalman-/marknads-/PCA-körning, datum-/holdout-invarians eller en full regressionskörning av branchen.

Första kontrollförsöket jämförde felaktigt återstartens xInit med föregående slutpunkt. xInit ska bevara originalstarten; den felaktiga förväntningen är korrigerad till slutpunkt och förlängd historik, i linje med befintliga resumetester. Både ursprunglig CSV/logg och bekräftad körning är bevarade. De faktiska fortsättningsassertionerna är inte försvagade.

**Inför merge:** åtgärda de två reproducerade integrationsfelen, gör brusfaktorns avsikt konsekvent och komplettera versionsmatchade tester för verklig filtrering→PCA→sparad modell→optimering samt datum/holdout och reproducerbar seed. Bättre likelihood är fortfarande inget extra acceptansvillkor. Produktionskoden har inte rättats i denna review. Krav 53 kvarstår ej verifierat på main; befintliga branchtester visar att integrationen inte är redo att tas in utan rättning.

Bevis: [testfall](validation/requirement53-review-2026-12-09/testPrefilterBranchReview.m), [bekräftad CSV](validation/requirement53-review-2026-12-09/branch-tests.csv), [logg](validation/requirement53-review-2026-12-09/branch-tests-confirmed.log), [körsammanfattning](validation/requirement53-review-2026-12-09/branch-execution-summary.json), [källhashar](validation/requirement53-review-2026-12-09/branch-source-hashes.json). Endast reviewunderlag och de två statusdokumenten ändrade; inga produktions-/workflowändringar, commits, pushar, PR:er, merges eller skickade kommentarer. Senaste hela main+QA-svitens 292 fall har inte körts om för denna isolerade branchreview.


### Kan en uppdatering med main lösa branchproblemen?

Skrivskyddad `git merge-tree --trivial-merge` har beräknats med gemensam bas **7bd4f778f259**, branch **a0af2a6** och main **26e482f**. Ingen faktisk merge, checkout, indexändring eller commit har gjorts. Förhandsgranskningen visar konflikter i `kalmanOptimizeMain.m` vid anropet till setup_problem och vid startpunktsswitchen. Mains uppdaterade data/resume-hantering finns att återanvända, men behöver förenas med branchens filtrerade modellval; resultatet är inte automatiskt rätt vid en merge. Branchens borttagning av data/resume jämfört med den gemensamma basen är inte enbart att nya main-ändringar saknas.

Den saknade false-defaulten för pre_filtration är branchspecifik och får ingen automatisk rättning från main, som saknar detta nya tillval. Brusformeln i kalmanPrefilterPca är också branchspecifik och påverkas inte av mains senare optimeringsrättningar. Felen som reproducerats gäller integrationsflödet, inte ett konstaterat fel i själva Kalmanmatematiken. Rekommenderad ordning är att förena branch och main med avsiktlig konfliktlösning, rätta flaggans default, precisera brusfaktorn och därefter köra kontrollerna igen. [Skrivskyddad mergeförhandsgranskning](validation/requirement53-review-2026-12-09/merge-preview-readonly.txt). Någon körning på ett färdigmergat resultat finns ännu inte.


## Krav 2: granskning av UI i PR #119

Granskad [PR #119](https://github.com/ingemarhelander/kalmanrates/pull/119), head `3307c1ce53a7beaf41f3208928dce633033cce5f`, separat exporterad snapshot. PR är fortfarande öppen och inte mergad vid slutkontrollen. Dess testade bas är `7290f82`, inte en integration med senare main `26e482f`. Krav 2 avser ett intuitivt och lättanvänt gränssnitt; inga nya specifika UI-funktioner har lagts till som påhittade acceptanskrav.

Appen öppnar med giltig init-config och har flikar för optimering, datum/startpunkt samt resultat. Samtliga tre flikar har inspekterats i faktisk MATLAB-app. Kort syntetisk körning med två starter visar objektivvärde, iterationer, tid, bästa start och stopporsaker. Omläsning av config, återaktiverad körknapp efter körning/fel samt äldre resultat utan nya metadata fungerar i testerna.

**Två reproducerade UI-problem att rätta före godkännande:**

1. `scripts/kalmanOptimizeApp.m:93–94`: giltig config `start_point resume` gör att appen inte öppnar. Dropdownens Items innehåller endast init/saved/data, men Value hämtas direkt från config. MATLAB ger `MATLAB:ui:DropDown:unknownInput`. Stöd resume med relevant information/filval, eller hantera läget uttryckligen utan att krascha eller tyst byta startstrategi.
2. Samma fil, hjälptext på rad 86 och datumöverlagringar på rad 191–194: instruktionen säger att tomma fält använder configens standard, men callbacken skriver över även befintliga configdatum med tomma strängar. `experimentPeriods` får då inga IS/OOS-datum: äldre modellväg används och OOS-perioden försvinner. Reproducerat genom att fånga oförändrade UI-callbackens faktiska payload och tolka den med produktionsfunktionen, utan full marknadsoptimering. Antingen måste tomma fält bevara configvärden, eller hjälptext och avsedd tömningsfunktion förtydligas så att periodvalet inte blir missvisande.

**Testresultat:** PR:ens hela `tests/` **191/191 godkända**, `AI_Tests/` **4/4 godkända**. Separata UI-kontroller **5 godkända, 2 misslyckade av 7**; resume-felet är dessutom markerat ofullständigt eftersom appkonstruktorn kastar fel (överlappande flagga, inte ett åttonde test). Ingen ny regression hittad i befintliga PR-tester, och inget licensfel -1.2. Detta gröna urval omfattar inte senare mains publicerade röda krav-21-test eller övriga lokala P1-tillägg; det ersätter inte tidigare 292-fallsresultat på main med QA-paket.

Bevis finns i `docs/validation/pr119-ui-2026-12-09/`: `testPr119UiReview.m`, `ui-tests.csv`, `ui-tests-final.log`, `pr-full.csv`, `pr-ai.csv`, `pr-full.log`, källversion i `pr-source.json`, sammanställning i `review-summary.json` samt `successful-run-ui.png` (syntetiskt testresultat). Tidiga körningar hade fel i testharnessen för MATLAB-egenskapstilldelning, Enable-typ och osynlig dialogförälder; de rättades innan slutsatserna drogs och loggarna är bevarade. Inga assertions för de två produktproblemen har försvagats.

**Bedömning:** UI är en tydlig grund för krav 2, men kravet kvarstår **Ej verifierat** tills ovanstående flöden är rättade och ett kort användarprov från start till resultattolkning är klart. Lägg gärna till en enkel README-startinstruktion (`setupPaths; kalmanOptimizeApp`) och mer förklarande parametertexter; dessa är förbättringsförslag, inte separata reproducerade kodfel. Denna omgång ändrar endast de två befintliga statusdokumenten och lokalt valideringsunderlag. Ingen produktionskod eller Idas tester ändrade, inga commits/pushar/merge eller externa kommentarer. P1-status fortsatt **22 tekniskt godkända, 11 ej verifierade, 1 underkänt (21)**.


## Granskning av PR #123: linjesökning med derivatans tecken

[PR #123](https://github.com/ingemarhelander/kalmanrates/pull/123), head `fcebdef40383d3dd9dc1755f5d163a57bff8dbe5`, är granskad i isolerad snapshot. PR är fortfarande öppen och inte mergad vid slutkontrollen. Fem filer ändras: ny linjesökning/testklass samt metodval, configförklaring och CI-lista. Standard är fortsatt polynomial; befintlig backtracking och denoise-kod ändras inte. Metodvalet fungerar i SD, CG och denoising med båda ekvationslösarna i syntetiska integrationstester. Detta kompletterar underlaget för körningarna i 12/34/52 men ger inget nytt generellt P1-godkännande; polynomialkraven 22/24 har inte ersatts av den nya jämförelsemetoden.

**Ett reproducerat fel att rätta:** `scripts/line_search/line_search_derivative.m:25–28` accepterar ett steg enbart om `gNew'*d >= 0`. Om `fNew` är NaN men gradienten är ändlig och positiv tas steget ändå. Reproduktion med syntetisk ogiltig domän: start x=f=0.4, g=d=1; f(x)=x för x<=0.95, annars NaN, och gradienten returneras separat som 1. Nya metoden returnerar alpha=1, x=1.4, f=NaN. Befintlig backtracking halverar och returnerar alpha=0.5, x=f=0.9. Genom verkliga optimeraren med samma fixture sparas NaN i iterathistoriken och bästa punkten stannar vid 0.4 i stället för att nå 0.9. Den sparade bästa objektivpunkten är alltså skyddad i detta fall, men det ogiltiga steget förs vidare. Detta är ett verifierat robusthetsfel i det nya metodvalet med en syntetisk returvärdeskombination, inte ett påvisat fel i verkliga marknadsdata/MEX.

Föreslagen begränsad rättning: godta endast verkliga, ändliga f/g och ändlig riktningsderivata tillsammans med rätt tecken; komplettera NaN-testet med ogiltigt f men giltigt g. PR:ens befintliga NaN-test sätter både f och g till NaN och upptäcker därför inte felet. Att lägga till ett generellt krav på förbättrat f är inte nödvändigt för denna rättning och skulle ändra den uttryckligen avsedda derivatmetoden. När halveringsbudgeten tar slut returnerar även äldre backtracking sista punkten utan garanti att den är giltig; detta är en separat, ärvd begränsning och har inte räknats som en ny regression i PR:n.

**Testresultat:** hela PR-headens `tests/` **198/198 godkända**, inklusive de sex nya testerna i `testLineSearchDerivative`; `AI_Tests/` **4/4 godkända**. GitHub Actions för samma head är också [success](https://github.com/ingemarhelander/kalmanrates/actions/runs/48361913572). Egna riktade kontroller **5 godkända, 2 misslyckade av 7**, inga ofullständiga: två röda tester visar samma NaN-fel direkt och genom optimeraren. De fem gröna täcker backtrackingkontroll, CG, båda denoise-lösarna samt den avsedda teckenregelns begränsning på en icke-unimodal funktion. Ingen assertion har försvagats. En första riktad körning saknade Windows PowerShells modulsökväg och fick `ResumeFingerprint`-miljöfel; omkörningen ovan har korrekt miljö. De initiala loggarna är bevarade. Inget MATLAB-licensfel -1.2.

PR-headens förälder/gemensamma bas är `367b774`, medan main är `26e482f`. Det senare publicerade delrumstestet för 21 finns därför inte i headens gröna helkörning; den faktiska trepunktsdiffen för PR:n tar inte bort testet. Grönt här ersätter inte tidigare 292-fallsresultat på main med lokala QA-tillägg och godkänner inte 21/43.

**Metodbegränsning:** positiv derivata i en accepterad punkt bevisar inte allmänt att ett maximum hittats eller att f ökat. Det deterministiska exemplet f(x)=x-5x^2+3.5x^3 ger från x=0 steget x=1, f=-0.5 och f'=1.5. Det är en följd av den avsedda teckenregeln på en funktion med flera extrempunkter, inte en separat påstådd implementationbugg. Att derivative skulle vara bättre än polynomial behöver jämförbara numeriska resultat innan det används som slutsats i rapporten.

**Samordning med UI:** ännu öppna PR #119:s head `3307c1ce53a7`, `kalmanOptimizeApp.m:80–83`, listar bara polynomial/backtracking och läser direkt configvärdet. Den behöver även hantera derivative när båda PR:erna ska användas tillsammans. Detta är en kompatibilitetslucka mellan två öppna PR:er, inte en redan reproducerad regression i main.

Bevis: `docs/validation/pr123-derivative-2026-12-09/` innehåller `testPr123DerivativeReview.m`, `runPr123Review.m`, CSV/loggar för helkörning och riktade tester, `snapshot-path.txt` samt `review-summary.json` med versioner, hash och exakta utfall. Exportens CRLF skiljer sig från Git-blobarnas LF; innehållet i samtliga fem PR-filer är kontrollerat identiskt efter normalisering av radslut. Ändringar i denna omgång: dessa valideringsfiler samt endast de två befintliga statusdokumenten. Produktionsfiler/Idas tester är orörda. Inga commits/pushar/merge, skickade kommentarer eller inlämnad GitHub-review. Rekommendation: rätta NaN-fallet före merge, behåll båda linjesökningsalternativen och jämför dem empiriskt. P1-status fortsatt **22 tekniskt godkända, 11 ej verifierade, 1 underkänt (21)**.


## Uppdatering 2026-12-10: PR #123 mergad och NaN-rättningen verifierad

Senaste hämtade main är `c8d87131f51d49f2a9d7b332930916c3a86b87df`, efter tidigare `26e482f`. Nya commits: `fcebdef` (derivative-metoden), `bf6d167` (ändligt F krävs för godkännande) och `c8d8713` (merge av #123 den 10 december). Det tidigare reproducerade NaN-felet är nu rättat för testfallet: den felande punkten avvisas, steget halveras och en giltig punkt används. Oförändrade tidigare reproduktionstester passerar både direkt och genom optimeraren.

Riktad omkörning på isolerad exporterad main: **14/14 godkända, inga misslyckade/ofullständiga** (7 i uppdaterade `testLineSearchDerivative`, 7 egna tidigare reviewkontroller). Detta omfattar båda tidigare röda NaN-kontrollerna samt SD/CG och båda denoise-lösarna. Main-[Actions](https://github.com/ingemarhelander/kalmanrates/actions/runs/48563330592) är verifierad success. Hela lokala QA-sviten är inte omkörd; resultatet är en riktad kontroll och godkänner inte de kvarstående avvikelserna i 21/43. Inga assertions ändrades och inga produktionsfiler redigerades. Bevis: `validation/main-update-2026-12-10/derivative-recheck.csv`, logg, oförändrad kopia av reviewtestet, snapshot-sökväg och `update-summary.json`.

PR #119 är fortfarande öppen på oförändrad head `3307c1ce53a7`; GitHub rapporterar mergeable=false. Tidigare UI-fynd kvarstår därför som ej åtgärdsverifierade. Nya branchlägen har inventerats men inte godkänts: riktningsval `ad91e0f` (välja bästa riktning/denoise-läge och ändrade startsteg), `pre-filtration-again` på `766ead2` (inklusive main-integration och datapunktsrättning), samt nya `examine_prefilter` på `d09dcc4` (förfiltreringsundersökning/figurer). Att koden finns eller brancherna flyttats innebär inte att tidigare krav-53-fel är verifierat lösta. Ingen merge/checkout av dessa brancher gjordes.

De två befintliga statusdokumenten och valideringsunderlaget uppdaterade; lokala ändringar bevarade. Inga commits/pushar/merge eller externa kommentarer. P1-status fortsatt **22 tekniskt godkända, 11 ej verifierade, 1 underkänt (21)**.


## Publiceringskontroll 2026-12-10: samlat P1-paket på senaste main

På användarens klartecken har paketet förberetts på ren branch från main `c8d87131f51d49f2a9d7b332930916c3a86b87df`. Det omfattar nio nya P1-testklasser, två fixtures, `scripts/checkP1Acceptance.m`, de två befintliga statusdokumenten samt ett begränsat urval CSV/JSON-bevis och den senaste körloggen. `testP1DenoiseSubspace.m` finns redan på main och är oförändrad. Experimentell parameterskalning, äldre Markdown-utkast, marknadsmodellskripten och den lokala CI-utökningen ingår inte. Historiska hänvisningar till ytterligare loggar/reproduktionsskript avser det lokala valideringsarkivet; endast utvalda bevis är publicerade.

| Urval | Totalt | Godkända | Misslyckade | Ofullständiga |
|---|---:|---:|---:|---:|
| P1-urval, redan inkluderat i tests/ | 94 | 82 | 12 | 0 |
| Hela tests/ | 293 | 281 | 12 | 0 |
| AI_Tests/ | 4 | 4 | 0 | 0 |
| Unika fall tests/ + AI_Tests/ | 297 | 285 | 12 | 0 |

Alla tolv röda namn är maskinellt jämförda med föregående helkörning och identiska: åtta delrumsavvikelser för 21 och fyra starkare modell-f-kontroller för 43. De senare bevisar inte fyra nya solverbuggar. Inga nya regressioner, ofullständiga tester eller licensfel -1.2. MATLAB-processens exitkod 1 är väntad från `assertSuccess`, eftersom dessa assertions bevaras. Körningen använde MATLAB R2026b Update 1 på Windows och en lokalt byggd, ignorerad AD-test-MEX; binären publiceras inte. Verkliga PCT-workers och nya marknadsdatakörningar ingår inte i denna kontroll. Två historiska AI-tester utanför main som användes i föregående 292-fallsjämförelse ingår inte här; sju derivative-tester har tillkommit på main, vilket förklarar skillnaden i totalsumma.

[Resultatsammanställning](validation/p1-publication-2026-12-10/results-summary.json), [hela tests/](validation/p1-publication-2026-12-10/full.csv), [P1-urval](validation/p1-publication-2026-12-10/targeted.csv), [AI](validation/p1-publication-2026-12-10/ai-reference.csv), [körlogg med felbevis](validation/p1-publication-2026-12-10/publication-tests.log).

Produktionskod, Idas tester och ordinarie CI-lista är oförändrade. Ett grönt ordinarie CI-urval är därför inget godkännande av de röda diagnostiska P1-fallen. P1-status fortsatt **22 tekniskt godkända, 11 ej verifierade, 1 underkänt (21)**.
