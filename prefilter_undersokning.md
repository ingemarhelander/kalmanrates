# Undersökning av förfiltreringen (2026-12-09)

Underlag till gruppen och Jörgen. Beteckningarna följer Jörgens dokument
*Forward rates futures* (kalmanRante.pdf), avsnitt 2:

    z_t = g_t(θ^g, x_t^s) + I_t^z x_t^u + v_t          (ekv. 13)

- x^s = (x^p; x^c): kurvtillstånden, PCA-faktorer x^p (6 st) och ECB-steg x^c (16 st).
- x^u: en avvikelse per instrument (28 st), `x(ns+1:end)` i koden.
- v_t: mätbrus.

## Bakgrund

På mötet 9/12 ("9/12 m Jörgen.docx" i Drive) sa vi att dubbelfiltreringen gav fel på
±50 bps för alla löptider. Jörgen menade att första steget bara borde ge 3–4 bps, och bad
oss ta fram v i båda stegen. Uppgift: "Sebbe kollar baspunkterna".

## Vad förfiltreringen gör

Koden kommer från Alvas branch `pre-filtration-again` (commit `7e8d207`). Alva har sedan
pushat `766ead2` (2026-12-09 19:54) där hon också sätter startpunkten före förfiltreringen
(`prefilterStartPoint`/`dataStartPoint`), alltså samma rättning som här. Skillnader: hennes
z̃ innehåller x^u och bruset sqrt(Σ^v/100), vår är utan flaggan bara g(x^s). Det äldre
beskrivna skalet sqrt(Σ^v/100) ger standardavvikelsen sqrt(Σ^v)/10. När den nya
`prefilter_add_noise`-flaggan är true används i stället standardavvikelsen sqrt(Σ^v)/100
(varians Σ^v/10000).

1. `buildKalmanModel` bygger modellen som vanligt (PCA från `EUR100.mat`).
2. `kalmanPrefilterPca` kör Kalmanfiltret på de riktiga priserna z_t och tar x_t^t
   (ekv. 53).
3. Rena priser: z̃_t = g_t(θ^g, x_t^{t,s}), alltså utan v_t och x^u.
4. Filtret körs igen på z̃_t, och forwardkurvor byggs från x^s:
   f_t = Ef · x^p + stegfunktioner · x^c.
5. Kurvorna sparas i `EUR100_prefiltered.mat`, ny PCA görs på dem och en ny modell med
   z̃_t som observationer sparas som `..._prefiltered.mat`.

## Resultat 1: felet på ±50 bps var x^u, inte bruset eller v

Förfiltreringen körde med modellfilens råa startvärden: Σ^v = 10, Σ^w = Σ^0 = 1 för x^u
och a^x = 0. Då är x^u lika billigt att flytta som kurvtillstånden, och filtret lägger en
jämn kurvform i x^u (+63 bps för EONIA, −30 bps för 2Y, +50 bps för 10Y). v_t ser litet
ut (0,4 bps), men kurvan g_t(x^s) ligger upp till 60 bps fel. Den här kurvan och de rena
priserna fick med sig felet.

Optimeringen (`start_point data`) har inte det här problemet: `data_start_point` sätter
startvärdena utifrån datan. Förfiltreringen använder nu samma startpunkt (`data_start_point`
på in-sample-dagarna).

Modell 2005-08-15 till 2006-08-15, out-of-sample till 2007-03-01, EONIA + OIS (bps):

| | median | 95 % | max |
|---|---|---|---|
| Alvas original (startvärden, brus sqrt(Σ^v/100) ≈ 3000 bps), totalt | 1 241 | 4 128 | 12 054 |
| Startvärden utan brus, z̃ = g + I^z x^u, totalt | 0,74 | 3,6 | 156 |
| Startvärden utan brus, z̃ = g, totalt | 25,6 | 64 | 166 |
| **`data_start_point`, z̃ = g (nuvarande kod)** | | | |
| v1, första filtreringen | 0,08 | 0,56 | 11 |
| borttaget x^u | 2,53 | 12,3 | 41 |
| v2, andra filtreringen | 0,05 | 0,28 | 2,7 |
| **totalt, riktiga priser − förfiltrerad modell** | **2,56** | **12,4** | **43** |

(I raden med z̃ = g + I^z x^u syns felet inte i priserna, men det finns ändå i kurvorna.)

Kvarvarande fel sitter i den korta änden (median av totalfelet: EONIA 12,6, 1W 10,5,
2W 9,4, 3W 8,2, 1M 5,7, 4–7M 5–7, längre löptider 1–4 bps). x^u hoppar ungefär vid
ECB:s räntehöjningar (dec 2005, mars, aug och dec 2006). Det kan vara en verklig avvikelse
(EONIA mot styrräntan) eller att stegen x^c inte fångar korta änden. Inte undersökt än.

## Resultat 2: den nya PCA:n blir inte bättre

Jämfört med gamla PCA:n (från `EUR100.mat`), samma parametrar, riktiga priser:

| | gamla PCA | nya PCA |
|---|---|---|
| median \|v\|, in-sample / out-of-sample | 0,74 / 0,53 bps | 1,15 / 0,84 bps |
| log-likelihood | −24 099 | −24 149 |
| ojämnhet (rms andra differens × 1e5) | 0,006–0,23 | 1,9–72 |

(Jämförelsen gjordes med var(x^u) = 1e-4, före bytet till `data_start_point`.)

De nya komponenterna har hack mellan 0 och 1,3 års löptid (`fig/pcaCompare.png`). Orsak:
de förfiltrerade kurvorna innehåller ECB-stegen, som flyttar sig i löptid varje dag, och
PCA:n försöker beskriva dem. Stegen modelleras redan med x^c. Det stämmer med punkten
"sjuka PCA-komponenter" från mötet: felet ligger troligen inte i plottningen.

Grundproblem: kurvorna byggs av den gamla PCA:n (Ef · x^p) plus stegen. Utan stegen ger
en ny PCA samma 6-dimensionella rum som förut, och med stegen blir den sämre. Förfiltreringen
kan alltså inte lära modellen nya kurvformer.

## Rekommendation

- Huvudflödet: gamla PCA:n, riktiga priser z_t, `start_point data`, `pre_filtration false`.
- Att optimera mot z̃_t är cirkulärt: modellen skattas mot sina egna priser.
- Frågor till Jörgen:
  1. Vad var tanken att den nya PCA:n skulle fånga, när kurvorna byggs av den gamla?
  2. Ska x^u ha mindre varians än v och stegen, eller dras mot noll (θ^F < 1)?
  3. Är 5–13 bps i x^u i korta änden kring ECB-besluten rimligt?

## Kod (branchen `examine_prefilter`)

- `model/kalmanPrefilterPca.m`: förfiltreringen, z̃_t = g_t(x_t^{t,s}), startpunkt från
  `data_start_point`.
- `model/data_start_point.m`: flyttad oförändrad från `kalmanOptimizeMain.m`, så att
  optimeringen och förfiltreringen använder samma kod.
- `scripts/buildKalmanModel.m`: steg 2–5 ovan, körs när `pre_filtration true` i config.
- `scripts/runReducedIrCurvesInit.m`: kan läsa `EUR100_prefiltered.mat`.
- Ej övertaget från Alva: ändringen i `kalmanOptimizeMain.m` (behövs inte och var trasig).

Analysskript:

- `scripts/comparePrefilterPasses.m` → `fig/prefilterPasses.png`: v1, borttaget x^u, v2,
  totalt, och tabell per kontrakt.
- `scripts/compareMeasurementErrors.m`, `scripts/plotPrefilterErrors.m`: z i `EUR100.mat`
  jämfört med v (från förra sessionen).

Figurer i `fig/`:

- `prefilterPasses_dataStartPoint.png`: nuvarande kod.
- `prefilterPasses_noC_cvar1e-4.png`: var(x^u) = 1e-4, före `data_start_point`.
- `pcaCompare.png`: gamla och nya PCA-komponenter.

## Så kör man

```matlab
% pre_filtration true i scripts/kalmanOptimizeMain.config
run('scripts/buildKalmanModel.m')
run('scripts/comparePrefilterPasses.m')
```

Bygget skriver över `data/kalmanModel_<perioder>.mat`. Kopia av den tidigare filen:
`data/kalmanModel_2005-08-15_2006-08-15_2007-03-01_backup20261207.mat` (lokal, ej i git).
