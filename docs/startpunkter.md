# Startpunkter för optimeringen

Det här dokumentet beskriver hur startpunkten för `kalmanOptimizeMain` bestäms
med `start_point data`, som är den rekommenderade startpunkten. För varje
parameter står antingen varför det fasta värdet valts, eller hur värdet räknas
fram och varför det blir som det blir. Sist finns de alternativa startpunkterna
(`init`, `saved`, `resume`) och störningen för multistart.

Koden finns i `data_start_point` i `scripts/kalmanOptimizeMain.m`.

## 1. Modellen och vad som optimeras

Tillståndet $x_t$ har längd $n_x = n_p + n_c + n_u$:

| Del | Antal | Betydelse |
|---|---|---|
| PCA-faktorer | $n_p = 6$ | Forwardkurvans form (nivå, lutning, krökning, ...) |
| CB-steg | $n_c = 16$ | Förväntade räntesänkningar och räntehöjningar vid kommande ECB-möten |
| Kontrakt | $n_u = 28$ | En osystematisk faktor per kontrakt (OIS och liknande) |

Modellen är

$$x_{t+1} = F_t\,x_t + w_t,\qquad w_t \sim N(0,\ \mathrm{diag}(\Sigma_w)),\qquad F_t = A_t\,\mathrm{diag}(\theta_F)\,B_t$$

$$z_t = (\text{kurser beräknade från } x_t) + v_t,\qquad v_t \sim N(0,\ \mathrm{diag}(\Sigma_v))$$

$$x_0 \sim N(a_x,\ \mathrm{diag}(\Sigma_0))$$

Målfunktionen som maximeras är log-likelihood plus en log-barriär som håller
varianserna positiva:

$$f = \log L + \mu \left(\textstyle\sum \log \Sigma_w + \sum \log \Sigma_v + \sum \log \Sigma_0\right),\qquad \mu = 10^{-2}$$

Med `optCase 9` optimeras `thetaF`, `Sigmav`, `Sigmaw`, `ax` och `Sigma0`.
`Ef` (PCA-egenvektorerna) optimeras inte. Parametrar för kontrakt som saknar
noteringar under optimeringsperioden optimeras inte heller, eftersom de inte
påverkar likelihooden.

**Enheter.** Kurserna `z` är i decimalform: en ränta på 3,85 % lagras som
0,0385. En baspunkt (bp) är alltså $10^{-4}$, och variansen för en
standardavvikelse på 1 bp är $10^{-8}$. Det är förklaringen till att
varianserna i startpunkten blir så små.

## 2. Startpunkten `data`, parameter för parameter

Allt som räknas fram från data räknas **bara på optimeringsdagarna**
(`insample_start` till `insample_end`). Inget från out-of-sample-perioden
används, så utvärderingen förblir out-of-sample. Värdena följer datans egen
skala och fungerar därför oavsett i vilken enhet kurserna är angivna.

### 2.1 `Sigmaw` för PCA-faktorerna: räknas fram

$$\Sigma_{w,i} = \mathrm{Var}\big(s_{t+1,i} - s_{t,i}\big),\qquad i = 1,\dots,6$$

där $s_{t,i}$ är skoren för PCA-faktor $i$ dag $t$, det vill säga forwardkurvan
projicerad på egenvektorn: $s_t = f_t^\top E_f$.

**Varifrån skorerna kommer.** När modellen byggs (`runReducedIrCurvesInit.m`)
räknas skorerna som `xpInit = fH * Ef`, där `fH` är de dagliga
forwardkurvorna (räntor per löptidsdag) och `Ef` egenvektorerna från
avsnitt 2.8. De sparas i modellen som `K.x{t}(1:np)`. Skorerna kommer alltså
från de byggda forwardkurvorna, inte direkt från kontraktskurserna `z`. Bara
skorerna på optimeringsdagarna används: modellen begränsas till de dagarna
(`subsetKalmanModel`) innan variansen räknas.

**Varför.** För PCA-faktorerna är modellen i praktiken en slumpvandring,
$s_{t+1} = s_t + w_t$, eftersom $\theta_F = 1$. Då är processbruset exakt den
dagliga förändringen, och dess varians skattas naturligt med den observerade
variansen i den dagliga förändringen.

**Vad det blir.** För 2005–2008: `[4.4e-4 1.8e-4 5.3e-5 4.8e-5 3.8e-5 3.8e-5]`,
alltså störst för nivåfaktorn och mindre för de högre faktorerna, som väntat.

**Varför inte som förut (`ef·1e5`).** I `init` sattes startvärdet till
PCA-egenvärdena `ef` gånger $10^5$. Men `ef` är variansen i kurvans **nivå**
över hela perioden, inte i den **dagliga förändringen**. Nivån varierar mycket
mer än en dags förändring: för faktor 1 är `ef` = 0,066 medan den dagliga
variansen är 0,00044. Gånger $10^5$ blev startvärdet 6570, alltså cirka
$10^7$ gånger för stort.

**Känslighet.** Att multiplicera värdet med 0,1 eller 10 ändrar f med under
1 %, så valet är robust.

### 2.2 `Sigmav` (mätbrus): räknas fram

$$\Sigma_{v,j} = c,\qquad c = 0{,}1 \cdot \mathrm{median}_j\ \mathrm{Var}\big(z_{t+1,j} - z_{t,j}\big)$$

Variansen räknas per kontrakt $j$ över de dagar där kontraktet har en notering
både dag $t$ och dag $t+1$. Sedan tas medianen över kontrakten. Samma värde
$c$ används för alla kontrakt.

**Varför.** En kontraktskurs rör sig från dag till dag av tre skäl: de
gemensamma faktorerna (PCA och CB-steg), kontraktets egen faktor och
mätbruset. Variansen i den dagliga kursförändringen är därför en övre gräns
för de kontraktsspecifika delarna. Merparten av rörelsen förklaras av de
gemensamma faktorerna, så mätbruset bör vara en mindre del av den totala
variansen.

- **Medianen** används i stället för medelvärdet för att några få illikvida
  kontrakt med stora hopp inte ska styra värdet.
- **Faktorn 0,1** är vald empiriskt (se avsnitt 4). Den är inte härledd
  teoretiskt.

**Hur differenserna räknas.** Kurserna läggs i en matris med en rad per
optimeringsdag och en kolumn per kontrakt, med NaN där kontraktet saknar
notering. En differens finns bara där kontraktet är noterat två dagar i rad;
övriga blir NaN och hoppas över (`var(..., 'omitnan')`). Dagar i rad betyder
dagar i rad i datan, alltså handelsdagar.

**Kontroll av storleken.** $c$ ligger under varje enskilt kontrakts egen
dagliga varians i alla tre testade modellerna:

| Modell | $c$ | Minsta och största kontraktsvarians |
|---|---|---|
| 2005–2006 | $7{,}4 \cdot 10^{-9}$ | $1{,}2 \cdot 10^{-8}$ – $4{,}3 \cdot 10^{-7}$ |
| 2005–2008 | $1{,}0 \cdot 10^{-8}$ | $1{,}3 \cdot 10^{-8}$ – $7{,}4 \cdot 10^{-7}$ |
| 2016–2018 | $7{,}1 \cdot 10^{-10}$ | $2{,}3 \cdot 10^{-9}$ – $6{,}9 \cdot 10^{-8}$ |

Startpunkten antar alltså aldrig att mätbruset eller kontraktets egen faktor
ensam rör sig mer än vad något kontrakt faktiskt gör, vilket är det
resonemanget ovan kräver.

**Vad det blir.** 2005–2006: $7{,}4 \cdot 10^{-9}$. 2005–2008: $1{,}0 \cdot 10^{-8}$
(standardavvikelse cirka 1 bp). 2016–2018: $7{,}1 \cdot 10^{-10}$ (cirka 0,3 bp,
troligen lägre eftersom räntorna rörde sig mindre under perioden med
negativa räntor).

### 2.3 `Sigmaw` för kontraktens faktorer: räknas fram

Samma värde $c$ som för `Sigmav`.

**Varför.** Samma resonemang: kontraktets egen dagliga rörelse är en mindre
del av den totala dagliga kursförändringen. I testerna var det bäst att sätta
mätbruset och kontraktsbruset till ungefär lika stora värden. Det är
**kvoten** mellan dem och de gemensamma faktorerna som spelar roll: att byta
bara den ena gav mycket mindre förbättring än att byta båda samtidigt.

### 2.4 `Sigmaw` för CB-stegen: räknas fram

Samma värde $c$ som för `Sigmav`.

**Varför.** CB-stegen beskriver marknadens förväntan på ett visst ECB-beslut.
Den förväntan ändras sällan mycket från en dag till nästa, så variansen ska
vara liten jämfört med kurvans totala rörelse. Det gamla värdet 1 motsvarade
en standardavvikelse på 100 procentenheter per dag.

**Osäkerhet.** I testet (avsnitt 4) var 0,1·median det största av de prövade
värdena (0,001, 0,01 och 0,1 gånger medianen) och gav bäst f. I ett tidigare
test med fasta värden gav $10^{-7}$ ungefär samma f som $10^{-8}$. Det exakta
värdet spelar alltså mindre roll så länge det ligger i intervallet
$10^{-8}$–$10^{-7}$ (för 2005–2008). Optimeringen får finjustera.

### 2.5 `thetaF` = 1: fast värde

**Vad det är.** Diagonalen i övergångsmatrisen: hur stor del av gårdagens
tillstånd som finns kvar idag. På datum då ett ECB-beslut träder i kraft
flyttas dessutom CB-stegen ett steg (matrisen $B_t$), så att steget för nästa
möte blir det aktuella.

**Varför 1.** Räntor är på dagsdata nästan perfekt persistenta: dagens kurva
är den bästa gissningen på morgondagens. $\theta_F = 1$ betyder slumpvandring,
vilket är standardantagandet. Värden över 1 ger en explosiv modell, och värden
klart under 1 skulle betyda att räntorna dras mot noll varje dag.

**Test.** De sparade parametrarna i `kalmanXoptAll.mat` har också exakt
$\theta_F = 1$. Att byta `thetaF` mellan init och de sparade värdena ändrade f
med 0.

### 2.6 `ax`: PCA-delen räknas fram, resten är 0

**Vad det är.** $E[x_0]$, förväntat starttillstånd. Filtret startar på första
optimeringsdagen (även vid out-of-sample-utvärderingen och i plottarna), och
prognosen för den dagen är $F_1 a_x$. Efter det bestäms tillståndet av
observationerna.

| Del | Värde | Varför |
|---|---|---|
| PCA-faktorer | Skorerna första optimeringsdagen, `K.x{1}(1:np)` | Marknadens faktiska kurva den dagen |
| CB-steg | 0 | Avvikelser utan känd riktning vid start |
| Kontraktsfaktorer | 0 | Per definition avvikelser kring kurvan, med medelvärde 0 |

**Varför PCA-delen inte kan vara 0.** PCA-skorerna beskriver hela räntenivån,
inte en avvikelse: kurvan är $E_f s$. `ax = 0` betyder alltså att kurvan
börjar på 0 %, när den i själva verket låg på cirka 2 % år 2005 (skoren för
nivåfaktorn är 1,89 första dagen 2005-08-15).

**Vad som gick fel med `ax = 0`.** En kurs modelleras som kurvans
systematiska del (PCA och CB-steg) **plus** kontraktets egen faktor
(observationsmatrisen är `H = [G Iz]`). Med `ax = 0` och samma `Sigma0` = 1
för alla tillstånd var det billigast för filtret att lägga nivån i de 28
kontraktsfaktorerna (cirka 0,02 var) i stället för i PCA-nivåfaktorn (skor
cirka 1,9, eftersom egenvektorerna är normerade över 3666 löptidsdagar). Med
litet `Sigmaw` låg felet sedan kvar hela perioden. Kurvan låg i snitt 2–2,6
procentenheter fel, men kurserna förutsågs ändå bra, eftersom
kontraktsfaktorerna rättade till felet vid varje noterad löptid.

**Varför det inte syntes.** Likelihooden mäter bara hur väl summan (kurva plus
kontraktsfaktor) förutsäger kursen. Fördelningen mellan dem påverkar knappt f
(se avsnitt 4). Plottarna ritar också prognosen inklusive kontraktsfaktorerna,
och bara vid noterade löptider. Optimeringen rättar det inte heller: f är
nästan okänsligt för `ax`, så gradienten är försumbar (efter 30 iterationer
hade `ax` ändrats med cirka $10^{-18}$).

**Läckage.** Prognosen för första dagen bygger delvis på samma dags kurva. Det
gäller bara första in-sample-dagen och påverkar inte out-of-sample.

### 2.7 `Sigma0`: räknas fram, 10 × den dagliga variansen

**Vad det är.** $\mathrm{Var}[x_0]$, osäkerheten i starttillståndet.

$$\Sigma_0 = 10\cdot\Sigma_w$$

alltså 10 × den dagliga variansen från avsnitt 2.1 för PCA-faktorerna och
$10c$ för CB-steg och kontraktsfaktorer.

**Varför.** Vi är lika osäkra på startläget som på ungefär tre dagars rörelse
($\sqrt{10} \approx 3$ dagars standardavvikelse). Det är litet nog för att
filtret inte ska kunna flytta kurvans nivå till kontraktsfaktorerna, men stort
nog för att de första dagarnas observationer ska kunna rätta till startvärdet.

**Varför inte 1 som förut.** I decimalform är en standardavvikelse på 1 hela
100 procentenheter. Det ser ut som en ofarlig diffus prior, men eftersom
tillstånden har helt olika skala (PCA-skorer cirka 1, kontraktsfaktorer cirka
0,0001) gav samma värde för alla filtret frihet att lägga nivån där det var
billigast, se 2.6. Det räcker inte att bara ändra `ax`: med `ax` rätt men
`Sigma0` = 1 kvar sjönk kontraktsfaktorerna bara från 211 bp till 31 bp
(2005–2006).

### 2.8 `Ef` (PCA-egenvektorerna): från modellen, optimeras inte

`Ef` tas fram när modellen byggs (`buildKalmanModel`, som anropar
`runReducedIrCurvesInit.m`). Den är inget startvärde som väljs här, utan en
del av modellen. Startpunkten ändrar den inte, och den optimeras inte.

**Hur den tas fram.** PCA på kovariansen av forwardkurvans **nivåer**,
`cov(fH(1:nIn, 1:nH))`, där `nIn` är antalet in-sample-dagar. De 6
egenvektorerna med störst egenvärden behålls (`nEigs = 6`). Funktionen
`pcaIRS` gör först en PCA på dagliga **förändringar**, men den skrivs sedan
över av PCA:n på nivåer, så det är nivå-PCA:n som används.

**Varför det inte läcker.** Bara in-sample-dagarna ingår. När modellen
läses kontrollerar `kalmanOptimizeMain` att PCA:n inte använt några dagar
efter `out_of_sample_start` (fältet `pcaCutoff` i modellfilen).

**Varför 6 komponenter.** Antalet är satt i koden och motiveras inte där.
Hur stor del av variansen komponenterna förklarar visas i figuren som
`pcaIRS` ritar när modellen byggs, men sparas inte i modellfilen. Valet
påverkar vad PCA-faktorerna betyder, men inte hur deras startvärden räknas
(avsnitt 2.1 fungerar för vilket antal som helst).

### 2.9 Kontrakt utan noteringar under optimeringsperioden

Ett kontrakt som inte är noterat någon dag i optimeringsperioden påverkar
inte likelihooden där. Dess parametrar (`Sigmav`, och `thetaF`, `Sigmaw`,
`ax` och `Sigma0` för dess faktor) optimeras därför inte, eftersom
barriärtermen ensam annars skulle driva deras varianser mot oändligheten.

**Vilket värde de får.** Samma startvärden som övriga kontrakt: $c$ för
`Sigmav` och `Sigmaw`, och 1, 0 respektive $10c$ för `thetaF`, `ax` och
`Sigma0`. Kontraktet bidrar inte heller till $c$, eftersom det saknar
differenser.

**Varför det spelar roll.** Om kontraktet är noterat under
out-of-sample-perioden utvärderas det med de här startvärdena, inte med
optimerade värden. Startvärdet $c$ är då ett rimligt antagande: samma
storleksordning som de kontrakt som går att skatta.

**I de testade modellerna.** I alla tre modellerna är samtliga 28 kontrakt
noterade under optimeringsperioden, så fallet uppstår inte där.

### 2.10 Det som finns i modellen men inte är startvärden

**Barriärvikten $\mu = 10^{-2}$.** Den ingår i målfunktionen f och påverkar
vart varianserna går under optimeringen, men den väljs inte av startpunkten.
I `data`-startpunkten är barriärtermen
$\mu(\sum\log\Sigma_w + \sum\log\Sigma_v + \sum\log\Sigma_0)$ cirka −14
(−14,1, −13,8 och −15,8 för de tre modellerna), att jämföra med f på 50 000
till 180 000. Den påverkar alltså inte jämförelserna mellan startpunkter i
avsnitt 4. Värdet $10^{-2}$ motiveras inte i koden.

**`Sigmax` och `nuv`.** Modellklassen `clsKalmanIr` har två fält till:
`Sigmax` (värde 0 för PCA-faktorer och CB-steg, 100 för kontrakt) och
`nuv` = 8, som är frihetsgrader för en Student-t-fördelning
(`vStudentsT = true`). Inget av dem skickas till `mexKalmanLogLikelihood`,
och likelihooden där är normalfördelad. De påverkar alltså varken f eller
startpunkten, och behöver inga startvärden.

**Antalet CB-steg, $n_c = 16$.** Det följer av hur många kommande ECB-möten
modellen följer, och är en del av modellens struktur, inte en parameter.

## 3. Sammanfattning

| Parameter | Värde i `data` | Fast eller räknat | Påverkan på start-f |
|---|---|---|---|
| `Sigmaw`, PCA | Var(daglig förändring av skorerna) | Räknat | Stor |
| `Sigmav` | 0,1 · median Var(daglig kursförändring) | Räknat | Mycket stor |
| `Sigmaw`, kontrakt | Samma som `Sigmav` | Räknat | Stor (tillsammans med `Sigmav`) |
| `Sigmaw`, CB-steg | Samma som `Sigmav` | Räknat | Måttlig |
| `thetaF` | 1 | Fast (slumpvandring) | Ingen |
| `ax` | PCA: skorerna första dagen, övriga 0 | Räknat (PCA) och fast (övriga) | Liten på f, **avgörande för kurvan** |
| `Sigma0` | 10 × daglig varians | Räknat | Liten på f, **avgörande för kurvan** |
| `Ef` | Från modellen (nivå-PCA, in-sample) | Fast, optimeras inte | – |
| Kontrakt utan noteringar | Samma som övriga kontrakt | Fast, optimeras inte | Ingen (finns inte i de testade modellerna) |

## 4. Underlag: hur valen testades

Måttet är målfunktionen f i startpunkten, före optimering, beräknad på
optimeringsdagarna. Högre är bättre.

**Startpunkterna jämförda:**

Kolumnen "`data`, varianser" är `data` med bara varianserna enligt 2.1–2.4
och `ax` = 0, `Sigma0` = 1 (den första versionen). Kolumnen "`data`" är den
nuvarande, med `ax` och `Sigma0` enligt 2.6–2.7.

| Modell (in-sample) | `init` | `saved` | `data`, varianser | `data` |
|---|---|---|---|---|
| 2005-08-15 – 2006-08-15 | −16 654 | – | 51 823 | 52 150 |
| 2005-08-15 – 2008-08-15 | −49 652 | 42 521 | 149 588 | 149 910 |
| 2016-01-01 – 2018-12-31 | −49 115 | (fel antal parametrar) | 176 615 | 180 791 |

Som jämförelse nådde helgkörningen från `saved` (10 starter, 1000
iterationer) 44 158 för 2005–2008. `data` ger alltså en betydligt bättre
punkt redan innan optimeringen börjar.

**Kurvans nivå: kontraktsfaktorerna.** f mäter inte om kurvan är rätt, så
startpunkterna mättes också med Kalmanfiltret på optimeringsdagarna (de
första 20 dagarna borträknade): hur stora kontraktsfaktorerna är efter
uppdatering, alltså hur mycket av kurserna som inte förklaras av kurvan
(PCA och CB-steg), och prognosfelet en dag framåt.

| Modell | Kontraktsfaktorer, `data` varianser | Kontraktsfaktorer, `data` | Prognosfel, `data` varianser | Prognosfel, `data` |
|---|---|---|---|---|
| 2005–2006 | 211 bp (max 370) | 4,9 bp (max 41) | 5,37 bp | 5,36 bp |
| 2005–2008 | 262 bp (max 467) | 10,3 bp (max 70) | 5,46 bp | 5,49 bp |
| 2016–2018 | 191 bp (max 872) | 4,1 bp (max 13) | 1,46 bp | 1,35 bp |

Värdena är RMS. Prognosfelet och f är nästan desamma, men med `ax` = 0 och
`Sigma0` = 1 bar kontraktsfaktorerna 2–2,6 procentenheter av nivån, så kurvan
själv låg så mycket fel. Det är skälet till 2.6 och 2.7.

**Efter optimering (2005–2008, out-of-sample 2009-01-02 – 2009-02-27).** Den
här körningen gjordes med den första versionen av `data` (`ax` = 0,
`Sigma0` = 1), så den har nivåfelet ovan.

| Startpunkt | Slut-f | Out-of-sample per observation |
|---|---|---|
| `init` (2026-11-30) | −45 577 efter 31 iterationer | −2,13 |
| `saved` (helgkörning) | 44 158 efter 1000 iterationer | 2,05 |
| `data`, varianser (2026-12-03, 3 starter) | 162 727 efter 3 iterationer | 7,32 |

Med `data` är värdet per observation 7,62 på optimeringsdagarna och 7,32
out-of-sample. De ligger nära varandra, så det finns inget tecken på
överanpassning. Det säger dock bara att kursprognoserna är bra, inte att
kurvan är det.

**Vilka parametrar som spelar roll.** Från init-startpunkten byttes ett block i
taget mot de sparade värdena (2005–2008):

| Block | Ändring av f |
|---|---|
| `Sigmav` | +25 053 |
| `Sigmaw` | +2 657 |
| `Sigmav` och `Sigmaw` samtidigt | +91 621 |
| `ax` | −91 |
| `Sigma0` | +0,01 |
| `thetaF` | 0 |

Hela skillnaden **i f** ligger alltså i varianserna, och i synnerhet i kvoten
mellan mätbrus och processbrus. Att `ax` och `Sigma0` knappt påverkar f
betyder däremot inte att de är oviktiga: de avgör om nivån hamnar i kurvan
eller i kontraktsfaktorerna (se ovan och 2.6–2.7).

**Faktorn 0,1.** Rutnätet var $a \in \{0{,}03;\ 0{,}1;\ 0{,}3;\ 1\}$ för
`Sigmav`, $b \in \{0{,}03;\ 0{,}1;\ 0{,}3;\ 1\}$ för kontraktens `Sigmaw` och
$c \in \{0{,}001;\ 0{,}01;\ 0{,}1\}$ för CB-stegens `Sigmaw`, alla gånger
medianvariansen, med PCA-delen enligt 2.1. Bäst blev:

Rutnätet testades med `ax` = 0 och `Sigma0` = 1 (som påverkar f mycket
lite).

| Modell | Bästa $(a, b, c)$ | f |
|---|---|---|
| 2005–2006 | (0,1; 0,1; 0,1) | 51 823 |
| 2005–2008 | (0,1; 0,1; 0,1) | 149 588 |
| 2016–2018 | (0,3; 0,03; 0,1) | 177 815 |

För 2016–2018 ger (0,1; 0,1; 0,1) värdet 176 615, alltså under 1 % sämre än
det bästa. Därför används 0,1 för alla tre.

**Begränsningar.**
- Rutnätet är grovt, och `c` låg i kanten av det.
- Testen gäller startpunkten, inte optimum. Startpunkten behöver bara vara
  tillräckligt bra för att optimeringen ska hamna rätt.
- Bara tre modeller är testade, alla med samma kontrakt och samma antal
  CB-steg.

## 5. Övriga startpunkter

**`init`.** Modellens egna startvärden från `runReducedIrCurvesCls.m`:
`Sigmav` = 10, `Sigmaw` = `[ef·1e5; 1; 1]`, `thetaF` = 1, `ax` = 0,
`Sigma0` = 1. Varianserna är cirka $10^9$ gånger för stora för kurser i
decimalform (`Sigmav` = 10 betyder en standardavvikelse på cirka 300
procentenheter). Optimeringen kan inte rätta det: varje steg får gå högst
99 % av vägen till gränsen 0, så att krympa en varians med 9 tiopotenser
kräver mycket många iterationer. Init-körningen 2026-11-30 stannade efter 31
iterationer på −45 577. `ax` = 0 och `Sigma0` = 1 ger dessutom samma nivåfel
i kurvan som beskrivs i 2.6.

**`saved`.** Första kolumnen i `data/kalmanXoptAll.mat`. Har två problem:

1. **Fel skala.** Parametrarna verkar vara anpassade på kurser i procent.
   Sparat `Sigmav` ≈ $1{,}7 \cdot 10^{-4}$ delat med $100^2$ ger
   $1{,}7 \cdot 10^{-8}$, vilket stämmer med skalan i avsnitt 2.2.
2. **Läckage.** Filen innehåller också `Ef`, som skriver över modellens
   PCA-bas. Både parametrarna och `Ef` är troligen skattade på mer data än
   in-sample, så utvärderingen är inte säkert out-of-sample. Filen sparar
   inte heller vilka kontrakt eller ECB-möten den gäller, så att antalet
   parametrar stämmer garanterar inte att de hamnar rätt.

**`resume`.** Fortsätter körningar som sparats av `kalmanOptimizeMain` från
deras sista punkt, med hela vägen hittills. Hela parametervektorn (även `Ef`
och de parametrar som inte optimeras) tas från filen, så körningen fortsätter
exakt där den slutade. Sökriktningarna (CG-minnet) sparas inte, så den första
iterationen efter en fortsättning går längs gradienten. Inställningar:

- `resume_file`: `kalmanOptimizeResult.mat`, en kopia
  `kalmanOptimizeResult_<tid>.mat` eller `kalmanOptimizeProgress.mat` (för en
  avbruten körning).
- `resume_runs`: `all`, `best` eller körningsnummer, till exempel `1 4 7`.

## 6. Störning för multistart

Med `numStarts` > 1 startar körning 1 i startpunkten ovan, och övriga
körningar i störda kopior:

$$x^{(k)} = \max\big(x \odot e^{s z},\ x_{\text{lbd}}\big),\qquad z \sim N(0, I),\qquad s = \texttt{startPerturbation}$$

Störningen är multiplikativ, alltså i log-skala. För varianserna betyder
$s = 0{,}1$ ungefär ±10 % och variansen förblir positiv. Ger en störd punkt
ett icke-ändligt f halveras $s$ (med samma $z$) tills f blir ändligt.

**Begränsningar.**
- **`ax` för CB-steg och kontrakt** är 0 och störs aldrig, eftersom 0 gånger
  en faktor är 0.
- **`ax` för PCA-faktorerna** är nu skorerna första dagen och störs med cirka
  ±10 %. För nivåfaktorn (skor 1,89) är det cirka 0,19, vilket är ungefär
  3 standardavvikelser av `Sigma0`. Filtret rättar det under de första
  dagarna, men en del av felet kan hamna i kontraktsfaktorerna. Det är inte
  testat.
- **`thetaF` = 1 kan störas över 1**, vilket ger en explosiv modell.

Det vore bättre att bara störa varianserna.

Startpunkterna för `resume` störs inte.
