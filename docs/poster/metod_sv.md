# Postertext — BCR::ABL1 på nagini

Allt nedan är hämtat ur koden och resurserna i den här checkouten, inte ur minnet.
Siffrorna går att verifiera med kommandona längst ned.

---

## Metod (att klippa in)

BCR::ABL1-analysen körs som en *assay* i nagini, Klinisk Genetik Uppsalas
Snakemake-pipeline för Oxford Nanopore-data. Ett värde i `units.tsv`
(`assay: bcr_abl`) väljer delgrafen: 21 regler och 43 jobb, mot 72 för
WGS-vägen. Det är ingen separat pipeline och ingen avgrening — samma regler,
containrar och referenser som pipelinen i övrigt.

Läsningar från MinKNOW filtreras före alignment på basecallerns egen
medelkvalitet (`qs`-taggen, ≥ 14) och längd (800–2500 bp). cDNA-amplikonet
korsar introner, så alignment sker med `minimap2 -ax splice` mot GRCh37/hg19.

Tre oberoende frågor ställs på samma BAM:

**Vilken fusion?** Läsningar som korsar brytpunkten räknas per transkripttyp.
Åtta skiljs åt: från M-bcr e13a2 (b2a2) och e14a2 (b3a2), båda p210 vid KML;
från m-bcr e1a2 (p190, ALL); från μ-bcr e19a2 (p230, KNL); samt de atypiska
e13a3, e14a3 (p205), e1a3 (p185) och e6a2 (p195). Varje läsning är en molekyl, så fraktionen är en
direkt räkning och inte en modellskattning.

**Vilken resistens?** 73 kurerade TKI-resistensvarianter på 52 genomiska positioner över 38
kodon (244–499) i ABL1:s kinasdomän interrogeras. 38 av dem har en kurerad
TKI-resistensprofil; övriga rapporteras som oklassade eller synonyma, inte som
resistens. Varianter rapporteras från 1 % allelfraktion, och subklonalt ned
till 0,2 %. Bara BCR::ABL1-läsningar räknas — läsningar som också alignar i
BCR — eftersom resistens bara har betydelse i fusionen. I spädningsserien
saknade 4–7 % av läsningarna över kinasdomänen BCR-del; äkta varianter hade
ungefär samma allelfraktion i dem, men E499E låg på 2,9 % mot 0,15 % i
fusionsläsningarna: de innehåller ABL1-molekyler som inte är BCR::ABL1.
Läsningar vars baser inom ±3 bp från positionen avviker från
referensen räknas inte — varken som referens eller som variant — om inte
avvikelsen själv är en verklig allel: en substitution som provet bär på ≥ 1 %,
en anropad variant på en grannposition i panelen, eller en ovanligare ändring
som sitter på variantens egna läsningar och tillsammans med den klarar skärpta
sträng- och baskvalitetskrav som en molekyl. Utan det sista undantaget
förlorade en compound-subklon mellan 0,2 och 1 %, som T315M (ACT>ATG), alla
sina läsningar. Ett par som klarar bara det ena av de två kraven rapporteras
som REVIEW: det visas med sin allelfraktion men varken anropas eller
passerar som negativt. bcftools körs
alltid som ortogonal caller över alla ABL1-exoner, så att även varianter utanför
den kurerade listan syns — men bara på klonal nivå eller som stora subkloner:
som diploid caller anropade den inget under ~20 % i jämförelsen mot MiSeq.

**Samma molekyl?** En ONT-läsning spänner hela kinasdomänen (~1 kb), så när två
resistensmutationer hittas avgörs cis/trans genom att läsa av enskilda
läsningar — utan statistisk fasning och utan haplotypantagande. Skillnaden är
klinisk: en compound-mutation (i cis) ändrar TKI-valet, polyklonala mutationer
(i trans) gör det inte. Avläsningen är säker när båda mutationerna ligger väl över
positionsbakgrunden; se begränsningarna.

Leverans är en xlsx-arbetsbok byggd med xlsxwriter i samma form som övriga
CGU-pipelines, med VCF, TSV och JSON bredvid för vidare bearbetning.

---

## Specifikationstabell

| | |
|---|---|
| **Pipeline** | nagini, Snakemake 7 (hydra-genetics-konventioner) |
| **Val av analys** | `assay: bcr_abl` i `units.tsv`, eller `--assay bcr_abl` |
| **Omfattning** | 21 regler / 43 jobb (WGS-vägen: 72) |
| **Referens** | GRCh37 / hg19 |
| **Läsfilter** | nanostream, `qs` ≥ 14, 800–2500 bp |
| **Alignment** | minimap2 2.26, `-ax splice -y -Y --MD` |
| **Fusionstranskript** | 8 — e13a2, e14a2, e1a2, e19a2; atypiska e13a3, e14a3, e1a3, e6a2 |
| **Resistenspanel** | 73 varianter / 52 positioner / 38 kodon (244–499) |
| **Kurerad TKI-profil** | 38 av de 73 varianterna |
| **Räknade läsningar** | bara BCR::ABL1-läsningar (alignar även i BCR) |
| **Detektionsgräns** | AF ≥ 1 %; subklonalt ≥ 0,2 % |
| **Status per position** | DETECTED, SUBCLONAL, REVIEW, WILDTYPE; ARTIFACT (filter föll), LOW_DEPTH |
| **Täckningskrav** | djup ≥ 50, ≥ 5 alt-läsningar |
| **Fasning** | läsbaserad cis/trans, ≥ 10 spännande läsningar |

### Artefaktfilter i resistenskallningen

Varje kandidat måste passera samtliga; det sista gäller bara när en granne är länkad. Kontextfiltret verkar på läsningsnivå, före räkningen:

| filter | tröskel | fångar |
|---|---|---|
| Signal/brus | alt / näst största icke-referensbas ≥ 3,0 | positionsbrus |
| Strängbias | minorsträngandel ≥ 0,05 **och** SOR ≤ 3,0 | ensidiga artefakter |
| Medelbaskvalitet, alt | ≥ 14,0 | lågkvalitativa anrop |
| Flankerande kontext | läsningar som avviker ±3 bp från positionen räknas inte, varken som ref eller alt; verkliga alleler undantas (se nedan) | kontextfel, t.ex. K357E-paret c.1068G>A + c.1069A>G (på 0,2–0,4 % av läsningarna → 0,06–0,11 %, inte anropat) |
| Mappningskvalitet | ≥ 1 | multimappning |
| Länkad granne (< 1 %, på ≥ 50 % av alt-läsningarna) | paret: minorsträngandel ≥ 0,05 och SOR ≤ 3,0, där **var och en** ensam räcker för att underkänna; baskvalitet ≥ 0,8 × referensens, på båda baserna. Ett krav faller → REVIEW | basanropsfel i par; K357E-paret faller på båda i alla tio bibliotek |

Strängbias kräver **båda** signalerna: SOR ensamt flaggar äkta varianter på
strängsneda amplikon. För ett länkat par räcker den ena.

Kontextfiltret undantar verkliga alleler: en substitution som provet bär på
≥ 1 %, och en grannposition i panelen vars variant själv är anropad. Under
1 % kan en granne fortfarande vara verklig. En subklon som bär en
panelmutation och en andra ändring inom 3 bp har båda på subklonens
allelfraktion, så mellan 0,2 och 1 % — hela det subklonala intervallet —
slängdes alla alt-läsningar och positionen lästes som vildtyp. Att sänka
gränsen på 1 % fungerar inte: på 0,2 % anropades K357E-felparet som subklonalt
i 2 av 10 bibliotek.

I stället bedöms en granne som minst hälften av variantens läsningar bär ihop
med varianten som en molekyl, och där är kraven skärpta. Ett basanropsfel är
ensidigt och anropat med låg säkerhet; en verklig molekyl är ingetdera. I
spädningsserien hade verkliga alleler 0,88–1,05 av referensens baskvalitet och
artefakter median 0,47. Bara läsningar vars fönster på ±3 bp är ett enda
gapfritt alignerat block räknas för paret, så att en indel eller mjukklippta
baser inte kan se ut som en substitution. Ett par inom samma kodon rapporteras
som kodonet: T315M (ACT>ATG), inte T315I.

Faller exakt ett av de två kraven rapporteras positionen som **REVIEW**. Den
får den allelfraktion den skulle ha haft, märks "for review" i
arbetsboken och körningssammanfattningen och skrivs till VCF:en med
FILTER=REVIEW och utan genotyp. Provet flaggas REVIEW i stället för att
passera som negativt.

I spädningsserien ändrar länkade grannar inget anrop, och ingen position blir
REVIEW. Därför planterades fall in i ett bibliotek utan varianter, med
verkliga fusionsläsningar som behåller sin egen baskvalitet:

| inplanterat | utan länkade grannar | med |
|---|---|---|
| H396R + C>T 2 bp bort, 0,5 % av läsningarna | WILDTYPE (252 alt-läsningar utslängda) | SUBCLONAL 0,44 % |
| samma, 0,25 % | WILDTYPE | SUBCLONAL 0,23 % |
| T315M (ACT>ATG), 0,5 % | WILDTYPE | T315M 0,44 % (kodonhaplotyp) |
| H396R-paret med baskvalitet 15 på båda baserna | WILDTYPE | REVIEW (baskvalitet) |

---

## Begränsningar som bör stå på postern

Att utelämna dem gör postern svagare, inte starkare.

- **Signal/brus-filtret är blint för kontextspecifika fel.** Ett återkommande
  ONT-fel som gynnar en enda substitution vid 1,4 % ger ungefär samma
  signal/brus-kvot som en äkta subklon vid 1,4 %. Filtret separerar dem inte.
- **Tröskeln 0,2 % är ännu inte kalibrerad mot negativa prov.** Den per-positions
  bakgrund som skulle sätta gränsen är mätt men inte inarbetad.
- **Fasningen drar inte av bakgrundsfelet.** Sekvenseringsfel på bara den ena
  positionen ger skenbara enkelmutanta läsningar från vildtypsmolekyler. En ren
  compound-mutation på 1 % med 0,3 % positionsfel klassas därför som
  `COEXISTING (Compound + Polyclonal)` — och på 5 % gör den det med 1,4 % fel.
  Nära detektionsgränsen ska en polyklonal tolkning inte tas för given.
- **Gränserna för länkade grannar är bara prövade på inplanterade läsningar.**
  Spädningsserien innehåller inget verkligt länkat par; 50 % och 0,8 är satta
  från dess artefakter. En REVIEW-position kräver att en människa avgör den.
- **Ingen UMI.** Fraktionerna är rålästräkningar; PCR-duplikat går inte att
  skilja från oberoende molekyler.

---

## Verifiera siffrorna

```bash
# panelens storlek
grep -vc '^#' workflow/resources/bcr_abl/branford_positions_hg19.bed   # 73

# antal regler och jobb för assayen
snakemake -s workflow/Snakefile --configfile <config> -n --quiet       # 43

# transkripttyperna
grep -A 6 'ISOFORMS' workflow/scripts/bcr_abl/bcr_abl_fusion_counter.py
```
