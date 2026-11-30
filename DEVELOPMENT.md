# nagini

`nagini` är en Hydra-Genetics/Snakemake-pipeline för Oxford Nanopore-data.
Den stöder FASTQ, oalignerad BAM och alignad BAM, referensbyggena hg38 och
T2T/hs1, minimap2-alignering, coverage-QC, filtrerade och normaliserade
Mutect2-anrop, Sniffles2, valfri VEP-annotering och en samlad Excelrapport.

Författare: Ola Wallerman — `ola.wallerman@scilifelab.uu.se` — GitHub `olawa`.

## Viktigaste designbeslutet: tre inputvägar

`units.tsv` har en explicit `input_type`:

| `input_type` | Pipelineväg | Realignering? |
| --- | --- | --- |
| `fastq` | minimap2 → sorterad BAM → index | Ja |
| `unmapped_bam` | samtools fastq → minimap2 → sorterad BAM → index | Ja |
| `aligned_bam` | samtools sort → index | Nej, utom med läsfilter |

Utan läsfilter skickas en alignad BAM aldrig till minimap2. Sortering/indexering
är bara normalisering av filen för downstream-regler; den ändrar inte mappingen.
Med läsfilter (eller both ends, nedan) filtreras och alignas den om: en alignad
BAM kan inte filtreras läsning för läsning och behålla sin alignment.

Startscriptet känner igen en alignad BAM given som `unmapped_bam` (MinKNOW:s
`bam_pass` när alignment var påslagen i körningen) och markerar uniten
`bam_aligned: yes`. Den alignas om som vanligt — MinKNOW alignade mot sin egen
referens, genomiskt — men nanostream gör den först olinjerad, så att MinKNOW:s
gamla SA/NM/MD inte följer med in i den nya alignmenten.

### Läsfilter och barcode i båda ändar

Läsfiltret (`read_filter`, nanostream) körs före alignment på alla vägar som
alignar: FASTQ, uBAM, Dorados demux och en `aligned_bam` som alignas om. BAM
skrivs tillbaka olinjerad (`--unaligned`: primärposter, sekvenserad orientering,
inga alignertaggar). Kvaliteten är basecallerns egen överallt: körningens
`sequencing_summary` när uniten har en, annars `qs`-taggen, annars omräknad som
dorado räknar `qs` (från bas 60). MinKNOW:s FASTQ-huvuden saknar `qs`; räknat
över hela läsningen blev Q20 där i praktiken Q24.

`--both-ends` håller bara läsningar med barcoden i båda ändar:

| indata | hur |
| --- | --- |
| `minknow` (POD5) | `dorado demux --barcode-both-ends` |
| en körning MinKNOW redan demultiplexat (`fastq_pass`/`bam_pass`) | urval ur körningens `sequencing_summary`: den tilldelade barcodens poäng fram och bak ≥ `--min-barcode-score` (60) — ingen ny demux |

Startscriptet hittar `sequencing_summary` i MinKNOW-körmappen ovanför varje
barcodekatalog och skriver ett utdrag per barcode till
`input_summary/<barcode>.sequencing_summary.tsv` (kolumnen `sequencing_summary`
i `units.tsv`). Both ends kräver inte att läsfiltret är på; utan det väljs bara
läsningar, utan kvalitets- eller längdgräns.

## Hydra-kommandon som användes

Pipeline-scaffolden skapades med:

```bash
hydra-genetics create-pipeline \
  -n nagini \
  -d "Nanopore pipeline for alignment, QC, small variants and structural variants" \
  -a "Ola Wallerman" \
  -e "ola.wallerman@scilifelab.uu.se" \
  -g olawa \
  --version 0.0.1 \
  --min-snakemake-version 7.8.0 \
  -o nagini
```

Egna regler scaffoldades med Hydra `create-rule` och fylldes sedan med
pipeline-specifik logik:

```bash
hydra-genetics create-rule -c stage_aligned_bam -m nagini \
  -a "Ola Wallerman" -e "ola.wallerman@scilifelab.uu.se"
hydra-genetics create-rule -c sv_summary -m nagini \
  -a "Ola Wallerman" -e "ola.wallerman@scilifelab.uu.se"
```

Kommandona ovan behöver köras från katalogen som innehåller pipelinekatalogen
och med `-o` satt till den katalogen. De är dokumenterade här främst för att
visa hur Hydra scaffoldar en regel; efter scaffolden ska placeholders alltid
ersättas och schema-/dokumentationsfiler uppdateras.

## Indata

Redigera `config/samples.tsv` och `config/units.tsv`. En ONT-rad behöver minst:

```text
sample  type  platform  processing_unit  barcode  input_type  fastq1  fastq2  bam  methylation  run_id  basecalling_model
```

Använd `fastq1` för FASTQ, `bam` för `unmapped_bam`/`aligned_bam`, och sätt
oanvända fält till exempelvis `UNUSED` (inte `NA`, eftersom pandas annars
tolkar det som saknat värde). `barcode` används som teknisk unit-nyckel och
kan vara `NB` om biblioteket inte har en biologisk barcode.

Kolumnen `methylation` dokumenterar om MM/ML-taggar förväntas finnas; den
skapar inte taggar själv. `minimap2_align.extra` skickas vidare verbatim. Den
generella konfigurationen använder `-y -Y --MD`: kommentarer från FASTQ
kopieras, supplementary alignments soft-clippas och MD-taggen skrivs. För
oalignerad BAM försöker `samtools_fastq.extra` föra över `MM,ML` till FASTQ-
kommentarerna. Ändra dessa parametrar när basecaller-/modbaseformatet kräver
det och verifiera alltid MM/ML-taggarna i den färdiga BAM-filen.

`reference_build` i config väljer mellan `references.hg38` och
`references.hs1`. Den checkout-relativa local-configen innehåller placeholders,
medan workstation-configen pekar på den installerade `hs1.fa`-bundlen.

## Site-config och reference registry

Den gemensamma [`config/config.yaml`](config/config.yaml) innehåller pipeline-
logik och Pickett-liknande `{{VARIABLE}}`-placeholders. Miljöberoende värden
ligger i:

* [`config/site_configs/site_config_local.yaml`](config/site_configs/site_config_local.yaml)
  för en checkout-relativ lokal körning;
* [`config/site_configs/site_config_workstation.yaml`](config/site_configs/site_config_workstation.yaml)
  för den delade `/data/references`-mappen på workstation;
* [`config/site_configs/site_config_marvin.yaml`](config/site_configs/site_config_marvin.yaml)
  för Marvin;
* [`config/site_configs/site_config_miarka.yaml`](config/site_configs/site_config_miarka.yaml)
  för Miarka. Referensposterna står tomma tills valet av fasta där är gjort,
  så en körning stoppar med ett tydligt fel i stället för att gissa.

Varje site har också en profil, `profiles/<site>/`, och en resursfil,
`config/resources/resources_<site>.yaml`.

De separata registren
[`config/reference_files/reference_files_local.yaml`](config/reference_files/reference_files_local.yaml),
[`config/reference_files/reference_files_workstation.yaml`](config/reference_files/reference_files_workstation.yaml)
,
[`config/reference_files/reference_files_marvin.yaml`](config/reference_files/reference_files_marvin.yaml)
och
[`config/reference_files/reference_files_miarka.yaml`](config/reference_files/reference_files_miarka.yaml)
beskriver samma referenser med logiskt namn, path, källa och checksumfält.
Registret är en reproducerbar provenance-snapshot; den aktiva Snakemake-
konfigurationen är den körspecifika `config.nagini.yaml` som startscriptet
skriver.

Site-konfigurationen slås ihop med den gemensamma konfigurationen före start.
Relativa paths löses mot pipeline-roten och placeholders expanderas innan
Snakemake validerar configen.

## Vad som produceras

* `alignment/units/`: en alignad BAM per units.tsv-rad, alltså per flowcell och
  barcode. Suffixet namnger inputen den kom från: `.from_ubam`, `.from_fastq`,
  `.from_aligned` eller `.from_dorado`.
* `alignment/merged/`: en sammanslagen, sorterad BAM och `.bai` per sample/type,
  hopslagen från `alignment/units/` med en `@RG` per unit.
* `alignment/target/`: reads som överlappar `reference.design_bed` ±25 kb, för
  target-restricted assays.
* `reads/merged/`: en FASTQ per prov med `merged_fastq: true`.
* `results/`: körningens leveranser, kopierade dit när allt är klart —
  rapporter, VCF:er med index, QC-summeringar och SV/CNV-tabeller. Läsnivådata
  (`alignment/`, `reads/`, per-base-täckning) kopieras medvetet inte, eftersom
  det skulle dubbla körningens diskutrymme; de ligger kvar på sina platser.
  Vad som kopieras styrs av `input:`-fältet i `config/output_files.yaml`.
* `qc/cramino/`: läs-/sekvensmängd och read-statistik.
* `qc/mosdepth/`: whole-genome coverage.
* `qc/mosdepth_bed/`: coverage mot `reference.design_bed`, inklusive per-base BED.
* `cnv_sv/sniffles2_call/`: Sniffles2 VCF, `.tbi` och `.snf`.
* `reports/sv_summary/`: TSV/JSON och separat translocations/BND-tabell.
* `snv_indels/bcftools_concat/`: sammanfogad, ofiltrerad per-kromosom Mutect2-VCF.
* `snv_indels/mutect2_postprocess/`: FilterMutectCalls-resultat,
  filtreringsstatistik, normaliserad VCF och, när aktiverat, VEP-annoterad VCF.
* `reports/{sample}_{type}.nagini_report.xlsx`: översikt, SNV/indel, SV/BND,
  WGS-/target-coverage och Cramino-QC i separata blad.
* `qc/multiqc/`: kombinerad QC-rapport.

VEP aktiveras med `annotate_small_variants_with_vep: true` och kräver att
`vep.vep_cache` pekar på en offline-cache som är kompatibel med den valda
referensen. Sätt `vep.skip: true` under tiden cachen byggs. Om den valda
referensen dessutom har en läsbar, tabix-indexerad `clinvar.vcf.gz` skickas
ClinVar-fälten `CLNSIG`, `CLNREVSTAT` och `CLNDN` som VEP-custom annotation och
visas i Excelrapporten. Excelrapporten använder den VEP-annoterade VCF:en när
grenen är aktiv och annars den filtrerade, normaliserade VCF:en.

En referens kan även ha `tandem_repeats`, som skickas till Sniffles2. En
valfri `cytoband`-fil (UCSC `cytoBand.txt` eller `.gz`) ger cytobandskolumner och
ISCN-liknande notation i SV-sammanfattningen och rapporten. Den äldre
SnpEff-grenen kan fortfarande aktiveras separat med
`annotate_small_variants`; SV-annotering styrs av `annotate_svs`.

## Kör lokalt/offline

Första gången krävs nätverk för att lägga Hydra-moduler och wrappers lokalt:

```bash
cd nagini
./build/vendor_hydra_dependencies.sh
```

Scriptet lägger de pinnade modulerna i `vendor/hydra-genetics/` och
Snakemake-wrappers commit `d3e6a345acb4e03ac0662ade94d9970bb233bdab` i
`vendor/snakemake-wrappers/`. Därefter kan Snakefile och
moduler läsas lokalt. Alla moduler används som de är, på sina uppströmstaggar.

Referenser och containerimages laddas inte automatiskt av pipelinekörningen.
Containrarna följer D10: config pekar på `{{CONTAINER_DIR}}/<sif>`, och
[`containers/manifest.yaml`](containers/manifest.yaml) anger vilken image varje
sif byggs från. `CONTAINER_DIR` sätts per site i `config/site_configs/`
(workstation `/data/containers`, Marvin och Miarka CGU-bibliotekets
containerkatalog, lokalt `vendor/containers` i checkouten). Bygg dem en gång,
med nätverk, med skriptet som följer med nagini (D29):

```bash
pipeline_start_scripts/build_containers.sh --dest /data/containers
```

`--only <sif>` bygger bara den imagen, och en `--dry-run` visar vad som skulle
byggas. Startscriptet stoppar om någon sif som körningen kan använda saknas,
och skriver ut kommandot som bygger just de saknade; en `--dry-run` varnar
bara. DeepSomatic-imagen krävs först när `small_variant_caller: deepsomatic`
är satt, eftersom `auto` aldrig väljer den. Ändras en container i config körs
`tools/gen_container_manifest.py nagini` och `tools/apply_container_dir.py nagini`
om, och båda har en `--check` för CI.

När containers och referensfiler väl finns lokalt är själva DAG-bygget offline.
För en lokal körning:

```bash
WRAPPER_PREFIX="git+file://$(pwd)/vendor/snakemake-wrappers"
snakemake \
  --profile profiles/local \
  --configfile config/config.yaml \
  --wrapper-prefix "${WRAPPER_PREFIX}"
```

För en site-aware körning som samtidigt skapar Hydra-tabeller och sparar alla
konfigurationsfiler i analyskatalogen:

```bash
pipeline_start_scripts/start_nagini.sh \
  --site local \
  --inbox-path /data/run_001 \
  --input-type unmapped_bam \
  --analysis-dir /data/analysis/run_001 \
  --dry-run
```

På Linux-workstationen med den delade referensmappen används i stället
`workstation`-site-configen. Den återanvänder det befintliga GRCh38-minimap2-
indexet och kör första provet utan VEP medan cachen färdigställs:

```bash
pipeline_start_scripts/start_nagini.sh \
  --site workstation \
  --inbox-path /data/run_001 \
  --input-type unmapped_bam \
  --analysis-dir /data/analysis/run_001 \
  --dry-run
```

När `/data/references/vep_cache` är komplett ändras
`annotate_small_variants_with_vep` till `true` och `vep.skip` till `false` i
`config/site_configs/site_config_workstation.yaml` för att aktivera VEP och
ClinVar i samma körning.

Om Ubuntu-installationen saknar Singularity/Apptainer kan samma conda-fallback
användas med `--use-conda` och utan `profiles/local`; containrar är dock den
rekommenderade reproducerbara vägen när de redan är förberedda.

## Marvin

Site-aware launcher (rekommenderad):

```bash
pipeline_start_scripts/start_nagini.sh \
  --site marvin \
  --inbox-path /data/run_001 \
  --input-type unmapped_bam \
  --analysis-dir /projects/wp2/nagini/run_001 \
  --dry-run
```

Detta använder gemensam `config/config.yaml`, Marvin-site-config,
Marvin-reference registry och `profiles/marvin`. Den tidigare sammansatta
`config/config_marvin.yaml` är borttagen: den upprepade modulversioner och
sökvägar som redan finns i lagren ovan, och drev isär från dem. Kontrollera alltid att just ditt Marvinprojekt har rätt bind mounts,
konto och partition innan fullskalig körning.

## Mutect2 på ONT

Mutect2 är med eftersom det uttryckligen efterfrågades och Hydra har en färdig
regel. Denna pipeline använder Hydra-regeln per kromosom, dess BED-split och
Hydras `bcftools_concat`/`tabix`. Per-kromosom-statistik slås därefter ihop med
`MergeMutectStats`, varianterna filtreras med `FilterMutectCalls` och
normaliseras med `bcftools norm`. Mutect2-delen ska ändå betraktas som
experimentell för ONT tills den är validerad mot en ONT-lämplig felmodell,
provtagningsdesign och truth set. Excelrapporten är en teknisk sammanställning,
inte ett kliniskt validerat utlåtande. Sniffles2 är den primära SV-kallaren.

## Kodlayout: skript och tester

Skripten ligger i `workflow/scripts/<område>/` och testerna i `.tests/unit/<område>/`
med samma områdesnamn. Ett skript och dess test hittas alltså genom att byta rot.

| område | innehåll |
|---|---|
| `bcr_abl/` | allt som är specifikt för BCR-ABL1-assayn: Branford-callern (`bcr_abl_branford_caller.py` som ingång; `_panel` ropar varje position, `_haplotypes` löser kodon med två varianter, `_output` skriver tabellerna och VCF:en; `_scan`, `_calls`, `_masks`, `_codons` är räkningen och besluten), phaser, fusionsräkning, exontäckning, figurer, rapporthjälp, och `draw_fusions.r` som `bcr_abl_draw_fusions.*` använder |
| `cnv_sv/` | CNV- och SV-sammanfattningar, CNV-HTML-rapporten, `run_rindels.py`, centromerer ur cytoband |
| `dorado/` | demultiplexering: `dorado_demux_collect.py` och `dorado_demux_summary.py` |
| `report/` | Excelrapporterna: `nagini_report.py` (ingång; `generate_report` läser in, bygger bladen och skriver arbetsboken) med `nagini_report_parse.py` (läser indatafilerna), `nagini_report_overview.py` (radbyggare för Overview-bladet), `nagini_report_xlsx.py` (skriver arbetsboken) och `nagini_report_bcr_abl.py` (BCR-ABL1-bladet och dess del av Overview), samt `nagini_summary_report.py` |
| `common/` | det flera steg delar: `nagini_routing.py` (assay → parametrar), `snakemake_cli.py`, `pad_bed.py` |

Regler som håller layouten hanterbar:

- **Nya assayspecifika skript** får en egen mapp (`workflow/scripts/<assay>/`) med motsvarande
  testmapp. Bara BCR-ABL1 är assayspecifikt idag; resten är generiskt över assays och styrs av
  routingen i `common/nagini_routing.py`.
- **Ett skript importerar syskon i samma mapp med bara modulnamnet** (`from bcr_abl_read_quality
  import ...`). Mappen läggs på `sys.path` av Snakemake, av skriptets egen katalog vid körning
  från prompten och av `.tests/unit/conftest.py` i testerna.
- **Import över mappgräns** görs med en explicit `sys.path.insert` mot syskonmappen i
  `except ImportError`-grenen, som i `report/nagini_report.py` (mot `bcr_abl/`) och i
  `if "snakemake" in globals()`-blocken (mot `common/`). Skriv ingen ny sådan import utan att
  fråga om beroendet verkligen ska gå åt det hållet.
- **Stora skript är delade i moduler men har kvar sin ingång.** `nagini_report.py` och
  `bcr_abl_branford_caller.py` är fortfarande det Snakemake kör (`script:`), med argumenttolkning,
  `snakemake_argv` och `main`. Det som flyttats ut ligger i syskonmoduler (`nagini_report_*`,
  `bcr_abl_branford_*`) och importeras tillbaka under samma namn, så att
  `nagini_summary_report.py` och testerna kan fortsätta skriva `report.write_xlsx` och
  `caller.evaluate_site`. Nya hjälpfunktioner läggs i den modul de hör till. Modulerna importerar
  bara nedåt (`parse` ← `xlsx` ← `bcr_abl`, och `parse` ← `overview`; `codons`/`masks` ← `scan` ←
  `calls` ← `panel` ← `haplotypes`; `output` är fristående), aldrig tillbaka mot ingångsskriptet.
  `generate_report` och callerns `main` är bara ordningen: läs in, räkna, bygg, skriv (rapporten:
  `overview` och `bcr_abl` ger raderna; callern: `CallerRun` i `_panel` bär det som är fast under
  körningen). Siffror och beslut sitter i funktionerna de hör till, inte i `generate_report`/`main`.
- **Filer som skriptet hittar relativt sig själv** räknas från mappen:
  `bcr_abl_annotations.py` hittar `workflow/resources/bcr_abl/` med `parents[2]`.
- En `script:`-sökväg i en regel är `"../scripts/<område>/<fil>.py"`, och i `shell:` är den
  `{workflow.basedir}/scripts/<område>/<fil>`. `workflow/manifest.yaml` listar varje skript med
  fullständig sökväg.
- Testerna hittar skripten via `script_path("<modulnamn>")` i `.tests/unit/nagini_paths.py`, inte
  via sin egen plats.

### `common.smk` är uppdelad

`workflow/rules/common.smk` är bara en lista med `include:`-rader. Koden ligger i
`workflow/rules/common/<del>.smk`, och dokumentationssträngen i `common.smk` säger vad varje del
innehåller. Första halvan följer ämnen (config, samples och units, referenser, routing,
rapportinputs, outputs). Andra halvan har en del per regelfil, med namnet `<regelfil>_inputs.smk`,
och där ligger hjälpfunktionerna som regelfilen anropar.

- **Ordningen på `include:`-raderna är en del av koden.** Delarna delar ett namnrum och körs uppifrån
  och ned, precis som när det var en fil. En del kan vid inläsning bara använda det som delarna
  ovanför har definierat (`config`, `samples`, `units`, routingen). Funktioner kan anropa varandra
  över delarna vid körning.
- **Ny hjälpfunktion:** lägg den i den del som passar. Regler hör inte hemma här utan i
  `workflow/rules/<namn>.smk`.
- **`validate()` räknar sökvägen från filen som anropar den**, därför står det `../../schemas/...` i
  delarna.
- Varje del har Hydras fyra headerrader. Ett test (`test_common_parts_are_included_once_...`) kollar
  att varje del i `common/` är inkluderad exakt en gång.

Enhetstesterna körs med

```bash
.venv/bin/python -m pytest .tests/unit
```

### Facit-tester (golden files)

`test_report_golden.py` och `test_caller_golden.py` kör `generate_report` och Branford-callerns
`main` på små syntetiska indata och jämför *allt* de ger (varje cell i arbetsboken; de tre
filerna, utskrifterna och felet för callern) med sparade kopior i `.tests/unit/golden/`. De är
till för omstruktureringar: koden får flyttas, utdata ska inte ändras. Scenarierna är grenarna som
de vanliga testerna inte når (felvägar, kontignamn som skiljer sig åt, en N i kodonets referens,
sällsynta haplotyper, saknade filer med mera).

- **Ändrar du medvetet en utdata** faller testet med en diff. Läs den, och skapa sedan om kopiorna:
  `UPDATE_GOLDEN=1 .venv/bin/python -m pytest .tests/unit/report/test_report_golden.py
  .tests/unit/bcr_abl/test_caller_golden.py` och granska `git diff .tests/unit/golden` innan du
  committar. Filerna skrivs med en rad per kalkylbladsrad så att diffen visar vilken cell som ändrats.
- **Nytt scenario:** lägg en testfunktion som slutar med `check("<namn>", ...)` och kör med
  `UPDATE_GOLDEN=1`; ett scenario utan facit-fil faller.
- **Gränser:** de täcker syntetiska data, inte en riktig körning. Callern har tre
  skyddssatser som inget scenario kan nå, och värden exakt på tröskelvärden är inte med.

## Verifiering

En liten test-DAG finns under `.tests/integration`. Den kan kontrolleras utan
att starta verktyg:

```bash
snakemake --dry-run \
  -s workflow/Snakefile \
  --configfile .tests/integration/config/config.yaml \
  --cores 1 \
  --wrapper-prefix "git+file://$(pwd)/vendor/snakemake-wrappers"
```

Inputväxeln testas separat med `--config units=.tests/integration/units_aligned.tsv`
respektive `units_unmapped.tsv`. För granskning av hela beroendegrafen finns
`workflow/rulegraph.dot`. Grafen täcker adaptiv sampling, BCR-ABL1 och Dorado-vägen med
Mutect2, DeepVariant och VEP påslagna. Den görs om med

```bash
snakemake --rulegraph -s workflow/Snakefile \
  --configfile .tests/integration/config/config.yaml \
  --config units=<units med assay adaptive, bcr_abl och en dorado_bam-unit> \
           samples=<samples.tsv> small_variant_caller=both \
           annotate_small_variants_with_vep=True "vep={vep_cache: <dir>}" \
           "dorado={input: <dir>, model: hac}" \
  --wrapper-prefix "git+file://$(pwd)/vendor/snakemake-wrappers" > workflow/rulegraph.dot
dot -Tsvg workflow/rulegraph.dot > images/rulegraph.svg   # kräver Graphviz
```

## Startscript och Hydra-input

`pipeline_start_scripts/start_nagini.sh` följer samma mönster som CGU:s
övriga `pipeline_start_scripts`: den tar en inbox, skapar eller återanvänder
`samples.tsv` och `units.tsv` i analyskatalogen, skriver en körspecifik config
och startar Snakemake med vald site-profil.

`--site local`, `--site workstation` och `--site marvin` väljer automatiskt site-config,
reference registry och Snakemake-profil. De kan ersättas individuellt med
`--site-config`, `--reference-files` och `--profile`. `--library-root` kan
anges för att dokumentera en fysisk `cgu/library`-rot i körmetadata medan
library-migreringen fortfarande är valfri.

För ONT-BAM anropas Hydra-Genetics `create-input-files`, som läser metadata ur
BAM-read groups. Scriptet kompletterar därefter tabellen med Naginis
`input_type` och oanvända FASTQ-kolumner. För FASTQ skapas samma Hydra-stil
direkt; ange en regex som fångar sample-namnet om filnamnet inte följer
standardmönstret. Om FASTQ-filerna ligger under `barcodeXX`-mappar och en
barcode-map anges (eller `sample_sheet*.csv/tsv` hittas automatiskt), samlas
alla filer för samma barcode över hela inboxen i en gzip-fil under
`input_fastq/`, och en unit skapas för barcodet.

### Dorado `bam_pass` och barcode-mappning

När Dorado redan har producerat `bam_pass/barcodeXX/*.bam` ska Nagini inte
köra om basecalling eller demultiplexing. Ange i stället en CSV- eller TSV-fil
med minst kolumnerna `barcode` och `sample`; `type` är valfri och använder
`--sample-type` som standard:

```text
barcode,sample,type
barcode01,SAMPLE_A,N
barcode02,SAMPLE_B,N
```

Två valfria kolumner till: `assay` styr vilken analys som körs för just den
barcoden och slår `--assay`, och `dna_number` är laboratoriets identitet för
provet:

```text
barcode,sample,type,assay,dna_number
barcode01,gustaf1,T,adaptive_cnv_sv,DNA2025-1001
barcode02,gustaf2,T,adaptive_cnv_sv,DNA2025-1002
```

`dna_number` hamnar i `samples.tsv` och visas i båda arbetsböckerna — överst i
per-provrapportens metadata och som första kolumn i summaryns översikt, i
PASS Variants och i de staplade SV/CNV-tabellerna. Den namnger däremot
*ingenting* på disk. Det är avsikten: `sample` bygger filnamn, read groups och
VCF-kolumner, så en körning kan levereras under ett riktigt DNA-nummer utan
att en enda fil, header eller index skrivs om. Utan kolumnen står det `N/A`
respektive `-` i rapporterna och ingenting annat ändras.

Starta med:

```bash
pipeline_start_scripts/start_nagini.sh \
  --site workstation \
  --inbox-path /data/run_001/bam_pass \
  --input-type unmapped_bam \
  --barcode-map /data/run_001/barcode_map.csv \
  --analysis-dir /data/analysis/run_001 \
  --dry-run
```

Barcode-ID:n kan anges som `01`, `bc01` eller `barcode01` och normaliseras till
`barcode01`. I Hydra-tabellen används `BC` som tekniskt ONT-barcode och det
ursprungliga Dorado-ID:t sparas i `barcode_name`. Alla BAM-filer under ett barcode blir separata units för samma
sample; Nagini slår ihop dem senare. Ommappade barcode-mappar ger ett fel för
att undvika tyst dataförlust. `unclassified` ignoreras eftersom den inte är en
sample-mappning.

### Flera färdiga Dorado-körningar

En inbox kan innehålla flera run-mappar med till exempel
`fastq_pass/barcode01/*.fastq.gz` och `fastq_fail/barcode01/*.fastq.gz`.
Startscriptet prioriterar befintlig FASTQ framför POD5 vid autodetektering,
även om samma inbox innehåller båda. Standard är att slå ihop både pass- och
fail-FASTQ; använd `--fastq-status pass` om endast pass-läsningar ska tas med.
Alla barcode-mappar som inte finns i mappen ger ett fel, medan mappade barcodes
utan valda FASTQ bara ger en varning. Oanvända `unclassified` och `mixed`
filer blir inte provinput.

Sammanslagningen till `<analysis-dir>/input_fastq/` kopierar alla läsningar, vilket för en
stor körning på en extern disk tar lång tid. Den görs per barcode och parallellt:
`--merge-jobs N` (standard 4) styr hur många barcodes som slås ihop samtidigt. Flera
strömmar hjälper på SSD och när läsningarna måste komprimeras; på en enda snurrande disk kan
1–2 gå snabbare. Förloppet skrivs ut per barcode.

`--dry-run` kopierar ingenting. Sammanslagna filer som inte finns skrivs som tomma
platshållare, eftersom Snakemake kräver att indatafilerna finns för att kunna bygga sin DAG.
Platshållarna är 0 byte, och `samples.tsv`/`units.tsv` återanvänds inte om en sammanslagen
FASTQ saknas eller är tom: nästa körning utan `--dry-run` bygger om tabellerna och slår ihop
på riktigt. En redan sammanslagen fil rörs aldrig av en dry-run. Två barcodes som skulle
slås ihop till samma filnamn (samma provnamn) ger ett fel.

Exempel:

```bash
pipeline_start_scripts/start_nagini.sh \
  --site workstation \
  --inbox-path /data/bcr_abl_dilution_P2_run_folders \
  --analysis-dir /data/analysis/bcr_abl_dilution_P2 \
  --assay bcr_abl --library-type cdna --reference-build hg19 \
  --barcode-map /data/bcr_abl/barcode_map.csv \
  --basecalling-model sup --cores 32 --dry-run
```

Ny basecalling kräver ett explicit `--input-type minknow` tillsammans med
Dorado-inställningarna. Det gör att en katalog med redan producerade FASTQ-filer
inte oavsiktligt använder GPU för en ny basecalling.

### Kvalitetströsklar i BCR-ABL1-läget och omkörning

Under `bcr_abl:` i configen finns trösklarna för Branford-callern (och i förekommande fall fasningen):
`min_base_quality` (12, per bas, påverkar också djupet VAF räknas mot; delas med fasningen),
`min_mean_baseq` (14.0, medelbaskvalitet för alt-läsen), `min_mapq` (1) och `min_read_qs` (0, av).
`min_read_qs` är medelkvaliteten för hela läsningen (qs) och används av både callern och fasningen.
Den läser taggen `qs` och räknar annars om den ur baskvaliteterna med samma formel som
`read_filter`. Läsningar som `read_filter.min_qv` redan tagit bort före alignment kommer inte tillbaka,
så `min_read_qs` kan bara vara strängare.

En ändring av någon av dem kör bara om callern, fasningen och rapporterna ("Params have changed"),
inte alignmenten. Att pröva ett lägre qs än `read_filter.min_qv` kräver däremot omalignering.

### MinKNOW/POD5, demultiplexering och alignment

MinKNOW-input basecallas utan referens och Dorado demultiplexerar därefter till
en explicit, oalignerad BAM per `barcode_name`. `--demux-output-format` styr om
BAM, FASTQ eller båda behålls; FASTQ är standard och används direkt av
minimap2. `samtools fastq -T MM,ML` skriver modifieringstaggar i
FASTQ-kommentaren och minimap2 `-y` för tillbaka dem till den alignade BAM-filen.
Flaggan `-Y` behålls också, men den styr soft-clipping av supplementära
alignment och är inte i sig det som bevarar modifieringarna.

Barcode-BAM:en är en deklarerad Snakemake-output och alignas först i nästa
regel. `--dorado-aligner minimap2` är standard; `dorado` kan väljas som
alternativ. Båda vägarna avslutas med samma RG-hantering, koordinatsortering och
indexering innan BAM-filer från flera units slås ihop per sample och typ.
Dorado körs med `--emit-summary`; filen exponeras med det stabila namnet
`basecalling/dorado_demux/demux_summary.tsv` oberoende av Dorados eget filnamn.

Exempel:

```bash
# Oalignerad ONT-BAM; metadata läses från BAM-headern
pipeline_start_scripts/start_nagini.sh \
  --inbox-path /data/run_001 \
  --input-type unmapped_bam \
  --analysis-dir /data/analysis/run_001

# FASTQ; sample fångas från filnamnets första del före underscore
pipeline_start_scripts/start_nagini.sh \
  --inbox-path /data/fastq \
  --input-type fastq \
  --sample-regex '^(?P<sample>[^_]+)_' \
  --analysis-dir /data/analysis/run_001

# Bara kontrollera DAG:en
pipeline_start_scripts/start_nagini.sh \
  --inbox-path /data/run_001 \
  --input-type unmapped_bam \
  --dry-run
```

`--input-type aligned_bam` behåller befintlig mapping; `unmapped_bam` gör
realignering; `fastq` kör minimap2-alignering. Befintliga tabeller återanvänds
om inte `--force-inputs` anges. Scriptet skriver `config.nagini.yaml`,
`site_config.yaml`, `reference_files.yaml` och `run_metadata.yaml` i
analyskatalogen, så att en körning kan granskas eller startas om utan att
förlita sig på den aktuella arbetskatalogen.
