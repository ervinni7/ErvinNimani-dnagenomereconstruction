# Rindërtimi i ADN-së nga reads me gabime

Projekt në lëndën **Dizajn dhe Analizë të Algoritmeve**: rindërtimi i një sekuence ADN-je të panjohur nga një
bashkësi e madhe *reads* të shkurtra, të parenditura dhe me gabime, me qasjen
**Overlap–Layout–Consensus** dhe **DFS / Backtracking** në grafin e mbivendosjeve.

Rezultati kryesor: ADN-ja mitokondriale reale e njeriut (16.569 bp) rindërtohet nga 3.602
reads me gabime **pa asnjë gabim**, me të 10 mutacionet e gjetura saktë, për ≈ 11 sekonda
dhe ≈ 52 MiB RAM. Te gjenomi i E. coli rindërtimi mbetet pa gabime deri në 230.000 baza
(50.000 reads); më tej e kufizojnë përsëritjet: testi i përsëritjeve tregon se ato deri në
50 bp zgjidhen pa gabim, ndërsa nga 100 bp, sa gjatësia e reads, jo.

## Si ekzekutohet

Kërkohet Python 3.11 ose më i ri.

```bash
python genome.py
```

Programi pyet sa reads të simulojë (Enter = numri i rekomanduar, mbulim 25×), e rindërton
ADN-në, shtyp raportin në terminal dhe shkruan rezultatet te dosja `results/`.

| Komanda | Çfarë bën |
|---|---|
| `python genome.py` | Simulon reads nga mtADN reale e njeriut dhe e rindërton |
| `python genome.py --num-reads 3602 --seed 3` | Pa pyetje, me një seed tjetër |
| `python genome.py --genome ecoli_K12_1200kb.fasta --genome-length 92000 --num-reads 20000` | Gjenom tjetër / madhësi tjetër |
| `python genome.py --reads reads.fastq --reference ref.fasta --truth truth.fasta` | Reads nga skedari (FASTA ose FASTQ); referenca dhe truth janë opsionale |
| `python genome.py --json` | Raporti si JSON |
| `python experiments.py` | Të gjitha eksperimentet (shih më poshtë) |
| `python experiments.py --only scalability --sizes 1000,5000,20000` | Vetëm një eksperiment, me madhësi të zgjedhura |
| `python experiments.py --only repeats` | Vetëm testi i përsëritjeve (18 prova, rreth 5 minuta) |

Parametrat kryesorë (vlera e parazgjedhur): `--k` (11), `--min-overlap` (42),
`--max-overlap-error` (0,09), `--max-candidates` (8), `--error-rate` (0,01),
`--indel-rate` (0,0015), `--duplicate-rate` (0,05), `--coverage-variation` (0,2),
`--read-length` (115), `--length-spread` (15), `--seed` (7), `--output` (`results`).
`python genome.py -h` i shpjegon të gjithë. Vlerat pa kuptim refuzohen me mesazh gabimi:
`--k` duhet të jetë të paktën 8, `--min-overlap` dhe `--max-candidates` të paktën 1,
`--max-overlap-error` nga 0 deri nën 0,5 dhe `--genome-length` të paktën 250.

## Të dhënat

- `mtADN_njeriut.fasta` — ADN mitokondriale e njeriut, NCBI **NC_012920.1** (16.569 bp).
  Shkronja `N` në pozicionin 3107 hiqet: nuk është bazë e vërtetë, por vend bosh numërimi.
- `ecoli_K12_1200kb.fasta` — 1.200.000 bazat e para të *Escherichia coli* K-12 MG1655,
  NCBI **NC_000913.3** (për testin e shkallëzueshmërisë).

Gjenomi është **real**; simulohen vetëm mutacionet dhe leximi (sekuencimi):

- 10 mutacione biologjike (8 SNP, 1 shtim, 1 fshirje) → kjo është mostra ("truth");
- gabime leximi: zëvendësime (1%), shtime/fshirje (0,15%), me cilësi **Phred** për çdo
  bazë (skedari `reads.fastq`; bazat e gabuara kanë zakonisht cilësi të ulët);
- reads me gjatësi të ndryshme (100–130 baza), mbulim i ndryshëm sipas zonave (±20% për
  çdo 1.000 baza), 5% reads të dyfishuara dhe gjysma në drejtimin e kundërt (reverse complement).

Algoritmi i rindërtimit merr vetëm reads (sekuencën dhe cilësinë), jo pozicionet e tyre dhe
jo mostrën; ato përdoren vetëm për vlerësimin në fund.

## Algoritmi

*n* = numri i reads, *L* = gjatësia e read-it, *c* = mbulimi, *b* = gjerësia e brezit,
*G* = gjatësia e gjenomit.

| Hapi | Algoritmi | Funksioni | Kompleksiteti |
|---|---|---|---|
| 1. Pastrimi | Heqja e reads identike (dyfishimeve) me *hash set* | `remove_duplicates` | O(n·L) |
| 2. Indeksimi | *k-mer hashing* (indeks i kundërt); ruhet çdo i 4-ti k-mer, çdo hyrje si një numër i vetëm | `build_overlap_graph` | O(n·L) |
| 3. Kandidatët | Votim i k-merëve të përbashkët sipas zhvendosjes | `build_overlap_graph` | O(n·L·c) në vend të O(n²) |
| 4. Mbivendosja | Së pari distanca Hamming te zhvendosja e votuar (vetëm zëvendësime); *edit distance* me brez (*banded DP*) vetëm kur ajo nuk mjafton | `hamming_overlap`, `approximate_overlap` | O(L), ose O(L·b) për çift me DP |
| 5. Grafi | Nyje = read (në dy drejtimet), lidhje e drejtuar me peshë | `Edge`, `build_overlap_graph` | ≤ 4 lidhje për nyje |
| 6. Rindërtimi | **DFS + backtracking + krasitje** | `dfs_backtracking` | O(V + E) |
| 7. Konsensusi | Përputhje lokale me brez + votim i peshuar me cilësinë Phred | `local_alignment`, `polish` | O(n·L·b) |
| 8. Variantet | Kontroll i shpejtë i plotësisë dhe i rendit të pjesëve (k-merë unikë), pastaj Needleman–Wunsch me brez që dyfishohet (rezultat i saktë) | `same_order`, `align`, `find_variants` | O(G), pastaj O(G·b) |

**Pesha e lidhjes** = gjatësia e mbivendosjes × ngjashmëria²⁰ (+ pak për votat e k-merëve):
çdo gabim në mbivendosje "kushton" rreth 20 baza, prandaj mbivendosjet e rreme në zonat e
përsëritura, që kanë më shumë gabime, provohen më vonë. Raporti tregon edhe cilësinë mesatare
të mbivendosjeve: ≈ 98,2% për të gjitha lidhjet e grafit (dy reads me nga 1% gabime) dhe
≈ 99,4% për lidhjet e zgjedhura në rrugën e rindërtimit.

### DFS / Backtracking

Rindërtimi është problem rruge në graf (si rruga Hamiltoniane): kërkojmë rrugën që jep
sekuencën më të gjatë pa përdorur të njëjtin read dy herë.

1. **Zgjedhja** — nga read-i aktual provojmë me radhë reads që e vazhdojnë (më të mirat të parat).
2. **Thellësia** — vazhdojmë rekursivisht derisa rruga të mos zgjatet më; e krahasojmë me më të mirën.
3. **Kthimi mbrapa** — heqim read-in e fundit dhe provojmë alternativën tjetër. Kështu, një
   zgjedhje që të çon në rrugë pa dalje nuk e ndal rindërtimin.

**Krasitja:** brenda një kërkimi çdo read vizitohet vetëm një herë, prandaj koha mbetet
lineare. Kërkimet nisin nga reads me më pak lidhje hyrëse (së pari ato pa asnjë); një read
rivizitohet nga një kërkim tjetër vetëm nëse arrihet me rrugë qartësisht më të gjatë.
`max_steps` garanton që kërkimi mbaron gjithmonë. Rruga nuk e përdor të njëjtin read dy herë,
por me mbulim të lartë ka reads të tjera për të njëjtën zonë: kur një përsëritje ≥ 100 bp e
lidh fundin e një zone me fillimin e saj, rruga mund ta përshkojë zonën dy herë, sepse kështu
del më e gjatë (shih testin e përsëritjeve, tabela 5).

Në ekzekutimin e parazgjedhur (mtADN, 3.602 reads) DFS-ja provon 801 pika fillimi, bën 11.713
thirrje, 10.912 kthime mbrapa dhe 35.805 krasitje, has 27 rrugë pa dalje dhe zgjedh një rrugë
prej 893 reads, e gjitha për ≈ 0,05 sekonda.

### Korrigjimi i gabimeve dhe mutacionet

Çdo read përputhet me *backbone*-in dhe votat e bazave peshohen me cilësinë e tyre: gabimet
e leximit (të rralla dhe me cilësi të ulët) humbin votimin, ndërsa mutacionet e vërteta
(të pranishme në të gjitha reads e asaj zone) mbeten. Një shtim ose fshirje pranohet vetëm
me shumicën e reads që kalojnë mbi atë pozicion dhe me të paktën 2 reads. Skajet e
*backbone*-it vijnë nga një read i vetëm (i pari dhe i fundit i rrugës), prandaj një gabim
leximi aty mund të lërë 1–3 baza të tepërta: një read që fillon ose mbaron deri në 3 baza larg
skajit voton që bazat jashtë tij të hiqen, dhe ato hiqen kur këto vota janë më shumë se reads
që i mbështesin.

Pastaj ADN-ja e rindërtuar krahasohet me referencën (Needleman–Wunsch) dhe raportohen SNP,
shtime (INS) dhe fshirje (DEL). Krahasimi bazë për bazë bëhet vetëm kur rindërtimi është i
plotë (gjatësia ndryshon deri në 50 baza nga referenca) dhe `same_order` vërteton me k-merë
unikë se pjesët e tij janë në të njëjtin rend si te referenca. Përndryshe rindërtimi raportohet
si «I PAPLOTË» ose «I GABUAR» dhe edit distance e mutacionet nuk llogariten: pjesa që mungon do
të dilte si qindra variante të rreme, dhe krahasimi do të zgjaste nga disa minuta deri në disa orë.

## Rezultatet

Ekzekutimi i parazgjedhur (`python genome.py`: mtADN, 3.602 reads) zgjat ≈ 11 sekonda
(më shumë kur laptopi është i zënë), përdor ≈ 52 MiB RAM dhe e rindërton ADN-në pa asnjë
gabim (edit distance 0), me të 10 mutacionet e gjetura saktë (precision dhe recall 100%).
Nga 46,6 milionë krahasime të mundshme të reads, indeksi i k-merëve lë vetëm 27.369 (0,06%),
dhe prej tyre vetëm 10.381 (38%) kanë nevojë për programim dinamik; të tjerat zgjidhen me
distancën Hamming te zhvendosja e votuar.

Rezultati nuk varet nga seed-i i simulimit: me 16 seeds të ndryshme (`--seed 1` deri
`--seed 16`) mtADN rindërtohet çdo herë pa asnjë gabim dhe me 10/10 mutacione. E njëjta gjë
del në 200 simulime me 3.000 bazat e para të mtADN-së (`--genome-length 3000 --num-reads 652`,
seeds 1–200) dhe në 24 simulime me 9.200 baza të E. coli (2.000 reads, seeds 1–24).

### Raporti dhe skedarët e rezultateve

Raporti në terminal ka 6 pjesë: rezultati i rindërtimit (gjatësia, saktësia, edit distance),
overlaps dhe grafi (çifte kandidate, krahasime DP, krahasime të shmangura, cilësia e
mbivendosjeve), DFS/backtracking (thirrje, kthime mbrapa, krasitje), mutacionet (precision,
recall), performanca (koha sipas fazave, memoria maksimale) dhe skedarët. Te `results/` ruhen:

| Skedari | Përmbajtja |
|---|---|
| `reads.fastq` | Reads e simuluara me cilësi Phred (hyrja e algoritmit) |
| `reference.fasta`, `true_sample.fasta` | Gjenomi real dhe mostra me mutacione (vetëm për vlerësim) |
| `planted_mutations.json`, `expected_mutations.json` | Mutacionet e mbjella dhe forma e tyre e standardizuar |
| `reconstructed.fasta` | ADN-ja e rindërtuar |
| `detected_variants.json` | SNP, INS dhe DEL të gjetura ndaj referencës (nuk krijohet kur rindërtimi është i paplotë ose i gabuar) |
| `report.json` | Të gjitha metrikat e raportit |

### Eksperimentet

Tabelat më poshtë krijohen me `python experiments.py` (zgjat rreth 45 minuta; skedarët CSV dhe
`experiments.md` ruhen te `results/experiments/`; me `--only`, tabela e një eksperimenti ruhet
te `experiments_<emri>.md`). Çdo provë ekzekutohet si proces më vete,
në një laptop Intel Core i5-1135G7 (4 bërthama, 24 GB RAM), Windows 11, Python 3.13.
Të gjitha tabelat janë matur me versionin përfundimtar të programit, në një ekzekutim të vetëm
të `experiments.py`, me laptopin në prizë dhe pa punë të tjera.

- **Koha** — vetëm rindërtimi (pastrimi, grafi, DFS, konsensusi), pa simulimin dhe vlerësimin.
  Edhe në laptop të lirë koha ndryshon pak nga një ekzekutim në tjetrin: e njëjta provë (mtADN,
  25×, 1% gabime) zgjati 10,7 s, 11,0 s dhe 14,3 s në tabelat 2, 4 dhe 3. Kur laptopi është i
  zënë me punë të tjera, koha del 2–3 herë më e gjatë.
- **Memoria** — RAM-i maksimal i procesit (RSS, me `psutil`), bashkë me interpretuesin e Python-it.
- **ADN e rindërtuar** — sa përqind e 21-merëve të ADN-së së vërtetë gjenden në rindërtim.
- **Saktësia** — 1 − edit distance / gjatësia, kundrejt ADN-së së vërtetë (me mutacionet).
- **Mutacione** — sa nga 10 mutacionet e mbjella u gjetën saktë (lloji, pozicioni dhe bazat).
- **Pjesët në rend** — a vijnë pjesët e rindërtimit në të njëjtin rend si te ADN-ja e vërtetë
  (`same_order`).
- Shenja **–** te saktësia dhe mutacionet do të thotë se rindërtimi është i paplotë (më shumë
  se 50 baza më i shkurtër ose më i gjatë se ADN-ja e vërtetë) ose i gabuar (pjesë në rend të
  gabuar); atëherë krahasimi bazë për bazë nuk bëhet.

#### 1. Shkallëzueshmëria (E. coli K-12, mbulim 25×)

Numri i reads dhe gjatësia e ADN-së rriten bashkë, që mbulimi të mbetet 25×.

| Reads | ADN (bp) | Koha (s) | Memoria (MiB) | Çifte kandidate | Krahasime alignment | Krahasime të shmangura | ADN e rindërtuar | Saktësia | Mutacione |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 1.000 | 4.600 | 3,0 | 34,6 | 30.109 | 7.528 | 99,789% | 100% | 100% | 10/10 |
| 2.000 | 9.200 | 8,5 | 41,8 | 69.670 | 15.220 | 99,895% | 100% | 100% | 10/10 |
| 5.000 | 23.000 | 21,3 | 61,2 | 189.090 | 38.004 | 99,958% | 100% | 100% | 10/10 |
| 10.000 | 46.000 | 37,8 | 93,6 | 498.853 | 76.007 | 99,979% | 100% | 100% | 10/10 |
| 20.000 | 92.000 | 72,6 | 158,4 | 1.475.988 | 152.483 | 99,989% | 100% | 100% | 10/10 |
| 50.000 | 230.000 | 201,8 | 344,9 | 6.633.878 | 380.996 | 99,996% | 100% | 100% | 10/10 |
| 100.000 | 460.000 | 448,0 | 637,2 | 22.746.070 | 762.439 | 99,998% | 56,3% | – | – |
| 200.000 | 920.000 | 1.177,2 | 1.178,9 | 85.566.081 | 1.524.776 | 99,999% | 44,7% | – | – |

- **Saktësia:** deri në 50.000 reads (230.000 baza) ADN-ja rindërtohet pa asnjë gabim dhe
  gjenden të 10 mutacionet. Te 100.000 dhe 200.000 reads rindërtimi është i paplotë për shkak të
  përsëritjeve të gjata të E. coli (shih [Kufizimet](#kufizimet)); atëherë edit distance dhe
  mutacionet nuk llogariten.
- **Krahasimet alignment rriten linearisht** (≈ 7,6 për read), sepse për çdo read krahasohen
  në detaje vetëm kandidatët me më shumë vota. Pa indeksin e k-merëve do të krahasohej çdo read me çdo
  read në të dy drejtimet: 144,6 miliardë krahasime për 200.000 reads, në vend të 1,5 milionëve.
- **Memoria rritet linearisht:** ≈ 6–7 KiB për read te provat e mëdha, kryesisht për indeksin
  e k-merëve (te provat e vogla peshon më shumë vetë interpretuesi i Python-it, ≈ 30 MiB).
- **Koha** rritet afërsisht linearisht deri në 100.000 reads (3–4,5 ms për read) dhe pak më
  shpejt te 200.000 reads (5,9 ms për read; 2,6 herë koha e 100.000 reads), për shkak të çifteve
  kandidate (pika tjetër). Ndërtimi i grafit zë 73–84% të kohës, konsensusi 15–25% dhe
  DFS/backtracking më pak se 3% (14 s edhe te 200.000 reads).
- **Çiftet kandidate rriten më shpejt se reads:** nga 16 për çdo read të orientuar (1.000
  reads) në 225 (200.000 reads), edhe pse mbulimi është i njëjtë. Me k = 11 ka vetëm
  4¹¹ ≈ 4,2 milionë k-merë të ndryshëm, kështu që në ADN të gjata shumë k-merë përputhen
  rastësisht. Votimi i hedh këta kandidatë, por numërimi i votave rritet me n·G.

#### 2. Madhësia e k-merit dhe mbivendosja minimale (mtADN, 25×)

| k | Mbivendosja min. | Koha (s) | Çifte kandidate | Krahasime alignment | Saktësia | Mutacione |
|---:|---:|---:|---:|---:|---:|:---:|
| 9 | 30 | 14,9 | 525.066 | 27.400 | 100% | 10/10 |
| 9 | 42 | 13,4 | 484.089 | 27.411 | 100% | 10/10 |
| 9 | 60 | 14,6 | 399.564 | 27.888 | 100% | 10/10 |
| 11 | 30 | 13,0 | 144.708 | 27.359 | 100% | 10/10 |
| **11** | **42** | 10,7 | 126.452 | 27.369 | 100% | 10/10 |
| 11 | 60 | 11,2 | 96.887 | 27.582 | 100% | 10/10 |
| 15 | 30 | 11,0 | 115.392 | 27.282 | 100% | 10/10 |
| 15 | 42 | 10,6 | 99.734 | 27.288 | 100% | 10/10 |
| 15 | 60 | 10,9 | 74.378 | 27.429 | 100% | 10/10 |

Të 9 kombinimet e rindërtojnë mtADN-në pa gabim (memoria 50–53 MiB në të gjitha). k = 9 krijon
≈ 4 herë më shumë çifte kandidate (përputhje të rastësishme), prandaj është më i ngadalshëm
(13–15 s, kundrejt ≈ 11 s në shumicën e provave me k = 11 dhe k = 15). Një k ose mbivendosje
më e madhe i ul kandidatët, por kërkon pjesë më të gjata pa gabime: një k-mer është pa gabim
me probabilitet (1 − e)ᵏ, ku e është shkalla e gabimeve. Vlerat e parazgjedhura (k = 11,
mbivendosja 42, me të zeza) janë kompromis ndërmjet tyre. Te mtADN (16,6 kb) k = 11 dhe k = 15
janë njësoj të shpejtë, por te gjenomet e gjata jo: shih [Kufizimet](#kufizimet), pika 3.

#### 3. Shkalla e gabimeve të leximit (mtADN, 25×)

| Gabime leximi | Koha (s) | Krahasime alignment | Reads të përdorura | Saktësia | Edit distance | Mutacione |
|---:|---:|---:|---:|---:|---:|:---:|
| 0,5% | 10,4 | 27.524 | 100% | 100% | 0 | 10/10 |
| 1% | 14,3 | 27.369 | 100% | 100% | 0 | 10/10 |
| 2% | 15,3 | 27.649 | 100% | 100% | 0 | 10/10 |
| 3% | 21,5 | 29.611 | 100% | 100% | 0 | 10/10 |
| 4% | 22,4 | 34.355 | 99,53% | 100% | 0 | 10/10 |
| 5% | 24,8 | 41.846 | 98,2% | 99,988% | 2 | 10/10 + 2 të rreme |

Deri në 4% gabime ADN-ja rindërtohet pa asnjë gabim. Me 5% mbeten 2 gabime në 16.568 baza, që
raportohen si 2 variante të rreme (precision 83%, recall 100%). Me më shumë gabime, më pak
kandidatë e kalojnë kontrollin e mbivendosjes dhe rruga e shpejtë Hamming mjafton më rrallë:
krahasimet me programim dinamik rriten nga 6.844 (0,5% gabime) në 41.183 (5%), prandaj koha
dyfishohet.

#### 4. Mbulimi (mtADN)

| Mbulimi | Reads | Koha (s) | Reads të përdorura | ADN e rindërtuar | Saktësia | Mutacione |
|---:|---:|---:|---:|---:|---:|:---:|
| 5× | 720 | 1,3 | 12,1% | 9,2% | – | – |
| 10× | 1.441 | 4,8 | 47,8% | 50,1% | – | – |
| 15× | 2.161 | 6,2 | 100% | 100% | 100% | 10/10 |
| 20× | 2.881 | 10,7 | 100% | 100% | 100% | 10/10 |
| 25× | 3.602 | 11,0 | 100% | 100% | 100% | 10/10 |
| 30× | 4.322 | 15,9 | 100% | 100% | 100% | 10/10 |

Me mbulim 5× dhe 10× ka zona pa reads ose me mbivendosje shumë të shkurtra, kështu që DFS-ja
kthen vetëm pjesën më të gjatë të lidhur (1.543 dhe 8.344 baza, pra 9% dhe 50% e ADN-së). Një
rindërtim i tillë raportohet si «I PAPLOTË» dhe nuk krahasohet bazë për bazë me ADN-në e
vërtetë, prandaj saktësia dhe mutacionet nuk jepen. Nga 15× e lart rindërtimi është i plotë.
Programi rekomandon 25×, sepse mbulimi ndryshon ±20% sipas zonave.

#### 5. Përsëritjet (mtADN me 3 kopje, 25×)

Pjesa e mtADN-së me gjatësi R që fillon te baza 2.000 kopjohet edhe te bazat 8.000 dhe 13.000,
pra ADN-ja ka tri kopje identike të saj. Mutacionet dhe reads (100–130 bp) simulohen si
zakonisht. Çdo gjatësi provohet me 3 seeds (7, 8, 9); R = 0 është prova e kontrollit pa
përsëritje. Rezultatet e çdo prove veç e veç janë te `results/experiments/experiments_repeats.md`.

| Përsëritja | Prova pa gabime | Pjesët në rend | Gjatësia e rindërtuar (bp) | ADN e vërtetë (bp) | ADN e rindërtuar | Mutacione |
|---:|:---:|:---:|---:|---:|---:|:---:|
| 0 (kontrolli) | 3/3 | 3/3 | 16.568 | 16.568 | 100% | 10/10 në çdo provë |
| 50 bp | 3/3 | 3/3 | 16.668 | 16.668 | 100% | 10/10 në çdo provë |
| 100 bp | 0/3 | 0/3 | 18.414–19.931 | 16.768 | 66,8–88,1% | – |
| 200 bp | 0/3 | 0/3 | 17.514–20.138 | 16.968 | 67,1–88,2% | – |
| 500 bp | 0/3 | 0/3 | 15.610–17.372 | 17.568 | 60,1–88,7% | – |
| 1.000 bp | 0/3 | 0/3 | 12.595–17.818 | 18.568 | 42,8–70,0% | – |

Përsëritjet deri në 50 bp zgjidhen pa asnjë gabim: reads prej 100–130 bp e kalojnë gjithë
kopjen dhe e lidhin me pjesët unike në të dy anët. Nga 100 bp e lart rindërtimi është i gabuar
në të 12 provat, edhe pse disa reads e kalojnë ende një përsëritje prej 100 bp: lidhjet e rreme
ndërmjet kopjeve janë po aq të mira sa të vërtetat, dhe DFS-ja, që kërkon rrugën më të gjatë,
i përdor për ta zgjatur rrugën. Shembull (100 bp, seed 7): rindërtimi fillon te 7,9 kb, e
përshkon zonën 8,1–13,1 kb dy herë me reads të ndryshme, pastaj vazhdon me 2,1–8,0 kb dhe
13,2–16,8 kb, ndërsa 2 kb e para mungojnë; rezultati del 3.163 baza më i gjatë se ADN-ja.
Prandaj «ADN e rindërtuar» mbetet 43–89%, por pjesët nuk janë në rendin e duhur dhe saktësia
nuk llogaritet. Kontrolli `same_order` i dallon këto raste për një të dhjetën e sekondës; para tij,
krahasimi bazë për bazë i një rindërtimi të tillë zgjaste deri në 2 orë.

## Kufizimet

1. **Përsëritjet më të gjata se reads.** Kur e njëjta pjesë e ADN-së shfaqet në disa vende, një
   read prej 100–130 bp brenda saj nuk tregon se cilës kopje i përket. Përsëritjet e shkurtra
   zgjidhen: elementet REP të E. coli (≈ 35 bp, qindra kopje) nuk shkaktojnë asnjë gabim deri në
   230.000 baza, falë peshës së lidhjeve (ngjashmëria²⁰) dhe krasitjes së DFS-së. Por 920.000
   bazat e para të E. coli kanë 17 përsëritje ≥ 200 bp; 12 prej tyre janë elemente IS
   (*insertion sequences*) prej 769–1.345 bp, p.sh. 4 kopje të IS1 (≈ 770 bp) te 19,8, 257,9,
   279,2 dhe 290,6 kb. DFS-ja mund të hyjë në një kopje dhe të dalë nga një tjetër:
   - me 100.000 reads (460 kb) rindërtimi ka 262 kb në 3 copa të bashkuara në rend të gabuar te
     kopjet e IS1 (p.sh. pas IS1 te 290,6 kb vazhdon menjëherë pas IS1 te 20,6 kb) dhe përmban
     56% të ADN-së;
   - me 200.000 reads (920 kb) rindërtimi ka 734 kb në 9 copa, disa në drejtimin e kundërt; nga
     8 bashkimet e gabuara, 4 janë te kopjet e elementeve IS dhe 4 te përsëritje më të shkurtra.
     Rindërtimi përmban 80% të ADN-së (në të dy drejtimet), por vetëm 44,7% në drejtimin e duhur.

   Testi i përsëritjeve (tabela 5) e mat kufirin në mënyrë të kontrolluar: me 3 kopje identike
   në mtADN, përsëritjet deri në 50 bp zgjidhen në çdo provë, ndërsa nga 100 bp, sa gjatësia e
   reads, rindërtimi del i gabuar në të gjitha provat. DFS-ja kërkon rrugën më të gjatë, prandaj
   një kalim nga një kopje te tjetra që e përshkon një zonë dy herë i duket më i mirë.

   Ky është kufizim i njohur i Overlap–Layout–Consensus me reads të shkurtra. Zgjidhet me reads
   më të gjata se përsëritjet (p.sh. > 1,5 kb), me *paired-end reads* ose duke e ndarë rezultatin
   në disa *contig*-ë te degëzimet e paqarta, siç bëjnë asemblerat e njohur (miniasm, Canu) me
   *unitigs*.
2. **Mbulimi i ulët.** Nën ≈ 15× ka zona pa reads; programi kthen vetëm pjesën më të gjatë të
   lidhur, jo disa *contig*-ë. Një rindërtim i tillë raportohet si «I PAPLOTË»: tregohet sa
   përqind e ADN-së u rindërtua, por edit distance dhe mutacionet nuk llogariten.
3. **k-merët e rastësishëm.** Me k = 11, në ADN prej qindra mijëra bazash shumica e çifteve
   kandidate janë përputhje të rastësishme, prandaj votimi ngadalësohet. Për gjenome më të mëdha
   rekomandohet `--k 14` ose `--k 15`. Me k = 14 te 200.000 reads çiftet kandidate bien nga
   ≈ 225 në ≈ 21 për read të orientuar, ndërtimi i grafit zgjat sa gjysma (985 s → 497 s) dhe
   gjithë rindërtimi 679 s në vend të 1.177 s, me ≈ 21% më shumë memorie (1.179 → 1.430 MiB),
   sepse indeksi ka më shumë k-merë të ndryshëm. Te 20.000 reads fitimi është më i vogël
   (72,6 s → 63,9 s). Rezultati mbetet i njëjtë: 20.000 reads rindërtohen pa asnjë gabim me të
   dyja vlerat, ndërsa te 200.000 reads rindërtimi mbetet i paplotë (44,7% e ADN-së), sepse aty
   e kufizojnë përsëritjet (pika 1), jo k-merët.
4. **Shpejtësia.** Programi është Python i thjeshtë, pa paralelizëm: 100.000 reads zgjasin
   ≈ 7,5 minuta dhe 200.000 reads ≈ 20 minuta, kryesisht për ndërtimin e grafit. Asemblerat
   profesionalë (minimap2 + miniasm, Canu, Flye) janë në C/C++ dhe shumë herë më të shpejtë.
5. **ADN rrethore.** mtADN dhe gjenomi i E. coli janë rrethorë, por rindërtohen si sekuencë
   lineare; simulimi nuk krijon reads që kalojnë nga fundi në fillim.
6. **Variantet.** Programi supozon një kopje të vetme të ADN-së (si te mtADN dhe bakteret): nëse
   reads vijnë nga një përzierje (p.sh. heteroplazmi), raportohet vetëm varianti i shumicës. Në
   baza të përsëritura (p.sh. `AAAA`) pozicioni i një shtimi/fshirjeje nuk është unik, prandaj
   mutacionet e pritura standardizohen me të njëjtën përputhje si ato të gjetura. Edit distance
   dhe variantet llogariten vetëm kur rindërtimi është i plotë (gjatësia deri në 50 baza ndryshe
   nga referenca), pjesët e tij janë në rendin e duhur dhe tabela DP ka deri në 300 milionë
   qeliza (gjenome deri në ≈ 4,6 milionë baza). Prandaj nuk raportohen variante strukturore më të
   gjata se 50 baza, dhe variantet raportohen vetëm kur rindërtimi e mbulon gjithë referencën.
7. **Skajet.** Bazat e para dhe të fundit të rindërtimit mbështeten nga pak reads. Simulimi shton
   5 reads në çdo skaj, që ADN-ja të rindërtohet deri te baza e fundit; te të dhënat reale pa
   reads të tilla, rindërtimi fillon te read-i i parë dhe mbaron te read-i i fundit i rrugës, dhe
   1–3 bazat e skajit që i ka vetëm një read mund të hiqen nga rregulli i skajeve.

## Skedarët

| Skedari | Përmbajtja |
|---|---|
| `genome.py` | Programi kryesor (simulimi, rindërtimi, raporti) |
| `experiments.py` | Eksperimentet e shkallëzueshmërisë, parametrave, gabimeve, mbulimit dhe përsëritjeve |
| `mtADN_njeriut.fasta`, `ecoli_K12_1200kb.fasta` | Gjenomet reale (NCBI) |
| `requirements.txt` | Libraria `psutil` për matjen e memories |
| `.gitignore` | Përjashton skedarët e përkohshëm të Python-it |
| `results/` | Rezultatet e ekzekutimit të parazgjedhur dhe tabelat e eksperimenteve (shih [Raporti dhe skedarët e rezultateve](#raporti-dhe-skedarët-e-rezultateve)) |
