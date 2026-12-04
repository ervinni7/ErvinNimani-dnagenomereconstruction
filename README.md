
Projekt në lëndën **Dizajn dhe Analizë të Algoritmeve**: rindërtimi i një sekuence ADN-je të panjohur nga një
bashkësi e madhe *reads* të shkurtra, të parenditura dhe me gabime, me qasjen
**Overlap–Layout–Consensus** dhe **DFS / Backtracking** në grafin e mbivendosjeve.

Rezultati kryesor: ADN-ja mitokondriale reale e njeriut (16.569 bp) rindërtohet nga 3.602
reads me gabime **pa asnjë gabim**, me të 10 mutacionet e gjetura saktë, për ≈ 40 sekonda
dhe ≈ 52 MiB RAM. Te gjenomi i E. coli rindërtimi mbetet pa gabime deri në 230.000 baza
(50.000 reads); më tej e kufizojnë përsëritjet më të gjata se reads.

## Si ekzekutohet

Kërkohet Python 3.11 ose më i ri.
Programi pyet sa reads të simulojë (Enter = numri i rekomanduar, mbulim 25×), e rindërton
ADN-në, shtyp raportin në terminal dhe shkruan rezultatet te dosja `results/`.

| Komanda | Çfarë bën |
|---|---|
| `python genome.py` | Simulon reads nga mtADN reale e njeriut dhe e rindërton |
| `python genome.py --num-reads 3602 --seed 3` | Pa pyetje, me një seed tjetër |

Parametrat kryesorë (vlera e parazgjedhur): `--k` (11), `--min-overlap` (42),
`--max-overlap-error` (0,09), `--max-candidates` (8), `--error-rate` (0,01),
`--indel-rate` (0,0015), `--duplicate-rate` (0,05), `--coverage-variation` (0,2),
`--read-length` (115), `--length-spread` (15), `--seed` (7), `--output` (`results`).
`python genome.py -h` i shpjegon të gjithë.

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
| 4. Mbivendosja | *Edit distance* me brez (*banded DP*) rreth zhvendosjes së votuar | `approximate_overlap` | O(L·b) për çift |
| 5. Grafi | Nyje = read (në dy drejtimet), lidhje e drejtuar me peshë | `Edge`, `build_overlap_graph` | ≤ 4 lidhje për nyje |
| 6. Rindërtimi | **DFS + backtracking + krasitje** | `dfs_backtracking` | O(V + E) |
| 7. Konsensusi | Përputhje lokale me brez + votim i peshuar me cilësinë Phred | `local_alignment`, `polish` | O(n·L·b) |
| 8. Variantet | Needleman–Wunsch me brez që dyfishohet (rezultat i saktë) | `align`, `find_variants` | O(G·b) |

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

**Krasitja:** brenda një kërkimi çdo read vizitohet vetëm një herë (koha mbetet lineare dhe
rruga nuk kalon dy herë nëpër një zonë të përsëritur). Kërkimet nisin nga reads me më pak lidhje
hyrëse (së pari ato pa asnjë); një read rivizitohet nga një kërkim tjetër vetëm nëse arrihet me
rrugë qartësisht më të gjatë. `max_steps` garanton që kërkimi mbaron gjithmonë.

Në ekzekutimin e parazgjedhur (mtADN, 3.602 reads) DFS-ja provon 801 pika fillimi, bën 11.713
thirrje, 10.912 kthime mbrapa dhe 35.805 krasitje, has 27 rrugë pa dalje dhe zgjedh një rrugë
prej 893 reads, e gjitha për 0,1 sekonda.

### Korrigjimi i gabimeve dhe mutacionet

Çdo read përputhet me *backbone*-in dhe votat e bazave peshohen me cilësinë e tyre: gabimet
e leximit (të rralla dhe me cilësi të ulët) humbin votimin, ndërsa mutacionet e vërteta
(të pranishme në të gjitha reads e asaj zone) mbeten. Një shtim ose fshirje pranohet vetëm
me shumicën e reads që kalojnë mbi atë pozicion dhe me të paktën 2 reads. Pastaj ADN-ja e
rindërtuar krahasohet me referencën (Needleman–Wunsch) dhe raportohen SNP, shtime (INS) dhe
fshirje (DEL).

## Rezultatet

Ekzekutimi i parazgjedhur (`python genome.py`: mtADN, 3.602 reads) zgjat ≈ 30–40 sekonda
(deri në 1 minutë kur laptopi është i zënë), përdor ≈ 52 MiB RAM dhe e rindërton ADN-në pa
asnjë gabim (edit distance 0), me të 10 mutacionet e gjetura saktë (precision dhe recall 100%).
Nga 46,6 milionë krahasime të mundshme të reads, indeksi i k-merëve lë vetëm 27.370 (0,06%).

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
| `detected_variants.json` | SNP, INS dhe DEL të gjetura ndaj referencës |
| `report.json` | Të gjitha metrikat e raportit |

### Eksperimentet

Tabelat më poshtë krijohen me `python experiments.py` (zgjat disa orë; skedarët CSV dhe
`experiments.md` ruhen te `results/experiments/`). Çdo provë ekzekutohet si proces më vete,
në një laptop Intel Core i5-1135G7 (4 bërthama, 24 GB RAM), Windows 11, Python 3.13.

- **Koha** — vetëm rindërtimi (pastrimi, grafi, DFS, konsensusi), pa simulimin dhe vlerësimin.
  Laptopi ishte në përdorim gjatë matjeve, prandaj koha ndryshon nga një ekzekutim në tjetrin:
  prova me 20.000 reads zgjati 314 s gjatë eksperimenteve dhe ≈ 167 s në një ekzekutim tjetër.
- **Memoria** — RAM-i maksimal i procesit (RSS, me `psutil`). Matjet u bënë para ngjeshjes së
  indeksit (çdo hyrje një numër i vetëm); versioni aktual përdor më pak RAM (te 20.000 reads
  158 MiB në vend të 189 MiB; indeksi te 200.000 reads 669 MiB në vend të 991 MiB), ndërsa
  të gjitha rezultatet e tjera janë identike.
- **ADN e rindërtuar** — sa përqind e 21-merëve të ADN-së së vërtetë gjenden në rindërtim.
- **Saktësia** — 1 − edit distance / gjatësia, kundrejt ADN-së së vërtetë (me mutacionet).
- **Mutacione** — sa nga 10 mutacionet e mbjella u gjetën saktë (lloji, pozicioni dhe bazat).

#### 1. Shkallëzueshmëria (E. coli K-12, mbulim 25×)

Numri i reads dhe gjatësia e ADN-së rriten bashkë, që mbulimi të mbetet 25×.

| Reads | ADN (bp) | Koha (s) | Memoria (MiB) | Çifte kandidate | Krahasime DP | Krahasime të shmangura | ADN e rindërtuar | Saktësia | Mutacione |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 1.000 | 4.600 | 18,5 | 35,7 | 30.109 | 7.528 | 99,789% | 100% | 100% | 10/10 |
| 2.000 | 9.200 | 36,2 | 44,5 | 69.670 | 15.220 | 99,895% | 100% | 100% | 10/10 |
| 5.000 | 23.000 | 109,1 | 69,1 | 189.090 | 38.004 | 99,958% | 100% | 100% | 10/10 |
| 10.000 | 46.000 | 210,5 | 110,2 | 498.853 | 76.007 | 99,979% | 100% | 100% | 10/10 |
| 20.000 | 92.000 | 313,9 | 188,7 | 1.475.988 | 152.483 | 99,989% | 100% | 100% | 10/10 |
| 50.000 | 230.000 | 823,4 | 414,5 | 6.633.878 | 381.000 | 99,996% | 100% | 100% | 10/10 |
| 100.000 | 460.000 | 1.248,0 | 778,6 | 22.746.070 | 762.443 | 99,998% | 56,3% | – | – |
| 200.000 | 920.000 | ≈ 3.071 \* | 1.447,5 | 85.566.081 | 1.524.785 | 99,999% | 44,7% | – | – |

\* Koha aktive. Koha e matur ishte 6.295 s, por prej tyre laptopi qe 54 minuta (3.224 s) në
gjumë (*Modern Standby*, sipas regjistrave të Windows) dhe programi ishte i ndalur; pa to mbeten
≈ 3.071 s (51 min). Kjo është ≈ 2,5 herë koha e 100.000 reads, në përputhje me punën e
algoritmit: krahasimet DP u dyfishuan dhe çiftet kandidate u rritën 3,8 herë. Prova e parë
(12.322 s) u bë me bateri ≈ 7% dhe nuk është e krahasueshme.

- **Saktësia:** deri në 50.000 reads (230.000 baza) ADN-ja rindërtohet pa asnjë gabim dhe
  gjenden të 10 mutacionet. Te 100.000 dhe 200.000 reads rindërtimi është i paplotë për shkak të
  përsëritjeve të gjata të E. coli (shih [Kufizimet](#kufizimet)); atëherë edit distance dhe
  mutacionet nuk llogariten.
- **Krahasimet DP rriten linearisht** (≈ 7,6 për read), sepse për çdo read krahasohen me DP
  vetëm kandidatët me më shumë vota. Pa indeksin e k-merëve do të krahasohej çdo read me çdo
  read në të dy drejtimet: 144,6 miliardë krahasime për 200.000 reads, në vend të 1,5 milionëve.
- **Memoria rritet linearisht:** ≈ 7–8 KiB për read, kryesisht për indeksin e k-merëve.
- **Koha** rritet afërsisht linearisht: 12–22 ms për read nga 1.000 deri në 200.000 reads.
  Ndërtimi i grafit zë 82–92% të saj, ndërsa DFS/backtracking më pak se 1% (19 s edhe te
  200.000 reads).
- **Çiftet kandidate rriten më shpejt se reads:** nga 16 për çdo read të orientuar (1.000
  reads) në 225 (200.000 reads), edhe pse mbulimi është i njëjtë. Me k = 11 ka vetëm
  4¹¹ ≈ 4,2 milionë k-merë të ndryshëm, kështu që në ADN të gjata shumë k-merë përputhen
  rastësisht. Votimi i hedh këta kandidatë, por numërimi i votave rritet me n·G.

#### 2. Madhësia e k-merit dhe mbivendosja minimale (mtADN, 25×)

| k | Mbivendosja min. | Koha (s) | Çifte kandidate | Krahasime DP | Saktësia | Mutacione |
|---:|---:|---:|---:|---:|---:|:---:|
| 9 | 30 | 78,1 | 525.066 | 27.401 | 100% | 10/10 |
| 9 | 42 | 77,9 | 484.089 | 27.412 | 100% | 10/10 |
| 9 | 60 | 67,7 | 399.564 | 27.889 | 100% | 10/10 |
| 11 | 30 | 60,7 | 144.708 | 27.360 | 100% | 10/10 |
| **11** | **42** | 61,3 | 126.452 | 27.370 | 100% | 10/10 |
| 11 | 60 | 61,2 | 96.887 | 27.583 | 100% | 10/10 |
| 15 | 30 | 65,6 | 115.392 | 27.283 | 100% | 10/10 |
| 15 | 42 | 63,7 | 99.734 | 27.289 | 100% | 10/10 |
| 15 | 60 | 65,5 | 74.378 | 27.430 | 100% | 10/10 |

Të 9 kombinimet e rindërtojnë mtADN-në pa gabim (memoria 55–58 MiB në të gjitha). k = 9 krijon
≈ 4 herë më shumë çifte kandidate (përputhje të rastësishme), prandaj është më i ngadalshëm.
Një k ose mbivendosje më e madhe i ul kandidatët, por kërkon pjesë më të gjata pa gabime: një
k-mer është pa gabim me probabilitet (1 − e)ᵏ, ku e është shkalla e gabimeve. Vlerat e
parazgjedhura (k = 11, mbivendosja 42, me të zeza) janë kompromis ndërmjet tyre. Te mtADN
(16,6 kb) k-ja nuk ndikon në kohë, por te gjenomet e gjata po: shih [Kufizimet](#kufizimet), pika 3.

#### 3. Shkalla e gabimeve të leximit (mtADN, 25×)

| Gabime leximi | Koha (s) | Krahasime DP | Reads të përdorura | Saktësia | Edit distance | Mutacione |
|---:|---:|---:|---:|---:|---:|:---:|
| 0,5% | 64,4 | 27.524 | 100% | 100% | 0 | 10/10 |
| 1% | 60,5 | 27.370 | 100% | 100% | 0 | 10/10 |
| 2% | 60,2 | 27.649 | 100% | 100% | 0 | 10/10 |
| 3% | 62,4 | 29.611 | 100% | 100% | 0 | 10/10 |
| 4% | 67,3 | 34.355 | 99,53% | 100% | 0 | 10/10 |
| 5% | 78,7 | 41.846 | 98,2% | 99,988% | 2 | 10/10 + 2 të rreme |

Deri në 4% gabime ADN-ja rindërtohet pa asnjë gabim. Me 5% mbeten 2 gabime në 16.568 baza, që
raportohen si 2 variante të rreme (precision 83%, recall 100%). Me më shumë gabime, më pak
kandidatë e kalojnë kontrollin e mbivendosjes, prandaj rriten krahasimet DP.

#### 4. Mbulimi (mtADN)

| Mbulimi | Reads | Koha (s) | Reads të përdorura | ADN e rindërtuar | Saktësia | Mutacione |
|---:|---:|---:|---:|---:|---:|:---:|
| 5× | 720 | 5,5 | 12,1% | 9,2% | 9,3% | – |
| 10× | 1.441 | 20,1 | 47,8% | 50,1% | 50,4% | 5/10 |
| 15× | 2.161 | 36,3 | 100% | 100% | 100% | 10/10 |
| 20× | 2.881 | 51,6 | 100% | 100% | 100% | 10/10 |
| 25× | 3.602 | 66,3 | 100% | 100% | 100% | 10/10 |
| 30× | 4.322 | 83,1 | 100% | 100% | 100% | 10/10 |

Me mbulim 5× dhe 10× ka zona pa reads ose me mbivendosje shumë të shkurtra, kështu që DFS-ja
kthen vetëm pjesën më të gjatë të lidhur (te 10×: gjysmën e ADN-së dhe 5 mutacionet që bien në
të). Nga 15× e lart rindërtimi është i plotë. Programi rekomandon 25×, sepse mbulimi ndryshon
±20% sipas zonave.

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

   Ky është kufizim i njohur i Overlap–Layout–Consensus me reads të shkurtra. Zgjidhet me reads
   më të gjata se përsëritjet (p.sh. > 1,5 kb), me *paired-end reads* ose duke e ndarë rezultatin
   në disa *contig*-ë te degëzimet e paqarta, siç bëjnë asemblerat e njohur (miniasm, Canu) me
   *unitigs*.
2. **Mbulimi i ulët.** Nën ≈ 15× ka zona pa reads; programi kthen vetëm pjesën më të gjatë të
   lidhur, jo disa *contig*-ë.
3. **k-merët e rastësishëm.** Me k = 11, në ADN prej qindra mijëra bazash shumica e çifteve
   kandidate janë përputhje të rastësishme, prandaj votimi ngadalësohet. Për gjenome më të mëdha
   rekomandohet `--k 14` ose `--k 15`: me k = 14 te 200.000 reads kandidatët bien nga ≈ 220 në
   ≈ 20 për read dhe ndërtimi i grafit zgjat rreth gjysmën (te 20.000 reads koha bie nga ≈ 167 s
   në ≈ 119 s), me të njëjtin rezultat dhe ≈ 35% më shumë memorie për indeksin (669 → 904 MiB
   te 200.000 reads).
4. **Shpejtësia.** Programi është Python i thjeshtë, pa paralelizëm: 100.000 reads zgjasin
   ≈ 20 minuta dhe 200.000 reads ≈ 50 minuta, kryesisht për ndërtimin e grafit. Asemblerat
   profesionalë (minimap2 + miniasm, Canu, Flye) janë në C/C++ dhe shumë herë më të shpejtë.
5. **ADN rrethore.** mtADN dhe gjenomi i E. coli janë rrethorë, por rindërtohen si sekuencë
   lineare; simulimi nuk krijon reads që kalojnë nga fundi në fillim.
6. **Variantet.** Programi supozon një kopje të vetme të ADN-së (si te mtADN dhe bakteret): nëse
   reads vijnë nga një përzierje (p.sh. heteroplazmi), raportohet vetëm varianti i shumicës. Në
   baza të përsëritura (p.sh. `AAAA`) pozicioni i një shtimi/fshirjeje nuk është unik, prandaj
   mutacionet e pritura standardizohen me të njëjtën përputhje si ato të gjetura. Edit distance
   dhe variantet llogariten vetëm kur rindërtimi i ngjan mjaftueshëm referencës (tabela DP deri
   në 300 milionë qeliza).

## Skedarët

| Skedari | Përmbajtja |
|---|---|
| `genome.py` | Programi kryesor (simulimi, rindërtimi, raporti) |
| `experiments.py` | Eksperimentet e shkallëzueshmërisë, parametrave, gabimeve dhe mbulimit |
| `mtADN_njeriut.fasta`, `ecoli_K12_1200kb.fasta` | Gjenomet reale (NCBI) |
| `.gitignore` | Përjashton `results/` dhe skedarët e përkohshëm të Python-it |
| `results/` | Krijohet nga programi (shih [Raporti dhe skedarët e rezultateve](#raporti-dhe-skedarët-e-rezultateve)) |
