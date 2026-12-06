
from __future__ import annotations
from collections import Counter, defaultdict
from dataclasses import dataclass
import argparse
import json
import random
import statistics
import sys
import time
import os
import threading
from pathlib import Path

DNA = 'ACGT'
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
# Gjenomi real fillestar: ADN mitokondriale e njeriut (NCBI NC_012920.1, 16.569 bp).
# Skedari FASTA duhet të jetë në të njëjtën dosje me këtë program.
DEFAULT_GENOME = Path(__file__).resolve().parent / 'mtADN_njeriut.fasta'
# Mbulimi i rekomanduar: sa herë lexohet mesatarisht çdo bazë e gjenomit.
RECOMMENDED_COVERAGE = 25
# Cilësia (Phred) që u jepet bazave kur reads vijnë pa cilësi (skedar FASTA).
DEFAULT_QUALITY = 30
# Rindërtimi krahasohet bazë për bazë me ADN-në e vërtetë ose me referencën vetëm kur është
# i plotë: gjatësia e tij mund të ndryshojë prej tyre më së shumti kaq baza.
MAX_DIFFERENCE = 50
# Kufijtë e hyrjes. Gjenomi i simulimit duhet të ketë vend për mutacionet (larg skajeve dhe
# larg njëri-tjetrit). k-merët shumë të shkurtër përputhen rastësisht me pothuajse çdo read:
# indeksi nuk do të filtronte asgjë dhe ndërtimi i grafit do të zgjaste jashtëzakonisht shumë.
MIN_GENOME = 250
MIN_K = 8


def reverse_complement(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


def write_fasta(path: Path, records):
    with path.open('w') as f:
        for name, seq in records:
            f.write(f'>{name}\n')
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + '\n')


def write_fastq(path: Path, records):
    """Shkruan reads në FASTQ: @emri, sekuenca, '+', cilësia e bazave (Phred + 33)."""
    with path.open('w') as f:
        for name, seq, quality in records:
            f.write(f'@{name}\n{seq}\n+\n{quality}\n')


def read_fasta(path: Path):
    records = []
    title, parts = None, []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if title is not None:
                records.append((title, ''.join(parts).upper()))
            title, parts = line[1:], []
        elif title is not None:
            parts.append(line)
        else:
            raise ValueError('FASTA must start with a >header')
    if title is not None:
        records.append((title, ''.join(parts).upper()))
    if not records or any(not s or set(s) - set(DNA) for _, s in records):
        raise ValueError('Need non-empty DNA reads containing only A,C,G,T')
    return records


def read_reads(path: Path):
    """Lexon reads nga FASTA ose FASTQ dhe kthen listën e (sekuenca, cilësia).
    FASTQ ka cilësi (Phred) për çdo bazë; te FASTA cilësia mungon (None)."""
    text = path.read_text()
    if not text.lstrip().startswith('@'):
        return [(seq, None) for _, seq in read_fasta(path)]
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if len(lines) % 4 != 0:
        raise ValueError('FASTQ must have exactly 4 lines per read')
    reads = []
    for i in range(0, len(lines), 4):
        seq, quality = lines[i + 1].upper(), lines[i + 3]
        if (not lines[i].startswith('@') or not lines[i + 2].startswith('+')
                or not seq or len(seq) != len(quality) or set(seq) - set(DNA)):
            raise ValueError(f'Invalid FASTQ record at line {i + 1}')
        reads.append((seq, quality))
    return reads


def read_genome(path: Path):
    """Lexon gjenomin real nga skedari FASTA (merret vetëm rekordi i parë).
    Mbahen vetëm bazat A, C, G, T; shkronjat e tjera (p.sh. 'N') hiqen dhe numërohen.
    Te NC_012920.1 ka vetëm një 'N' (pozicioni 3107): ajo nuk është bazë e vërtetë,
    por vend bosh që ruan numërimin historik të referencës mitokondriale."""
    name = None
    bases = []
    removed = 0
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if name is not None:
                break  # mjafton rekordi i parë
            name = line[1:].strip()
        elif name is None:
            raise ValueError('FASTA must start with a >header')
        else:
            for base in line.upper():
                if base in DNA:
                    bases.append(base)
                else:
                    removed += 1
    genome = ''.join(bases)
    if not genome:
        raise ValueError(f'No A/C/G/T bases found in {path}')
    return name, genome, removed


def add_read_errors(fragment, rng, error_rate, indel_rate):
    """Shton gabime leximi në një copë ADN dhe i jep çdo baze një cilësi Phred.
    Si te sekuenatorët e vërtetë, bazat e gabuara zakonisht kanë cilësi të ulët (3-20),
    ndërsa bazat e sakta cilësi të lartë (15-40). Kthen (sekuenca, cilësia si tekst)."""
    bases = []
    quality = []
    for base in fragment:
        r = rng.random()
        if r < indel_rate / 2:  # fshirje e shkaktuar nga gabimi i leximit
            continue
        if r < indel_rate:      # shtim i shkaktuar nga gabimi i leximit
            bases.append(rng.choice(DNA))
            quality.append(chr(rng.randint(3, 20) + 33))
        if rng.random() < error_rate:
            bases.append(rng.choice([b for b in DNA if b != base]))
            quality.append(chr(rng.randint(3, 20) + 33))
        else:
            bases.append(base)
            quality.append(chr(rng.randint(15, 40) + 33))
    return ''.join(bases), ''.join(quality)


def simulate(reference, n_reads=3600, read_length=115, error_rate=.01,
             indel_rate=.0015, seed=7, length_spread=15, duplicate_rate=.05,
             coverage_variation=.2):
    """Merr gjenomin REAL si referencë, i vendos disa mutacione (kjo është mostra)
    dhe pastaj krijon reads nga mostra, si te një sekuencim i vërtetë:
      - gabime leximi (zëvendësime, shtime, fshirje) dhe cilësi Phred për çdo bazë,
      - gjatësi të ndryshme të reads (read_length ± length_spread),
      - mbulim të ndryshëm sipas zonave (coverage_variation),
      - reads të dyfishuara (duplicate_rate) dhe reads në drejtimin e kundërt.
    Pozicionet e vërteta dhe ADN-ja e mostrës nuk i jepen algoritmit të rindërtimit."""
    rng = random.Random(seed)
    genome_length = len(reference)
    # Mutacionet biologjike (8 SNP, 1 shtim dhe 1 fshirje) dallohen nga
    # gabimet e leximit. Pozicionet mbahen larg për teste të qarta.
    sites = []
    possible = list(range(60, genome_length - 60))
    rng.shuffle(possible)
    for pos in possible:
        if all(abs(pos-other) > 25 for other in sites):
            sites.append(pos)
        if len(sites) == min(10, max(3, genome_length // 140)):
            break
    if len(sites) < 3:  # nuk ndodh kur gjenomi ka të paktën MIN_GENOME baza
        raise ValueError(f'Genome must have at least {MIN_GENOME} bases')
    ins_pos, del_pos = sites[:2]
    snp_positions = set(sites[2:])
    true_variants = []
    sample_chars = []
    inserted = rng.choice([b for b in DNA if b != reference[ins_pos] and b != reference[ins_pos + 1]])
    for i, old in enumerate(reference):
        if i == del_pos:
            true_variants.append({'type':'DEL', 'position':i+1, 'ref':old, 'alt':'-'})
            continue
        base = old
        if i in snp_positions:
            base = rng.choice([b for b in DNA if b != old])
            true_variants.append({'type':'SNP', 'position':i+1, 'ref':old, 'alt':base})
        sample_chars.append(base)
        if i == ins_pos:
            sample_chars.append(inserted)
            true_variants.append({'type':'INS', 'position':i+2, 'ref':'-', 'alt':inserted})
    sample = ''.join(sample_chars)
    true_variants.sort(key=lambda v:v['position'])
    if len(sample) <= read_length + length_spread:
        raise ValueError('Read length must be shorter than genome length')
    # Mbulim i ndryshëm: ADN-ja ndahet në blloqe 1000 bazash dhe çdo blloku i jepet
    # një peshë midis (1 - coverage_variation) dhe (1 + coverage_variation).
    block = 1000
    blocks = list(range(0, len(sample), block))
    weights = [1 + rng.uniform(-coverage_variation, coverage_variation) for _ in blocks]
    # Sigurojmë mbulim në të dy skajet (deri në 5 reads për skaj), që ADN-ja të
    # rindërtohet plotësisht dhe edhe bazat e skajeve të kenë shumicë të qartë votash.
    edge_reads = max(1, min(5, n_reads // 4))
    records = []
    for ix in range(n_reads):
        name = f'read_{ix+1:06d}'
        if ix >= 2 * edge_reads and rng.random() < duplicate_rate:
            # Read i dyfishuar (p.sh. nga PCR): kopje e saktë e një read-i të mëparshëm.
            copy_name, seq, quality = rng.choice(records)
            records.append((name, seq, quality))
            continue
        length = rng.randint(read_length - length_spread, read_length + length_spread)
        max_start = len(sample) - length
        if ix < edge_reads:
            start = 0
        elif ix < 2 * edge_reads:
            start = max_start
        else:
            while True:  # zgjedhim një bllok sipas peshës dhe një pozicion brenda tij
                block_start = rng.choices(blocks, weights)[0]
                start = rng.randint(block_start, block_start + block - 1)
                if start <= max_start:
                    break
        seq, quality = add_read_errors(sample[start:start + length], rng, error_rate, indel_rate)
        if rng.random() < .5:
            seq, quality = reverse_complement(seq), quality[::-1]
        records.append((name, seq, quality))
    rng.shuffle(records)
    return sample, records, true_variants


@dataclass(frozen=True, slots=True)  # slots=True: pa fjalor për çdo objekt, më pak memorie
class Edge:
    src: int  # ID e orientimit: 2 * indeksi_i_read + (0 përpara / 1 mbrapsht)
    dst: int
    shift: int  # pozicioni ku fillon read-i i dytë në raport me të parin
    target_consumed: int  # pjesa fillestare e read-it B që mbulohet nga mbivendosja
    overlap: int
    identity: float
    votes: int

    @property
    def score(self):
        # Eksponenti i madh: çdo gabim në mbivendosje "kushton" rreth 20 baza mbivendosje.
        # Në zonat e përsëritura, mbivendosjet e rreme kanë zakonisht pak më shumë gabime
        # se ato të vërteta, prandaj DFS-ja i provon më vonë.
        return self.overlap * (self.identity ** 20) + min(self.votes, 10) * .3


def oriented_reads(reads):
    return [s for seq in reads for s in (seq, reverse_complement(seq))]


def remove_duplicates(reads):
    """Heq reads identike (p.sh. dyfishime nga PCR) dhe kthen (reads unike, sa u hoqën).
    Një read dhe komplementi i tij i kundërt konsiderohen i njëjti read."""
    seen = set()
    unique = []
    for seq, quality in reads:
        rc = reverse_complement(seq)
        key = seq if seq < rc else rc
        if key in seen:
            continue
        seen.add(key)
        unique.append((seq, quality))
    return unique, len(reads) - len(unique)


def hamming_overlap(a: str, b: str, shift: int, min_overlap: int, max_mismatch=.025):
    """Rruga e shpejtë para programimit dinamik: provon mbivendosjen pikërisht te zhvendosja
    e votuar nga k-merët, pa shtime/fshirje, duke numëruar vetëm bazat e ndryshme (distanca
    Hamming). Shumica e mbivendosjeve kanë vetëm zëvendësime, prandaj për to kjo mjafton dhe
    është shumë herë më e shpejtë se programimi dinamik. Pranohet vetëm kur ndryshimet janë
    shumë pak (më së shumti pjesa `max_mismatch` e mbivendosjes) dhe 3 bazat e fundit
    përputhen (një shtim ose fshirje afër fundit do t'i prishte); rastet e tjera i lihen
    programimit dinamik.
    Kthen (zhvendosja, baza të përdorura nga B, mbivendosja, ngjashmëria) ose None."""
    overlap = len(a) - shift
    if shift < 3 or overlap < min_overlap or len(b) - overlap < 3:
        return None
    tail_a = a[shift:]
    head_b = b[:overlap]
    if tail_a[-3:] != head_b[-3:]:
        return None
    allowed = max_mismatch * overlap
    mismatches = 0
    for ca, cb in zip(tail_a, head_b):
        if ca != cb:
            mismatches += 1
            if mismatches > allowed:
                return None
    return shift, overlap, overlap, 1 - mismatches / overlap


def approximate_overlap(a: str, b: str, estimated_shift: int,
                        min_overlap: int, max_error: float, padding=7, band=10):
    """Gjen mbivendosjen e përafërt me programim dinamik (edit distance).
    Fillimi i A dhe fundi i B mund të mbeten jashtë përputhjes pa penalizim.
    Votat e k-merëve tregojnë afërsisht ku fillon mbivendosja (diagonalja e pritur),
    prandaj llogarisim vetëm qelizat në një brez ±band rreth saj (banded DP).
    Qelizat larg diagonales nuk japin mbivendosje të pranueshme, kështu që rezultati
    praktikisht nuk ndryshon, por llogaritja bëhet disa herë më e shpejtë.
    Kthen (zhvendosja, baza të përdorura nga B, mbivendosja, ngjashmëria) ose None."""
    astart = max(0, estimated_shift - padding)
    x = a[astart:]
    # Read-i B duhet të vazhdojë përtej A; kontrollojmë vetëm pjesën që mund të mbivendoset.
    approx = len(a) - estimated_shift
    y = b[:min(len(b), approx + padding * 2 + 4)]
    if len(x) < min_overlap or len(y) < min_overlap:
        return None
    big = len(x) + len(y) + 1           # "pafundësi": më e madhe se çdo kosto e mundshme
    diagonal = estimated_shift - astart  # B pritet të fillojë te rreshti `diagonal` i x
    # Te dp[i][j], start[i][j] ruan fillimin e pjesës fundore të A që përputhet.
    prev = list(range(len(y) + 1))
    prev_start = [0] * (len(y) + 1)
    for i in range(1, len(x) + 1):
        curr = [big] * (len(y) + 1)
        curr_start = [0] * (len(y) + 1)
        curr[0] = 0                     # fillimi i A nuk penalizohet
        curr_start[0] = i
        ca = x[i - 1]
        low = max(1, i - diagonal - band)
        high = min(len(y), i - diagonal + band)
        for j in range(low, high + 1):
            # Zgjedhim veprimin më të lirë: përputhje/zëvendësim, shtim ose fshirje.
            cost = prev[j - 1] + (ca != y[j - 1])
            start = prev_start[j - 1]
            if prev[j] + 1 < cost:
                cost = prev[j] + 1
                start = prev_start[j]
            if curr[j - 1] + 1 < cost:
                cost = curr[j - 1] + 1
                start = curr_start[j - 1]
            curr[j] = cost
            curr_start[j] = start
        prev, prev_start = curr, curr_start
    best = None
    for j in range(min_overlap, len(y) + 1):
        if prev[j] >= big:  # qelizë jashtë brezit
            continue
        shift = astart + prev_start[j]
        left_ov = len(a) - shift
        if left_ov < min_overlap or shift < 3:
            continue
        if abs(shift - estimated_shift) > padding + 2:
            continue
        if len(b) - j < 3:  # read-i i dytë duhet të zgjatet në të djathtë
            continue
        overlap = min(left_ov, j)
        identity = 1 - prev[j] / max(left_ov, j)
        if identity < 1 - max_error:
            continue
        rank = (overlap * identity ** 6, identity, overlap)
        if best is None or rank > best[0]:
            best = (rank, shift, j, overlap, identity)
    return best[1:] if best else None


def build_overlap_graph(sequences, k=11, min_overlap=42, max_error=.09,
                        max_candidates=8, max_edges=4, stride=4):
    """Indekson k-merët e reads në të dy orientimet (k-mer hashing, indeks i kundërt).
    Në indeks ruhet vetëm çdo i `stride`-ti k-mer i çdo read-i; kërkimi bëhet me të
    gjithë k-merët e read-it tjetër. Çdo mbivendosje prej >= min_overlap bazash përmban
    gjithsesi disa k-merë të ruajtur, ndërsa memoria dhe votimi bien rreth `stride` herë.
    Kontrollon në detaje vetëm një pjesë të vogël të çifteve kandidate.
    Për çdo read mjaftojnë `max_edges` lidhje të mira (alternativat për DFS-në);
    kandidatët e tjerë nuk krahasohen, që të shmangim punë të panevojshme.
    Grafi është i drejtuar; lidhjet vlerësohen nga gjatësia dhe cilësia e përputhjes."""
    # Çdo hyrje e indeksit ruhet si një numër i vetëm (read * width + pozicioni) në vend
    # të çiftit (read, pozicioni): e njëjta informatë me rreth 30% më pak memorie.
    width = max(len(s) for s in sequences) + 1
    index = defaultdict(list)
    for node, s in enumerate(sequences):
        for p in range(0, len(s) - k + 1, stride):
            index[s[p:p+k]].append(node * width + p)
    # Heqim k-merët shumë të shpeshtë: një k-mer që shfaqet më shumë se 10 herë mbi
    # mesataren vjen nga një zonë e përsëritur (p.sh. elementet REP te E. coli, me qindra
    # kopje) dhe do të krijonte shumë çifte kandidate të rreme.
    total = 0
    for positions in index.values():
        total += len(positions)
    frequency_cap = max(60, 10 * total // max(1, len(index)))
    edges = defaultdict(list)
    comparisons = 0
    dp_comparisons = 0
    candidates_seen = 0
    for node, s in enumerate(sequences):
        votes = defaultdict(Counter)
        for p in range(len(s) - k + 1):
            occurrences = index.get(s[p:p + k], [])
            if len(occurrences) > frequency_cap:
                continue
            for entry in occurrences:
                other, q = divmod(entry, width)  # read-i tjetër dhe pozicioni i k-merit në të
                if other // 2 == node // 2:
                    continue
                shift = p - q
                if 3 <= shift <= len(s) - min_overlap + 4 and shift + len(sequences[other]) > len(s) + 2:
                    votes[other][shift] += 1
        candidates_seen += len(votes)
        # Për secilin pasues zgjedhim zhvendosjen me më shumë vota dhe i rendisim kandidatët.
        ranked = []
        for other, counts in votes.items():
            # Shtimet/fshirjet mund të zhvendosin përputhjen 1-2 vende; bashkojmë votat afër.
            best_shift = max(counts, key=lambda off: sum(n for st, n in counts.items() if abs(st-off) <= 2))
            support = sum(n for st, n in counts.items() if abs(st-best_shift) <= 2)
            ranked.append((support, other, best_shift))
        ranked.sort(reverse=True)
        for support, other, shift in ranked[:max_candidates]:
            if len(edges[node]) == max_edges:
                break
            comparisons += 1
            # Së pari rruga e shpejtë (vetëm zëvendësime); programimi dinamik vetëm kur duhet.
            # Edhe rruga e shpejtë e respekton gabimin e lejuar (max_error), kur ai është
            # më i vogël se kufiri i saj prej 2,5%.
            result = hamming_overlap(s, sequences[other], shift, min_overlap,
                                     min(.025, max_error))
            if result is None:
                dp_comparisons += 1
                result = approximate_overlap(s, sequences[other], shift, min_overlap, max_error)
            if result:
                real_shift, b_used, ov, identity = result
                edges[node].append(Edge(node, other, real_shift, b_used, ov, identity, support))
        edges[node].sort(key=lambda e: e.score, reverse=True)
    # Cilësia mesatare e të gjitha mbivendosjeve të gjetura (ngjashmëria e përputhjes).
    overlaps_found = 0
    identity_sum = 0.0
    for node_edges in edges.values():
        for e in node_edges:
            overlaps_found += 1
            identity_sum += e.identity
    return edges, {'candidate_pairs': candidates_seen, 'alignments': comparisons,
                   'dp_alignments': dp_comparisons, 'overlaps': overlaps_found,
                   'mean_overlap_identity': round(identity_sum / overlaps_found, 5) if overlaps_found else None,
                   'naive_oriented_comparisons': len(sequences) * (len(sequences) - 2)}


def dfs_backtracking(sequences, edges, tolerance=10, max_steps=None):
    """Gjen rrugën (backbone) në grafin e mbivendosjeve me DFS dhe BACKTRACKING.

    Problemi: duam një rrugë në graf (read -> read që e vazhdon) që jep sekuencën
    më të gjatë, pa përdorur të njëjtin read dy herë (si te rruga Hamiltoniane).
      1. Zgjedhim: nga read-i aktual provojmë me radhë çdo read që e vazhdon
         (lidhjet më të mira provohen të parat).
      2. Shkojmë thellë (DFS) derisa rruga të mos vazhdojë më dhe e krahasojmë
         me rrugën më të mirë të gjetur deri tani.
      3. Kthehemi mbrapa (backtracking): heqim read-in e fundit dhe provojmë
         alternativën tjetër. Nëse një zgjedhje të çon në rrugë pa dalje,
         algoritmi nuk ngec, por provon rrugët e tjera.

    Krasitja (pruning): brenda të njëjtit kërkim (nga e njëjta pikë fillimi) çdo read
    vizitohet vetëm një herë, si te DFS-ja klasike, sepse vazhdimet prej tij janë
    provuar tashmë. Kjo e mban kohën lineare. Rruga nuk e përdor të njëjtin read dy
    herë, por mund të kalojë dy herë nëpër të njëjtën zonë me reads të tjera, kur një
    përsëritje sa një read ose më e gjatë e lidh fundin e zonës me fillimin e saj
    (shih testin e përsëritjeve te experiments.py).
    Një read i vizituar nga një kërkim i mëparshëm rivizitohet vetëm nëse tani
    arrijmë me rrugë qartësisht më të gjatë (më shumë se `tolerance` baza; dallimet
    e vogla vijnë nga gabimet e leximit), p.sh. kur fillimi i parë s'ishte fillimi i ADN-së.
    `max_steps` siguron që kërkimi të përfundojë gjithmonë."""
    if max_steps is None:
        max_steps = 100 * len(sequences)  # kufi sigurie, shumë më i madh se nevoja
    # Numërojmë lidhjet hyrëse: reads pa lidhje hyrëse janë fillime të mundshme të ADN-së.
    incoming = [0] * len(sequences)
    for node in edges:
        for e in edges[node]:
            incoming[e.dst] += 1
    starts = []
    for node in range(len(sequences)):
        starts.append((incoming[node], node))
    starts.sort()  # provojmë së pari reads me më pak lidhje hyrëse

    best = {'span': 0, 'path': [], 'links': []}  # rruga më e mirë e gjetur deri tani
    best_at = {}  # nyja -> (gjatësia me të cilën arritëm tek ajo, kërkimi që e vizitoi)
    path = []     # nyjet e rrugës aktuale
    links = []    # lidhjet (Edge) e rrugës aktuale
    used = set()  # reads që janë tashmë në rrugë (në cilindo drejtim)
    stats = {'dfs_steps': 0, 'dfs_backtracks': 0, 'dfs_pruned': 0,
             'dfs_dead_ends': 0, 'dfs_start_nodes': 0, 'dfs_complete': True}

    def dfs(node, span, search):
        stats['dfs_steps'] += 1
        if stats['dfs_steps'] > max_steps:
            stats['dfs_complete'] = False
            return
        extended = False      # a e vazhduam rrugën te ndonjë read tjetër?
        can_continue = False  # a ka të paktën një read të lirë që e vazhdon?
        for e in edges.get(node, []):
            read = e.dst // 2
            if read in used:
                continue  # read-i është tashmë në rrugë
            can_continue = True
            new_span = span + len(sequences[e.dst]) - e.target_consumed
            if e.dst in best_at:
                old_span, old_search = best_at[e.dst]
                if old_search == search or new_span <= old_span + tolerance:
                    stats['dfs_pruned'] += 1
                    continue  # krasitje: këtë vazhdim e kemi provuar më parë
            best_at[e.dst] = (new_span, search)
            extended = True
            # 1) Zgjedhim lidhjen.
            used.add(read)
            path.append(e.dst)
            links.append(e)
            # 2) Vazhdojmë më thellë (DFS).
            dfs(e.dst, new_span, search)
            # 3) Backtracking: e anulojmë zgjedhjen dhe provojmë lidhjen tjetër.
            used.remove(read)
            path.pop()
            links.pop()
            stats['dfs_backtracks'] += 1
        if not can_continue:
            stats['dfs_dead_ends'] += 1  # asnjë read i lirë nuk e vazhdon këtë rrugë
        # Rruga mbaron këtu: e krahasojmë me më të mirën. E kopjojmë vetëm kur është
        # më e gjatë (jo në çdo hap), përndryshe koha do të rritej në katror.
        if not extended and span > best['span']:
            best['span'] = span
            best['path'] = path[:]
            best['links'] = links[:]

    # Rekursioni shkon aq thellë sa reads ka rruga; kufiri standard i Python-it (1000)
    # mund të mos mjaftojë, prandaj e rrisim sipas numrit të reads.
    if sys.getrecursionlimit() < len(sequences) + 200:
        sys.setrecursionlimit(len(sequences) + 200)

    for count, start in starts:
        if start in best_at:
            continue  # ky read është arritur tashmë nga një fillim më i mirë
        if stats['dfs_steps'] > max_steps:
            break
        stats['dfs_start_nodes'] += 1
        best_at[start] = (len(sequences[start]), start)
        used.add(start // 2)
        path.append(start)
        dfs(start, len(sequences[start]), start)  # numri i kërkimit = nyja e fillimit
        used.remove(start // 2)
        path.pop()

    if not best['path']:
        raise ValueError('No reads supplied')
    parts = [sequences[best['path'][0]]]
    for e in best['links']:
        parts.append(sequences[e.dst][e.target_consumed:])
    return ''.join(parts), best['path'], best['links'], stats


def local_alignment(read: str, reference_window: str, diagonal=12, band=10):
    """Përputh një read me një zonë të sekuencës duke përdorur edit distance.
    Skajet e zonës mund të mbeten të papërdorura, pa penalizim.
    Read-i pritet të fillojë rreth kolonës `diagonal` të zonës, prandaj llogarisim
    vetëm qelizat në brezin ±band rreth asaj diagonaleje (banded DP).
    Kthen koston, pozicionet dhe veprimet (veprimi, pozicioni në zonë, pozicioni në read)
    për bazat (B), shtimet (I) dhe fshirjet (D)."""
    n, m = len(read), len(reference_window)
    big = n + m + 1
    prev = [0] * (m + 1)
    back = [bytearray(m + 1) for _ in range(n + 1)]
    for i, base in enumerate(read, 1):
        curr = [big] * (m + 1)
        curr[0] = i
        back[i][0] = 1
        low = max(1, i + diagonal - band)
        high = min(m, i + diagonal + band)
        for j in range(low, high + 1):
            diag = prev[j-1] + (base != reference_window[j-1])
            up = prev[j] + 1  # shtim në read
            left = curr[j-1] + 1  # fshirje në read
            if diag <= up and diag <= left:
                curr[j] = diag
                back[i][j] = 0
            elif up <= left:
                curr[j] = up
                back[i][j] = 1
            else:
                curr[j] = left
                back[i][j] = 2
        prev = curr
    end = prev.index(min(prev))
    cost = prev[end]
    ops = []
    i, j = n, end
    while i > 0:
        operation = back[i][j]
        if operation == 0:
            ops.append(('B', j - 1, i - 1))
            i -= 1
            j -= 1
        elif operation == 1:
            ops.append(('I', j, i - 1))
            i -= 1
        else:
            ops.append(('D', j - 1, None))
            j -= 1
    ops.reverse()
    return cost, j, end, ops


def polish(backbone, reads, k=12, max_error=.15):
    """Rivendos TË GJITHA reads mbi backbone dhe ndërton konsensusin.
    Për çdo read zgjedhim drejtimin (përpara ose mbrapsht) me më shumë k-merë të
    përbashkët dhe e përputhim vetëm një herë.
    Vota e çdo baze peshohet me cilësinë e saj (Phred): bazat me cilësi të ulët,
    që shpesh janë gabime leximi, ndikojnë më pak se bazat e sigurta.
    Kështu korrigjohen gabimet e leximit dhe ruhen mutacionet e vërteta.
    Te skajet hiqen edhe bazat e tepërta që i ka vetëm read-i i parë ose i fundit i rrugës."""
    n = len(backbone)
    idx = defaultdict(list)
    for j in range(n - k + 1):
        idx[backbone[j:j + k]].append(j)
    # Për çdo pozicion: shuma e cilësive për secilën bazë (4 lista të thjeshta, jo një
    # Counter për pozicion, që të kursejmë memorie te gjenomet e mëdha).
    weight = {'A': [0] * n, 'C': [0] * n, 'G': [0] * n, 'T': [0] * n}
    cover = [0] * n          # sa reads kanë një bazë në këtë pozicion
    del_votes = [0] * n
    insert_votes = {}        # hapësira -> Counter me sekuencat e shtuara
    gap_cover = [0] * (n + 1)
    mapped = 0
    edits = []
    for read, quality in reads:
        if quality is None:  # FASTA: të gjitha bazat kanë të njëjtën peshë
            quality = chr(DEFAULT_QUALITY + 33) * len(read)
        # Fillojmë pranë pozicionit ku k-merët identikë japin provën më të fortë.
        best_read, best_quality, best_offset, best_support = None, None, 0, 0
        for orientation, orientation_quality in ((read, quality),
                                                 (reverse_complement(read), quality[::-1])):
            positions = Counter()
            for p in range(len(orientation) - k + 1):
                for j in idx.get(orientation[p:p + k], [])[:15]:
                    positions[j-p] += 1
            if not positions:
                continue
            offset, support = positions.most_common(1)[0]
            if support > best_support:
                best_read, best_quality = orientation, orientation_quality
                best_offset, best_support = offset, support
        if best_read is None:
            continue
        left = max(0, best_offset - 12)
        right = min(n, best_offset + len(best_read) + 12)
        if right <= left:
            continue
        cost, rel_start, rel_end, ops = local_alignment(best_read, backbone[left:right],
                                                        best_offset - left)
        if cost > max(3, round(len(best_read) * max_error)):
            continue
        start, end = left + rel_start, left + rel_end
        mapped += 1
        edits.append(cost)
        ins_per_gap = {}
        for action, local_j, read_i in ops:
            pos = left + local_j
            if action == 'B':
                weight[best_read[read_i]][pos] += ord(best_quality[read_i]) - 33
                cover[pos] += 1
            elif action == 'D':
                del_votes[pos] += 1
            else:
                ins_per_gap[pos] = ins_per_gap.get(pos, '') + best_read[read_i]
        # Skajet e backbone-it vijnë nga një read i vetëm (i pari ose i fundit i rrugës),
        # prandaj një gabim leximi aty mund të lërë 1-3 baza të tepërta. Një read që fillon
        # (ose mbaron) deri në 3 baza larg skajit voton që bazat jashtë tij të hiqen; ato
        # hiqen vetëm kur këto vota janë më shumë se reads që i mbështesin (shih më poshtë).
        if start <= 3:
            for pos in range(start):
                del_votes[pos] += 1
        if end >= n - 3:
            for pos in range(end, n):
                del_votes[pos] += 1
        for gap in range(max(0, start + 1), min(n, end) + 1):
            gap_cover[gap] += 1
        for gap in ins_per_gap:
            if gap not in insert_votes:
                insert_votes[gap] = Counter()
            insert_votes[gap][ins_per_gap[gap]] += 1
    output = []
    corrections = 0
    for i in range(n + 1):
        # Reads që kalojnë mbi hapësirën i mund të mbështesin një sekuencë të shtuar.
        if i in insert_votes:
            inserted, count = insert_votes[i].most_common(1)[0]
            # Duhen shumica e reads që kalojnë mbi hapësirën dhe të paktën 2 reads:
            # një read i vetëm nuk e ndryshon kurrë konsensusin.
            if count > gap_cover[i] / 2 and count > 1:
                output.append(inserted)
                corrections += len(inserted)
        if i == n:
            break
        # Baza hiqet kur votat për heqjen e saj janë më shumë se reads që e kanë atë
        # (dhe të paktën 2 vota: një read i vetëm nuk e ndryshon kurrë konsensusin).
        if del_votes[i] > cover[i] and del_votes[i] > 1:
            corrections += 1
            continue
        old = backbone[i]
        consensus = old
        best_weight = 0
        for base in DNA:  # baza me peshën (cilësinë) më të madhe fiton
            if weight[base][i] > best_weight:
                consensus = base
                best_weight = weight[base][i]
        output.append(consensus)
        if consensus != old:
            corrections += 1
    return ''.join(output), {'reads_mapped': mapped, 'consensus_changes': corrections,
                             'mean_alignment_edits': round(statistics.mean(edits), 3) if edits else None}


def banded_alignment(a, b, band, need_ops=True):
    """Needleman-Wunsch (përputhje globale) që llogarit vetëm qelizat me |i - j| <= band.
    Ruhet vetëm brezi: qeliza (i, j) ruhet te indeksi k = j - i + band, prandaj memoria
    është n * (2 * band + 1) dhe jo n * m (e rëndësishme për gjenomet e mëdha).
    Kthen (kostoja, veprimet). Veprimet:
      ('=', i, j) baza të njëjta, ('X', i, j) zëvendësim,
      ('D', i, j) a[i] mungon te b, ('I', i, j) b[j] është shtuar para a[i].
    Me need_ops=False kthehet vetëm kostoja (pa ruajtur veprimet)."""
    n, m = len(a), len(b)
    width = 2 * band + 1
    big = n + m + 1
    # Rreshti 0: për të marrë b[:j] pa asnjë bazë nga a duhen j shtime (veprimi 2).
    prev = [big] * width
    first_row = bytearray(width)
    for j in range(min(m, band) + 1):
        prev[j + band] = j
        first_row[j + band] = 2
    moves = [first_row]  # moves[i][k] = veprimi i zgjedhur te qeliza (i, j = i + k - band)
    for i in range(1, n + 1):
        curr = [big] * width
        row = bytearray(width)
        low = max(0, band - i)               # k ku j = 0
        high = min(width - 1, m - i + band)  # k ku j = m
        for k in range(low, high + 1):
            j = i + k - band
            if j == 0:
                curr[k] = i  # vetëm fshirje
                row[k] = 1   # 1 = fshirje
                continue
            cost = prev[k] + (a[i - 1] != b[j - 1])  # 0 = përputhje ose zëvendësim
            move = 0
            if k + 1 < width and prev[k + 1] + 1 < cost:
                cost = prev[k + 1] + 1
                move = 1
            if k > 0 and curr[k - 1] + 1 < cost:
                cost = curr[k - 1] + 1
                move = 2
            curr[k] = cost
            row[k] = move
        if need_ops:
            moves.append(row)
        prev = curr
    cost = prev[m - n + band]
    if not need_ops:
        return cost, None
    # Kthehemi nga qeliza e fundit drejt fillimit për të gjetur veprimet (traceback).
    ops = []
    i, j = n, m
    while i > 0 or j > 0:
        move = moves[i][j - i + band]
        if move == 0:
            if a[i - 1] == b[j - 1]:
                ops.append(('=', i - 1, j - 1))
            else:
                ops.append(('X', i - 1, j - 1))
            i -= 1
            j -= 1
        elif move == 1:
            ops.append(('D', i - 1, j))
            i -= 1
        else:
            ops.append(('I', i, j - 1))
            j -= 1
    ops.reverse()
    return cost, ops


def align(a, b, need_ops=True, max_cells=300000000):
    """Përputhje globale e saktë (distanca Levenshtein + veprimet) për dy sekuenca.
    Fillojmë me brez të ngushtë. Nëse kostoja del më e madhe se brezi, rruga më e
    mirë mund të ketë dalë jashtë tij, prandaj e dyfishojmë brezin dhe provojmë sërish.
    Kur kostoja <= brezi, rezultati është i njëjtë me tabelën e plotë.
    Nëse sekuencat janë aq të ndryshme sa tabela do të kishte më shumë se `max_cells`
    qeliza (p.sh. rindërtim i paplotë i një gjenomi të madh), kthen (None, None)."""
    band = abs(len(a) - len(b)) + 32
    while True:
        if len(a) * (2 * band + 1) > max_cells:
            return None, None
        cost, ops = banded_alignment(a, b, band, need_ops)
        if cost <= band or band >= len(a) + len(b):
            return cost, ops
        band *= 2


def genome_fraction(sequence, target, k=21):
    """Sa përqind e k-merëve të target gjenden te sequence, d.m.th. sa pjesë e ADN-së
    së vërtetë u rindërtua. Matet shpejt edhe kur rindërtimi është i paplotë."""
    kmers = set()
    for i in range(len(sequence) - k + 1):
        kmers.add(sequence[i:i + k])
    found = 0
    for i in range(len(target) - k + 1):
        if target[i:i + k] in kmers:
            found += 1
    return round(100 * found / max(1, len(target) - k + 1), 2)


def orient_like(sequence, target, k=15):
    """Kthen sekuencën në drejtimin (përpara ose komplementi i kundërt)
    që ka më shumë k-merë të përbashkët me target."""
    kmers = set()
    for i in range(len(target) - k + 1):
        kmers.add(target[i:i + k])
    reverse = reverse_complement(sequence)
    forward_hits = 0
    reverse_hits = 0
    for i in range(len(sequence) - k + 1):
        if sequence[i:i + k] in kmers:
            forward_hits += 1
        if reverse[i:i + k] in kmers:
            reverse_hits += 1
    return sequence if forward_hits >= reverse_hits else reverse


def same_order(sequence, target, k=21, step=50, max_jump=MAX_DIFFERENCE):
    """Kontroll i shpejtë para përputhjes globale: a vijnë pjesët e sekuencës në të njëjtin
    rend si te target? Çdo `step` baza marrim një k-mer të sekuencës dhe, nëse ai shfaqet
    vetëm një herë te target, shohim ku ndodhet atje. Te një rindërtim i saktë (edhe kur
    është i paplotë) zhvendosja (pozicioni te target - pozicioni te sekuenca) ndryshon vetëm
    pak, nga shtimet/fshirjet. Një kërcim i madh do të thotë se një pjesë është në vend të
    gabuar ose është përsëritur dy herë; atëherë përputhja globale nuk ka kuptim dhe do të
    zgjaste shumë (tabela DP me qindra milionë qeliza)."""
    position = {}
    for i in range(len(target) - k + 1):
        kmer = target[i:i + k]
        position[kmer] = -1 if kmer in position else i  # -1: k-mer i përsëritur te target
    previous = None
    for i in range(0, len(sequence) - k + 1, step):
        p = position.get(sequence[i:i + k], -1)
        if p == -1:
            continue  # k-mer që mungon ose që nuk është unik te target
        if previous is not None and abs((p - i) - previous) > max_jump:
            return False
        previous = p - i
    return True


def find_variants(reference, sequence):
    """Gjen dallimet e ADN-së së rindërtuar kundrejt referencës (nëse jepet).
    Përdor përputhjen globale (align) dhe bashkon shtimet/fshirjet e njëpasnjëshme.
    Në zona të përsëritura, pozicioni i shtimit/fshirjes mund të mos jetë unik.
    Kthen None kur rindërtimi është i paplotë ose shumë i ndryshëm nga referenca për t'u
    krahasuar bazë për bazë."""
    if abs(len(sequence) - len(reference)) > MAX_DIFFERENCE:
        return None  # rindërtim i paplotë: pjesa që mungon do të dilte si qindra variante të rreme
    if not same_order(sequence, reference):
        return None  # pjesë në rend të gabuar: krahasimi bazë për bazë nuk ka kuptim
    cost, ops = align(reference, sequence)
    if ops is None:
        return None
    result = []
    k = 0
    while k < len(ops):
        kind, i, j = ops[k]
        if kind == 'X':
            result.append({'type': 'SNP', 'position': i + 1,
                           'ref': reference[i], 'alt': sequence[j]})
            k += 1
        elif kind == 'D':
            removed = ''
            while k < len(ops) and ops[k][0] == 'D':
                removed += reference[ops[k][1]]
                k += 1
            result.append({'type': 'DEL', 'position': i + 1, 'ref': removed, 'alt': '-'})
        elif kind == 'I':
            added = ''
            while k < len(ops) and ops[k][0] == 'I':
                added += sequence[ops[k][2]]
                k += 1
            result.append({'type': 'INS', 'position': i + 1, 'ref': '-', 'alt': added})
        else:
            k += 1
    return result


def assemble(reads, k=11, min_overlap=42, max_error=.09, max_candidates=8):
    """reads: lista e (sekuenca, cilësia); cilësia është None kur reads vijnë nga FASTA."""
    t0 = time.perf_counter()
    # Reads më të shkurtër se mbivendosja minimale nuk mund të lidhen me asnjë tjetër.
    usable = [(seq, quality) for seq, quality in reads if len(seq) > max(k, min_overlap)]
    unique, duplicates = remove_duplicates(usable)
    if not unique:
        raise ValueError('No reads longer than --k and --min-overlap')
    sequences = oriented_reads([seq for seq, quality in unique])
    edges, stats = build_overlap_graph(sequences, k, min_overlap, max_error,
                                      max_candidates)
    t1 = time.perf_counter()
    backbone, path, path_edges, dfs_stats = dfs_backtracking(sequences, edges)
    t2 = time.perf_counter()
    consensus, polish_stats = polish(backbone, unique)
    t3 = time.perf_counter()
    stats.update(dfs_stats)
    stats.update(polish_stats)
    stats.update({'input_reads': len(reads),
                  'short_reads_removed': len(reads) - len(usable),
                  'duplicate_reads_removed': duplicates,
                  'unique_reads': len(unique),
                  'reads_incorporated_pct': round(100 * polish_stats['reads_mapped'] / len(unique), 2),
                  'quality_scores_used': unique[0][1] is not None,
                  'path_reads': len(path),
                  'reconstruction_length': len(consensus),
                  'backbone_length': len(backbone),
                  'mean_path_overlap_identity': round(statistics.mean(e.identity for e in path_edges), 5)
                          if path_edges else None,
                  'overlap_seconds': round(t1 - t0, 3),
                  'dfs_seconds': round(t2 - t1, 3),
                  'polish_seconds': round(t3 - t2, 3)})
    return consensus, stats


def run(args):
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    genome_info = {}
    if args.reads:
        reads = read_reads(Path(args.reads))
        if not reads:
            raise ValueError(f'No reads found in {args.reads}')
        reference = read_genome(Path(args.reference))[1] if args.reference else None
        truth = read_genome(Path(args.truth))[1] if args.truth else None
    else:
        # Gjenomi fillestar është REAL; vetëm mutacionet dhe reads simulohen.
        genome_name, reference, removed = read_genome(Path(args.genome))
        if args.genome_length:
            reference = reference[:args.genome_length]  # p.sh. për testin e shkallëzueshmërisë
        truth, records, variants = simulate(reference, args.num_reads, args.read_length,
                                            args.error_rate, args.indel_rate, args.seed,
                                            args.length_spread, args.duplicate_rate,
                                            args.coverage_variation)
        total_bases = 0
        for name, seq, quality in records:
            total_bases += len(seq)
        genome_info = {'genome_name': genome_name,
                       'genome_length': len(reference),
                       'genome_bases_removed': removed,
                       'coverage': round(total_bases / len(reference), 2)}
        write_fastq(out/'reads.fastq', records)
        write_fasta(out/'reference.fasta', [(genome_name, reference)])
        write_fasta(out/'true_sample.fasta', [('simulated_truth', truth)])
        (out/'planted_mutations.json').write_text(json.dumps(variants, indent=2))
        # Variantet standardizohen me të njëjtën mënyrë përputhjeje si gjatë zbulimit;
        # te bazat e përsëritura, një shtim/fshirje mund të ketë disa pozicione të barasvlershme.
        canonical_variants = find_variants(reference, truth)
        (out/'expected_mutations.json').write_text(json.dumps(canonical_variants, indent=2))
        reads = [(seq, quality) for name, seq, quality in records]
    # Matim memorien RAM të procesit pa përcjellë veçmas çdo alokim të algoritmit.
    # Pa bibliotekën psutil, memoria RSS shfaqet si e panjohur, jo si vlerë e sajuar.
    try:
        import psutil
        process = psutil.Process(os.getpid())
        memory_before = process.memory_info().rss
    except ImportError:
        process = None
        memory_before = None
    memory_peak = [memory_before]
    stop_event = threading.Event()
    def memory_sampler():
        while not stop_event.wait(.05):
            try:
                memory_peak[0] = max(memory_peak[0], process.memory_info().rss)
            except Exception:
                pass
    sampler = threading.Thread(target=memory_sampler, daemon=True) if process else None
    if sampler:
        sampler.start()
    start = time.perf_counter()
    try:
        sequence, report = assemble(reads, args.k, args.min_overlap,
                                    args.max_overlap_error, args.max_candidates)
    finally:
        stop_event.set()
        if sampler:
            sampler.join()
    duration = time.perf_counter() - start
    memory_after = process.memory_info().rss if process else None
    if memory_after is not None:
        memory_peak[0] = max(memory_peak[0], memory_after)
    report.update(genome_info)
    # Orientimi ndaj referencës mund të jetë i kundërt: zgjedhim drejtimin me më shumë
    # k-merë të përbashkët dhe pastaj llogarisim distancën e saktë të editimit.
    if truth:
        sequence = orient_like(sequence, truth)
        # Distanca e editimit llogaritet vetëm kur rindërtimi është i plotë (gjatësia
        # ndryshon deri në MAX_DIFFERENCE baza) dhe pjesët e tij janë në rendin e duhur.
        # Përndryshe rindërtimi është i paplotë ose i gabuar: përputhja globale do të
        # zgjaste shumë dhe numri i saj do të tregonte vetëm sa baza mungojnë.
        in_order = same_order(sequence, truth)
        complete = abs(len(sequence) - len(truth)) <= MAX_DIFFERENCE
        distance = align(sequence, truth, need_ops=False)[0] if in_order and complete else None
        report['truth_length'] = len(truth)
        report['parts_in_order'] = in_order
        report['genome_fraction_pct'] = genome_fraction(sequence, truth)
        report['edit_distance_to_truth'] = distance
        report['accuracy_pct'] = (None if distance is None else
                                  round(100*(1-distance/max(len(truth),len(sequence))), 4))
    elif reference:
        # Zgjedhim drejtimin më të ngjashëm me referencën, pa pretenduar saktësi të matur.
        sequence = orient_like(sequence, reference)
    detected = find_variants(reference, sequence) if reference else None
    if reference and detected is None:
        report['variants_note'] = 'skipped: reconstruction incomplete or too different from the reference'
    if detected is None:
        # Pa raport variantesh në këtë ekzekutim: fshijmë atë të një ekzekutimi të mëparshëm.
        (out/'detected_variants.json').unlink(missing_ok=True)
    else:
        (out/'detected_variants.json').write_text(json.dumps(detected, indent=2))
        report['variants_reported'] = len(detected)
        if not args.reads:  # vetëm simulimi ka mutacione të vërteta të njohura paraprakisht
            def signature(variant):
                return (variant['type'], variant['position'], variant['ref'], variant['alt'])
            expected = {signature(v) for v in canonical_variants}
            found = {signature(v) for v in detected}
            report['mutations_detected_exactly'] = len(expected & found)
            report['mutations_expected'] = len(expected)
            report['variant_precision'] = round(len(expected & found)/len(found), 4) if found else None
            report['variant_recall'] = round(len(expected & found)/len(expected), 4)

    write_fasta(out/'reconstructed.fasta', [('assembled_genome', sequence)])
    report['execution_seconds'] = round(duration, 3)
    report['peak_rss_memory_mib'] = round(memory_peak[0]/1024**2, 2) if memory_peak[0] is not None else None
    report['rss_memory_end_mib'] = round(memory_after/1024**2, 2) if memory_after is not None else None
    report['rss_memory_start_mib'] = round(memory_before/1024**2, 2) if memory_before is not None else None
    report['memory_note'] = 'Peak process RSS sampled every 50ms (requires optional psutil); includes interpreter memory'
    (out/'report.json').write_text(json.dumps(report, indent=2))
    return report



def format_terminal_report(report: dict, output_dir: str = 'results') -> str:
    """Përgatit raport të lexueshëm për terminalin pa ndryshuar JSON-in.

    Të gjitha shifrat merren nga raporti real; vlerat që mungojnë mbeten të panjohura.
    """
    def num(value, digits=0):
        if value is None:
            return 'N/A'
        return f'{value:,.{digits}f}' if digits else f'{value:,}'

    def percent(value, digits=2):
        return 'N/A' if value is None else f'{value * 100:.{digits}f}%'

    def pct_number(value, digits=2):
        return 'N/A' if value is None else f'{value:.{digits}f}%'

    def seconds(value):
        return 'N/A' if value is None else f'{value:.3f} sekonda'

    def section(title):
        lines.extend(['', f'  {title}', '  ' + '─' * 62])

    def item(label, value):
        lines.append(f'  {label:<35} {value}')

    lines = [
        '',
        '  ╔' + '═' * 62 + '╗',
        '  ║' + 'DNA GENOME RECONSTRUCTION'.center(62) + '║',
        '  ╚' + '═' * 62 + '╝',
    ]

    section('01  REZULTATI I RINDËRTIMIT')
    if report.get('genome_name'):
        item('Gjenomi fillestar (real)', report['genome_name'])
        item('Gjatësia e gjenomit real', f"{num(report.get('genome_length'))} bp")
        if report.get('genome_bases_removed'):
            item('Shkronja jo-ACGT të hequra', num(report['genome_bases_removed']))
    distance = report.get('edit_distance_to_truth')
    if distance == 0:
        item('Statusi', 'SAKTË - pa gabime ndaj ADN-së së vërtetë')
    elif report.get('parts_in_order') is False:
        item('Statusi', 'I GABUAR - pjesë në rend të gabuar ose të përsëritura')
    elif distance is None and report.get('truth_length') is not None:
        item('Statusi', 'I PAPLOTË - gjatësia ndryshon shumë nga ADN-ja e vërtetë')
    elif distance is not None:
        item('Statusi', 'PËRFUNDUAR - ka dallime nga ADN-ja e vërtetë')
    else:
        item('Statusi', 'PËRFUNDUAR - pa ADN truth për verifikim')
    item('Reads në hyrje', num(report.get('input_reads')))
    if report.get('duplicate_reads_removed'):
        item('Reads të dyfishta të hequra', num(report['duplicate_reads_removed']))
    if report.get('short_reads_removed'):
        item('Reads shumë të shkurtra të hequra', num(report['short_reads_removed']))
    if report.get('coverage') is not None:
        item('Mbulimi mesatar (coverage)', f"{report['coverage']:.1f}x")
    if report.get('quality_scores_used') is not None:
        item('Cilësia e bazave (FASTQ)',
             'po - peshon votat e konsensusit' if report['quality_scores_used'] else 'jo (FASTA)')
    if report.get('reads_mapped') is not None:
        item('Reads të përdorura në konsensus',
             f"{num(report['reads_mapped'])} / {num(report.get('unique_reads'))} "
             f"({pct_number(report.get('reads_incorporated_pct'))})")
    item('Gjatësia e ADN-së', f"{num(report.get('reconstruction_length'))} bp")
    if report.get('truth_length') is not None:
        item('Gjatësia e ADN-së së vërtetë', f"{num(report['truth_length'])} bp")
    if report.get('genome_fraction_pct') is not None:
        item('Pjesa e ADN-së së rindërtuar', pct_number(report['genome_fraction_pct']))
    item('Saktësia ndaj truth', pct_number(report.get('accuracy_pct'), 3))
    item('Edit distance ndaj truth', num(distance))

    section('02  OVERLAPS DHE GRAFI')
    item('Çifte kandidate nga k-mer', num(report.get('candidate_pairs')))
    item('Krahasime alignment', num(report.get('alignments')))
    item('  - prej tyre me programim dinamik', num(report.get('dp_alignments')))
    item('Krahasime pa indeksim', num(report.get('naive_oriented_comparisons')))
    naive = report.get('naive_oriented_comparisons')
    aligned = report.get('alignments')
    if naive and aligned is not None:
        item('Krahasime të shmangura', f'{max(0, (1 - aligned / naive) * 100):.2f}%')
    item('Lidhje overlap në graf', num(report.get('overlaps')))
    item('Cilësia mesatare e mbivendosjeve', percent(report.get('mean_overlap_identity')))
    item('Cilësia mesatare e backbone', percent(report.get('mean_path_overlap_identity')))
    item('Editime mesatare gjatë mapping', num(report.get('mean_alignment_edits'), 3))
    item('Korrigjime nga konsensusi', num(report.get('consensus_changes')))

    section('03  BACKTRACKING / DFS')
    item('Reads në rrugën backbone', num(report.get('path_reads')))
    item('Gjatësia e backbone', f"{num(report.get('backbone_length'))} bp")
    item('Nyje të vizituara (thirrje DFS)', num(report.get('dfs_steps')))
    item('Kthime mbrapa (backtracking)', num(report.get('dfs_backtracks')))
    item('Degë të prera (pruning)', num(report.get('dfs_pruned')))
    item('Rrugë pa dalje', num(report.get('dfs_dead_ends')))
    item('Pika fillimi të provuara', num(report.get('dfs_start_nodes')))
    complete = report.get('dfs_complete')
    if complete is None:
        item('Kërkimi DFS', 'N/A')
    elif complete:
        item('Kërkimi DFS', 'i plotë')
    else:
        item('Kërkimi DFS', 'u ndal te kufiri i hapave')

    section('04  MUTACIONET')
    if report.get('variants_note'):
        item('Statusi', 'U anashkalua - rindërtimi është i paplotë ose shumë ndryshe nga referenca')
    elif report.get('variants_reported') is None:
        item('Statusi', 'Nuk ka referencë për krahasim')
    else:
        item('Variante të raportuara', num(report['variants_reported']))
        if report.get('mutations_expected') is not None:
            item('Mutacione të identifikuara saktë',
                 f"{num(report.get('mutations_detected_exactly'))} / "
                 f"{num(report['mutations_expected'])}")
            item('Precision', percent(report.get('variant_precision')))
            item('Recall', percent(report.get('variant_recall')))
        else:
            item('Verifikimi', 'Nuk ka mutacione të njohura për testim')

    section('05  PERFORMANCA')
    item('Koha e ekzekutimit', seconds(report.get('execution_seconds')))
    item('  - grafi i mbivendosjeve', seconds(report.get('overlap_seconds')))
    item('  - DFS / backtracking', seconds(report.get('dfs_seconds')))
    item('  - konsensusi (polish)', seconds(report.get('polish_seconds')))
    peak = report.get('peak_rss_memory_mib')
    item('Memoria maksimale (RSS)', f'{peak:.2f} MiB' if peak is not None else 'N/A - instalo psutil')

    section('06  SKEDARËT E REZULTATEVE')
    item('Raporti i plotë', str(Path(output_dir) / 'report.json'))
    item('ADN e rindërtuar', str(Path(output_dir) / 'reconstructed.fasta'))
    if report.get('variants_reported') is not None:
        item('Variacionet', str(Path(output_dir) / 'detected_variants.json'))

    lines.append('  ' + '─' * 62)
    lines.append('')
    return '\n'.join(lines)


def recommended_reads(genome_length, read_length):
    """Sa reads duhen që çdo bazë të lexohet mesatarisht RECOMMENDED_COVERAGE herë."""
    return max(2, round(RECOMMENDED_COVERAGE * genome_length / read_length))


def prompt_num_reads(genome_length, read_length):
    """Pyet në terminal sa reads të simuluara dëshiron përdoruesi."""
    default = recommended_reads(genome_length, read_length)
    print(f"Gjenomi real: {genome_length} bp")
    print(f"Rekomandohen rreth {default} reads (mbulim ~{RECOMMENDED_COVERAGE}x).")
    while True:
        try:
            answer = input(f"Sa reads deshiron te perdoresh? (minimum 2, Enter = {default}): ").strip()
        except EOFError:
            # Në ekzekutim automatik pa input, përdorim numrin e rekomanduar të reads.
            print(f"Nuk ka input nga terminali. Po perdoren {default} reads.")
            return default

        if not answer:
            return default
        try:
            count = int(answer)
        except ValueError:
            print(f"Gabim: shkruaj nje numer te plote, p.sh. 1000 ose {default}.")
            continue
        if count < 2:
            print("Gabim: duhen te pakten 2 reads.")
            continue
        if count < default:
            print(f"Kujdes: nen ~{RECOMMENDED_COVERAGE}x mbulim mund te mbeten zona pa reads "
                  "dhe gjenomi te mos rindertohet i plote.")
        return count


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description='Educational DNA Overlap-Layout-Consensus Assembler (Backtracking / DFS)')
    ap.add_argument('--genome', default=str(DEFAULT_GENOME),
                    help='Real genome FASTA used to simulate reads (default: human mtDNA NC_012920.1)')
    ap.add_argument('--genome-length', type=int, default=None,
                    help='Use only the first N bases of the genome (e.g. for scalability tests)')
    ap.add_argument('--reads', help='FASTA or FASTQ reads instead of simulation')
    ap.add_argument('--reference', help='Optional reference FASTA for variant reporting')
    ap.add_argument('--truth', help='Optional truth FASTA for evaluation ONLY')
    ap.add_argument('--output', default='results', help='Output directory')
    ap.add_argument('--json', action='store_true',
                    help='Print raw JSON instead of the formatted terminal report')
    ap.add_argument('--num-reads', type=int, default=None,
                    help='Number of simulated reads; if omitted, ask in terminal')
    ap.add_argument('--read-length', type=int, default=115, help='Average simulated read length')
    ap.add_argument('--length-spread', type=int, default=15,
                    help='Simulated read lengths vary in read-length +/- this value')
    ap.add_argument('--error-rate', type=float, default=.01,
                    help='Substitution error rate of the simulated reads (0 to below 0.5)')
    ap.add_argument('--indel-rate', type=float, default=.0015,
                    help='Insertion/deletion error rate of the simulated reads (0 to below 0.5)')
    ap.add_argument('--duplicate-rate', type=float, default=.05,
                    help='Fraction of simulated reads that are exact duplicates (e.g. PCR)')
    ap.add_argument('--coverage-variation', type=float, default=.2,
                    help='Coverage of each 1 kb block varies between (1 - v) and (1 + v) times the average')
    ap.add_argument('--seed', type=int, default=7, help='Random seed of the simulation')
    ap.add_argument('--k', type=int, default=11,
                    help=f'k-mer size of the index (at least {MIN_K})')
    ap.add_argument('--min-overlap', type=int, default=42,
                    help='Minimum overlap between two reads, in bases (at least 1)')
    ap.add_argument('--max-overlap-error', type=float, default=.09,
                    help='Allowed error rate inside an overlap (0 to below 0.5)')
    ap.add_argument('--max-candidates', type=int, default=8,
                    help='Candidate reads compared in detail for each read (at least 1)')
    args = ap.parse_args(argv)
    # Parametrat e algoritmit kontrollohen në të dy modalitetet (simulim dhe reads nga skedari).
    if args.k < MIN_K:
        ap.error(f'--k must be at least {MIN_K}')
    if args.min_overlap < 1:
        ap.error('--min-overlap must be at least 1')
    if not 0 <= args.max_overlap_error < .5:
        ap.error('--max-overlap-error must be at least 0 and below 0.5')
    if args.max_candidates < 1:
        ap.error('--max-candidates must be at least 1')
    # Në modalitetin FASTA/FASTQ, reads vijnë nga skedari, prandaj nuk lexojmë gjenomin dhe nuk bëjmë pyetje.
    if not args.reads:
        if not Path(args.genome).is_file():
            ap.error(f'Genome FASTA not found: {args.genome}')
        try:
            genome_name, genome, removed = read_genome(Path(args.genome))
        except ValueError as error:
            ap.error(str(error))
        if len(genome) < MIN_GENOME:
            ap.error(f'The genome must have at least {MIN_GENOME} bases')
        genome_length = len(genome)
        if args.genome_length is not None:
            if not MIN_GENOME <= args.genome_length <= len(genome):
                ap.error(f'--genome-length must be between {MIN_GENOME} and {len(genome)}')
            genome_length = args.genome_length
        if not 0 <= args.length_spread < args.read_length - args.min_overlap:
            ap.error('--length-spread must keep every read longer than --min-overlap')
        if not args.read_length + args.length_spread < genome_length:
            ap.error('--read-length must be shorter than the genome')
        if not (0 <= args.error_rate < .5 and 0 <= args.indel_rate < .5
                and 0 <= args.duplicate_rate < 1 and 0 <= args.coverage_variation < 1):
            ap.error('rates must be >= 0 (error/indel below 0.5, duplicate/coverage variation below 1)')
        if args.num_reads is None:
            args.num_reads = prompt_num_reads(genome_length, args.read_length)
        elif args.num_reads < 2:
            ap.error('--num-reads must be at least 2')
    return args

if __name__ == '__main__':
    # Në Windows, kur rezultati ruhet në skedar (p.sh. > rezultati.txt), Python përdor
    # kodimin cp1252 që nuk i njeh vijat e kornizës së raportit; prandaj kalojmë në UTF-8.
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(encoding='utf-8')
    args = parse_args()
    try:
        report = run(args)
    except (ValueError, OSError) as error:
        sys.exit(f'Gabim: {error}')
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(format_terminal_report(report, args.output))
