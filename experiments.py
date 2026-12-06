"""Eksperimentet e projektit .

  1. Shkallëzueshmëria: rriten njëkohësisht reads dhe gjatësia e ADN-së (mbulim 25x)
     te gjenomi real i E. coli; maten koha, memoria, krahasimet dhe saktësia.
  2. Parametrat: ndikimi i madhësisë së k-merit dhe i mbivendosjes minimale (mtADN).
  3. Gabimet e leximit: saktësia kur rritet shkalla e gabimeve (mtADN).
  4. Mbulimi: saktësia kur ndryshon numri i reads për të njëjtin gjenom (mtADN).
  5. Përsëritjet: një pjesë e mtADN-së kopjohet në tri vende; matet deri në çfarë
     gjatësie të përsëritjes ADN-ja rindërtohet ende saktë (3 seeds për çdo gjatësi).
"""
import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

from genome import read_genome, write_fasta  # për të krijuar ADN-në me përsëritje

HERE = Path(__file__).resolve().parent
ECOLI = HERE / 'ecoli_K12_1200kb.fasta'  # 1.200.000 bazat e para të E. coli K-12 (NC_000913.3)
MTDNA_LENGTH = 16568                       # mtADN pa 'N'-në
COVERAGE = 25                              # i njëjti mbulim për çdo madhësi
READ_LENGTH = 115                          # gjatësia mesatare e reads (si te genome.py)
MTDNA_READS = 3602                         # reads për mtADN me mbulim 25x
DEFAULT_SIZES = [1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000]
MTDNA = HERE / 'mtADN_njeriut.fasta'       # ADN mitokondriale e njeriut (NC_012920.1)
REPEAT_LENGTHS = [0, 50, 100, 200, 500, 1000]  # 0 = pa përsëritje (prova e kontrollit)
REPEAT_SEEDS = [7, 8, 9]                   # çdo gjatësi provohet me 3 simulime të ndryshme

# Kolonat e tabelave: (çelësi, titulli).
COMMON = [('time_s', 'Koha (s)'), ('memory_mib', 'Memoria (MiB)'),
          ('candidate_pairs', 'Çifte kandidate'), ('alignments', 'Krahasime alignment'),
          ('reads_used_pct', 'Reads të përdorura (%)'), ('accuracy_pct', 'Saktësia (%)'),
          ('edit_distance', 'Edit distance'), ('mutations', 'Mutacione')]
COLUMNS = {
    'scalability': [('reads', 'Reads'), ('genome_bp', 'ADN (bp)'), ('time_s', 'Koha (s)'),
                    ('ms_per_read', 'ms / read'), ('memory_mib', 'Memoria (MiB)'),
                    ('candidate_pairs', 'Çifte kandidate'), ('alignments', 'Krahasime alignment'),
                    ('naive', 'Krahasime pa indeks'), ('avoided_pct', 'Të shmangura (%)'),
                    ('fraction_pct', 'ADN e rindërtuar (%)'), ('accuracy_pct', 'Saktësia (%)'),
                    ('edit_distance', 'Edit distance'), ('mutations', 'Mutacione')],
    'parameters': [('k', 'k'), ('min_overlap', 'Mbivendosja min.')] + COMMON,
    'errors': [('error_rate_pct', 'Gabime leximi (%)')] + COMMON,
    'coverage': [('coverage', 'Mbulimi'), ('reads', 'Reads')] + COMMON,
    'repeats': [('repeat_bp', 'Përsëritja (bp)'), ('seed', 'Seed'), ('genome_bp', 'ADN (bp)'),
                ('reads', 'Reads'), ('length_bp', 'Gjatësia e rindërtuar (bp)'),
                ('in_order', 'Pjesët në rend'), ('fraction_pct', 'ADN e rindërtuar (%)'),
                ('accuracy_pct', 'Saktësia (%)'), ('edit_distance', 'Edit distance'),
                ('mutations', 'Mutacione')],
}


def run_genome(output, arguments):
    """Ekzekuton genome.py me argumentet e dhëna dhe kthen raportin (JSON) ose None."""
    command = [sys.executable, str(HERE / 'genome.py'), '--output', str(output), '--json']
    started = time.perf_counter()
    result = subprocess.run(command + arguments, capture_output=True, text=True)
    if result.returncode != 0:
        print('   dështoi:', result.stderr.strip())
        return None
    print(f'   gati për {time.perf_counter() - started:.1f} s', flush=True)
    # Reads e simuluara zënë shumë vend dhe rikrijohen me të njëjtin seed; i fshijmë.
    (Path(output) / 'reads.fastq').unlink(missing_ok=True)
    return json.loads(result.stdout)


def summary(report):
    """Vlerat e përbashkëta për të gjitha tabelat."""
    return {'time_s': report['execution_seconds'],
            'memory_mib': report['peak_rss_memory_mib'],
            'candidate_pairs': report['candidate_pairs'],
            'alignments': report['alignments'],
            'reads_used_pct': report['reads_incorporated_pct'],
            'fraction_pct': report.get('genome_fraction_pct'),
            'accuracy_pct': report.get('accuracy_pct'),
            'edit_distance': report.get('edit_distance_to_truth'),
            'mutations': f"{report.get('mutations_detected_exactly', '-')}/{report.get('mutations_expected', '-')}"}


def scalability(sizes, out):
    rows = []
    for reads in sizes:
        length = round(reads * READ_LENGTH / COVERAGE)
        print(f'[shkallëzueshmëria] {reads} reads, {length} baza të E. coli', flush=True)
        report = run_genome(out / f'scalability_{reads}',
                            ['--genome', str(ECOLI), '--genome-length', str(length),
                             '--num-reads', str(reads)])
        if report:
            row = {'reads': reads, 'genome_bp': length}
            row.update(summary(report))
            row['ms_per_read'] = round(1000 * report['execution_seconds'] / reads, 2)
            row['naive'] = report['naive_oriented_comparisons']
            row['avoided_pct'] = round(100 * (1 - report['alignments'] / report['naive_oriented_comparisons']), 4)
            rows.append(row)
    return rows


def parameters(out):
    rows = []
    for k in (9, 11, 15):
        for min_overlap in (30, 42, 60):
            print(f'[parametrat] k={k}, mbivendosja minimale={min_overlap}', flush=True)
            report = run_genome(out / f'parameters_k{k}_o{min_overlap}',
                                ['--num-reads', str(MTDNA_READS), '--k', str(k),
                                 '--min-overlap', str(min_overlap)])
            if report:
                row = {'k': k, 'min_overlap': min_overlap}
                row.update(summary(report))
                rows.append(row)
    return rows


def error_rates(out):
    rows = []
    for rate in (0.005, 0.01, 0.02, 0.03, 0.04, 0.05):
        print(f'[gabimet] shkalla e gabimeve {rate * 100:g}%', flush=True)
        report = run_genome(out / f'errors_{rate}',
                            ['--num-reads', str(MTDNA_READS), '--error-rate', str(rate)])
        if report:
            row = {'error_rate_pct': f'{rate * 100:g}'}
            row.update(summary(report))
            rows.append(row)
    return rows


def coverage(out):
    rows = []
    for cov in (5, 10, 15, 20, 25, 30):
        reads = round(cov * MTDNA_LENGTH / READ_LENGTH)
        print(f'[mbulimi] {cov}x = {reads} reads', flush=True)
        report = run_genome(out / f'coverage_{cov}', ['--num-reads', str(reads)])
        if report:
            row = {'coverage': f'{cov}x', 'reads': reads}
            row.update(summary(report))
            rows.append(row)
    return rows


def repeats(out):
    """Pjesa e mtADN-së me gjatësi R që fillon te baza 2.000 kopjohet edhe te bazat 8.000
    dhe 13.000, pra ADN-ja ka 3 kopje identike të saj. Një read brenda një kopjeje nuk
    tregon nga cila kopje vjen; matet deri në çfarë gjatësie ADN-ja rindërtohet ende saktë.
    Mutacionet e simuluara mund të bien edhe brenda një kopjeje, si te ADN-ja e vërtetë."""
    mtdna = read_genome(MTDNA)[1]  # vetëm bazat A, C, G, T (16.568)
    rows = []
    for length in REPEAT_LENGTHS:
        segment = mtdna[2000:2000 + length]
        genome = mtdna[:8000] + segment + mtdna[8000:13000] + segment + mtdna[13000:]
        genome_file = out / f'repeats_{length}.fasta'
        write_fasta(genome_file, [(f'mtADN_me_perseritje_{length}bp', genome)])
        reads = round(COVERAGE * len(genome) / READ_LENGTH)  # mbulimi mbetet 25x
        for seed in REPEAT_SEEDS:
            print(f'[përsëritjet] {length} bp, seed {seed}', flush=True)
            report = run_genome(out / f'repeats_{length}_seed{seed}',
                                ['--genome', str(genome_file), '--num-reads', str(reads),
                                 '--seed', str(seed)])
            if report:
                row = {'repeat_bp': length, 'seed': seed, 'genome_bp': len(genome),
                       'reads': reads, 'length_bp': report['reconstruction_length'],
                       'in_order': 'po' if report.get('parts_in_order') else 'jo'}
                row.update(summary(report))
                rows.append(row)
        # Kjo ADN ruhet edhe si reference.fasta te çdo provë, prandaj kopja e përkohshme fshihet.
        genome_file.unlink()
    return rows


def save(name, title, rows, out, markdown):
    """Ruan tabelën si CSV dhe e shton si tabelë Markdown."""
    columns = COLUMNS[name]
    with open(out / f'{name}.csv', 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow([key for key, title_ in columns])
        for row in rows:
            writer.writerow([row[key] for key, title_ in columns])
    markdown.append(f'## {title}')
    markdown.append('')
    markdown.append('| ' + ' | '.join(label for key, label in columns) + ' |')
    markdown.append('|' + ' --- |' * len(columns))
    for row in rows:
        markdown.append('| ' + ' | '.join('–' if row[key] is None else str(row[key])
                                         for key, label in columns) + ' |')
    markdown.append('')


def main():
    if hasattr(sys.stdout, 'reconfigure'):  # shkronjat shqipe edhe kur rezultati ruhet në skedar
        sys.stdout.reconfigure(encoding='utf-8')
        sys.stderr.reconfigure(encoding='utf-8')
    ap = argparse.ArgumentParser(description='Eksperimentet e projektit (shkallëzueshmëria etj.)')
    ap.add_argument('--only', default='all',
                    choices=['all', 'scalability', 'parameters', 'errors', 'coverage', 'repeats'])
    ap.add_argument('--sizes', default=','.join(str(s) for s in DEFAULT_SIZES),
                    help='Numrat e reads për shkallëzueshmërinë, të ndarë me presje')
    ap.add_argument('--output', default='results/experiments')
    args = ap.parse_args()
    try:
        sizes = [int(size) for size in args.sizes.split(',')]
    except ValueError:
        ap.error('--sizes duhet të jetë p.sh. 1000,5000,20000')
    longest = max(sizes) * READ_LENGTH / COVERAGE
    if args.only in ('all', 'scalability') and longest > 1200000:
        ap.error(f'gjenomi i E. coli ka 1.200.000 baza; maksimumi është {1200000 * COVERAGE // READ_LENGTH} reads')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    markdown = ['# Rezultatet e eksperimenteve', '']
    if args.only in ('all', 'scalability'):
        save('scalability', '1. Shkallëzueshmëria (E. coli, mbulim 25x)',
             scalability(sizes, out), out, markdown)
    if args.only in ('all', 'parameters'):
        save('parameters', '2. Madhësia e k-merit dhe mbivendosja minimale (mtADN, 25x)',
             parameters(out), out, markdown)
    if args.only in ('all', 'errors'):
        save('errors', '3. Shkalla e gabimeve të leximit (mtADN, 25x)',
             error_rates(out), out, markdown)
    if args.only in ('all', 'coverage'):
        save('coverage', '4. Mbulimi (mtADN)', coverage(out), out, markdown)
    if args.only in ('all', 'repeats'):
        save('repeats', '5. Përsëritjet (mtADN me 3 kopje të së njëjtës pjesë, 25x)',
             repeats(out), out, markdown)
    # Me --only ekzekutohet vetëm një eksperiment, prandaj tabela ruhet në skedar më vete,
    # që experiments.md me të gjitha tabelat të mos mbishkruhet.
    name = 'experiments.md' if args.only == 'all' else f'experiments_{args.only}.md'
    (out / name).write_text('\n'.join(markdown), encoding='utf-8')
    print()
    print('\n'.join(markdown))
    print(f'Tabelat u ruajtën te {out / name}')


if __name__ == '__main__':
    main()
