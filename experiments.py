import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ECOLI = HERE / 'ecoli_K12_1200kb.fasta'  # 1.200.000 bazat e para të E. coli K-12 (NC_000913.3)
MTDNA_LENGTH = 16568                       # mtADN pa 'N'-në
COVERAGE = 25                              # i njëjti mbulim për çdo madhësi
READ_LENGTH = 115                          # gjatësia mesatare e reads (si te genome.py)
MTDNA_READS = 3602                         # reads për mtADN me mbulim 25x
DEFAULT_SIZES = [1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000]

# Kolonat e tabelave: (çelësi, titulli).
COMMON = [('time_s', 'Koha (s)'), ('memory_mib', 'Memoria (MiB)'),
          ('candidate_pairs', 'Çifte kandidate'), ('alignments', 'Krahasime DP'),
          ('reads_used_pct', 'Reads të përdorura (%)'), ('accuracy_pct', 'Saktësia (%)'),
          ('edit_distance', 'Edit distance'), ('mutations', 'Mutacione')]
COLUMNS = {
    'scalability': [('reads', 'Reads'), ('genome_bp', 'ADN (bp)'), ('time_s', 'Koha (s)'),
                    ('ms_per_read', 'ms / read'), ('memory_mib', 'Memoria (MiB)'),
                    ('candidate_pairs', 'Çifte kandidate'), ('alignments', 'Krahasime DP'),
                    ('naive', 'Krahasime pa indeks'), ('avoided_pct', 'Të shmangura (%)'),
                    ('fraction_pct', 'ADN e rindërtuar (%)'), ('accuracy_pct', 'Saktësia (%)'),
                    ('edit_distance', 'Edit distance'), ('mutations', 'Mutacione')],
    'parameters': [('k', 'k'), ('min_overlap', 'Mbivendosja min.')] + COMMON,
    'errors': [('error_rate_pct', 'Gabime leximi (%)')] + COMMON,
    'coverage': [('coverage', 'Mbulimi'), ('reads', 'Reads')] + COMMON,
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