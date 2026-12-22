"""Sample leading reads from the matched uvCLAP hDHX9 replicate A runs.

Streams the ENA FASTQ for each run and keeps only the first --max-reads records per
mate. Output goes to $CHEM_DATA/reads/<protocol>/<run>/ with a MANIFEST.tsv; nothing
is written to the checkout.

    python3 sample_ena_reads.py [--max-reads 200000] [RUN ...]
"""
import argparse
import gzip
import hashlib
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from storage import data_root

PROTOCOL = 'uvclap__10.1038+s41467-018-03575-4'
DEFAULT_RUNS = ('SRR3997085', 'SRR3997086', 'SRR3997087')


def url(run, mate):
    return (f'https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/00{run[-1]}/{run}/'
            f'{run}_{mate}.fastq.gz')


def sample(run, mate, max_reads, out):
    source = url(run, mate)
    target = out / f'{run}_{mate}.head.fastq'
    with urllib.request.urlopen(source, timeout=120) as response, \
            gzip.GzipFile(fileobj=response) as reads, target.open('wb') as handle:
        for index, line in enumerate(reads):
            if index >= 4 * max_reads:
                break
            handle.write(line)
    digest = hashlib.md5(target.read_bytes()).hexdigest()
    return target.name, source, target.stat().st_size, digest


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('runs', nargs='*', default=DEFAULT_RUNS)
    parser.add_argument('--max-reads', type=int, default=200000)
    args = parser.parse_args()
    for run in args.runs:
        out = data_root() / 'reads' / PROTOCOL / run
        out.mkdir(parents=True, exist_ok=True)
        rows = [sample(run, mate, args.max_reads, out) for mate in (1, 2)]
        with (out / 'MANIFEST.tsv').open('w') as manifest:
            manifest.write('file\turl\tbytes\tmd5\twhat\n')
            for name, source, size, digest in rows:
                manifest.write(f'{name}\t{source}\t{size}\t{digest}\t'
                               f'first {args.max_reads} records, untrimmed ENA FASTQ\n')
        print(out)


if __name__ == '__main__':
    main()
