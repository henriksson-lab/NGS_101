"""Sample run metadata and leading reads from the Duplex Pro-Seq BioStudies deposit.

S-BSST191 stores whole MiSeq run folders as large ZIP archives. This script reads
only the central directory, the run XML/sample sheet and the first reads of each
Undetermined FASTQ through HTTP range requests. Output goes under
$CHEM_DATA/reads/<protocol>/<run>/ with a MANIFEST.tsv; nothing is written to
the checkout.

    python3 sample_biostudies_runs.py [--max-reads 20000] [RUN ...]
"""
import argparse
import io
import os
import sys
import time
import urllib.request
import zipfile
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from storage import data_root

PROTOCOL = 'duplex-pro-seq__10.1371+journal.pone.0204265'
BASE = 'https://ftp.ebi.ac.uk/biostudies/fire/S-BSST/S-BSSTxxx191/S-BSST191/Files/u/'
DEFAULT_RUNS = ('170515_M01171_0134_000000000-D2LBV',)
METADATA = ('RunInfo.xml', 'runParameters.xml', 'SampleSheet.csv')


def _get(request):
    for _ in range(8):
        try:
            return urllib.request.urlopen(request, timeout=60)
        except OSError as error:
            failure = error
            time.sleep(5)
    raise failure


class RangeFile(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos = url, 0
        head = _get(urllib.request.Request(url, method='HEAD'))
        self.size = int(head.headers['Content-Length'])

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self, offset, whence=0):
        self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
        return self.pos

    def tell(self):
        return self.pos

    def readinto(self, buffer):
        if self.pos >= self.size:
            return 0
        end = min(self.size, self.pos + len(buffer)) - 1
        data = _get(urllib.request.Request(
            self.url, headers={'Range': f'bytes={self.pos}-{end}'})).read()
        buffer[:len(data)] = data
        self.pos += len(data)
        return len(data)


def sample(run, max_reads):
    url = BASE + run + '.zip'
    out = data_root() / 'reads' / PROTOCOL / run
    out.mkdir(parents=True, exist_ok=True)
    archive = zipfile.ZipFile(io.BufferedReader(RangeFile(url), buffer_size=1 << 16))
    rows = []
    for info in archive.infolist():
        name = info.filename.split('/')[-1]
        if info.filename.count('/') == 1 and name in METADATA:
            data = archive.read(info)
            what = 'run metadata'
        elif 'Undetermined' in name and name.endswith('.fastq.gz'):
            raw = archive.open(info).read(max(1 << 20, max_reads * 400))
            text = zlib.decompressobj(31).decompress(raw).decode()
            lines = text.split('\n')[:4 * max_reads]
            lines = lines[:len(lines) // 4 * 4]
            data = ('\n'.join(lines) + '\n').encode()
            name = name.replace('.gz', f'.head{len(lines) // 4}')
            what = f'first {len(lines) // 4} reads'
        else:
            continue
        (out / name).write_bytes(data)
        rows.append((name, f'{url}#{info.filename}', str(len(data)), what))
    with open(out / 'MANIFEST.tsv', 'w') as handle:
        handle.write('file\tsource\tbytes\twhat\n')
        handle.writelines('\t'.join(row) + '\n' for row in rows)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('runs', nargs='*', default=DEFAULT_RUNS)
    parser.add_argument('--max-reads', type=int, default=20000)
    args = parser.parse_args()
    for run in args.runs:
        print(sample(run, args.max_reads))


if __name__ == '__main__':
    main()
