"""Run explicitly with python -m tests.fetch_benchmarks; pytest never downloads."""

import argparse
from pathlib import Path
import tempfile
from urllib.request import urlopen

from tests.benchmarks import ARCHIVES, BENCHMARKS, archive_path, cache_directory, verify_archive


def download(key):
    url, checksum = ARCHIVES[key]
    destination = archive_path(key)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        verify_archive(destination, checksum)
        return destination
    with tempfile.TemporaryDirectory(dir=destination.parent) as temporary:
        path = Path(temporary) / 'download.zip'
        with urlopen(url, timeout=60) as response, path.open('wb') as output:
            size = 0
            while chunk := response.read(65536):
                size += len(chunk)
                if size > 30_000_000:
                    raise ValueError('Benchmark archive exceeds the download size limit: ' + url)
                output.write(chunk)
        verify_archive(path, checksum)
        path.replace(destination)
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--list', action='store_true', help='List the selection without downloading.')
    args = parser.parse_args()
    if args.list:
        for case in BENCHMARKS:
            print('{}: {} ({})'.format(case.name, case.collection, 'rejection' if case.error else 'solve'))
        return
    for key in ARCHIVES:
        print('{}: {}'.format(key, download(key)))
    print('Verified {} instances in {}. Tests use this cache offline.'.format(len(BENCHMARKS), cache_directory()))
    print('Felt requests an email describing use of his collection; see the source download page.')


if __name__ == '__main__':
    main()
