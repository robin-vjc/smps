"""Pinned public benchmark selection; downloaded data stays outside version control."""

from dataclasses import dataclass
import hashlib
import os
from pathlib import Path
import shutil
from zipfile import ZipFile


ARCHIVES = {
    'sizes': ('https://www2.isye.gatech.edu/~sahmed/siplib/sizes/sizes.zip',
              '070bd86f5d89014a0c694fe4a95da44a808c5a37ad53b5e20f860da0b46e30d4'),
    'sslp': ('https://www2.isye.gatech.edu/~sahmed/siplib/sslp/sslp.zip',
             'cb3e70e2604e3c4251c98c70d3990ceeace6dc1f2e69d1811fa8e936b28bc280'),
    'posts': ('https://users.iems.northwestern.edu/~jrbirge/stoprobs/posts/posts.zip',
              'dd2317b528e3048d9b475b30db6f8cbe161a5f8dc6908864c47bf58bb87b37ec'),
    'electric': ('https://www4.uwsp.edu/math/afelt/slptestset/electric.zip',
                 '318388f1c0b814880356b6885f739291fe33ee03a7f5b58348de5a1807944998'),
    'chem': ('https://www4.uwsp.edu/math/afelt/slptestset/chem.zip',
             '4e0bc8a2e01636ad63d9b4d67171463b3918ac6b6f2111952c93e339e17e20ca'),
    'bonds': ('https://www4.uwsp.edu/math/afelt/slptestset/bonds.zip',
              'ca8ebe46ea4e649651b4b17d5067049e423b1158d3801e9b8c2d1465673adca5'),
}


@dataclass(frozen=True)
class Benchmark:
    name: str
    collection: str
    archive: str
    members: tuple[str, str, str]
    stages: int = 0
    scenarios: int = 0
    rows: int = 0
    columns: int = 0
    integers: int = 0
    objective: float | None = None
    error: str | None = None
    transpose_time: bool = False


BENCHMARKS = (
    Benchmark('sizes5', 'SIPLIB', 'sizes', ('sizes.cor', 'sizes.tim', 'sizes5.sto'),
              2, 5, 186, 450, 60, transpose_time=True),
    Benchmark('sizes3-rounded', 'SIPLIB', 'sizes', ('sizes.cor', 'sizes.tim', 'sizes3.sto'),
              error='root must have probability one', transpose_time=True),
    Benchmark('sslp-5-25-50', 'SIPLIB', 'sslp',
              ('sslp/sslp_5_25_50.cor', 'sslp/sslp_5_25_50.tim', 'sslp/sslp_5_25_50.sto'),
              error='Name does not match'),
    Benchmark('pltexp-2-6', 'POSTS', 'posts',
              ('pltexp/pltexpA2.cor', 'pltexp/pltexpA2.tim', 'pltexp/pltexpA2_6.sto'),
              2, 6, 686, 1820, objective=-9.479354),
    Benchmark('pltexp-3-6', 'POSTS', 'posts',
              ('pltexp/pltexpA3.cor', 'pltexp/pltexpA3.tim', 'pltexp/pltexpA3_6.sto'),
              3, 36, 4430, 11612, objective=-13.969368),
    Benchmark('pltexp-2-16-rounded', 'POSTS', 'posts',
              ('pltexp/pltexpA2.cor', 'pltexp/pltexpA2.tim', 'pltexp/pltexpA2_16.sto'),
              error='probabilities do not sum to one'),
    Benchmark('pltexp-3-thin', 'POSTS', 'posts',
              ('pltexp/pltexpA3.cor', 'pltexp/pltexpA3.tim', 'pltexp/pltexpB3_6.sto'),
              error='probabilities do not sum to one'),
    Benchmark('portfolio-posts', 'POSTS', 'posts',
              ('sg/sgpf5y3.cor', 'sg/sgpf5y3.tim', 'sg/sgpf5y3.sce'),
              error='Illegal record in STOCH file'),
    Benchmark('lands-indep', 'Felt', 'electric',
              ('electric/LandS.cor', 'electric/LandS.tim', 'electric/LandS.sto'),
              2, 3, 23, 40),
    Benchmark('lands-blocks', 'Felt', 'electric',
              ('electric/LandS.cor', 'electric/LandS.tim', 'electric/LandS_blocks.sto'),
              2, 3, 23, 40),
    Benchmark('chem', 'Felt', 'chem', ('chem/chem.cor', 'chem/chem.tim', 'chem/chem.sto'),
              2, 2, 130, 121),
    Benchmark('bonds-felt', 'Felt', 'bonds',
              ('bonds/sgpf3y3.cor', 'bonds/sgpf3y3.tim', 'bonds/sgpf3y3.sce'),
              error='Illegal record in STOCH file'),
)
SUPPORTED = tuple(case for case in BENCHMARKS if case.error is None)
REJECTED = tuple(case for case in BENCHMARKS if case.error is not None)


def cache_directory():
    return Path(os.environ.get('SMPS_BENCHMARK_DIR', Path(__file__).parents[1] / '.cache' / 'smps-benchmarks'))


def verify_archive(path, expected):
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError('SHA-256 mismatch for {}: expected {}, got {}'.format(path, expected, actual))


def archive_path(key):
    return cache_directory() / (key + '.zip')


def stage_benchmark(case, directory, *, transpose_time=None):
    archive = archive_path(case.archive)
    verify_archive(archive, ARCHIVES[case.archive][1])
    directory.mkdir(parents=True, exist_ok=True)
    with ZipFile(archive) as source:
        for suffix, member in zip(('.cor', '.tim', '.sto'), case.members):
            info = source.getinfo(member)
            if info.file_size > 8_000_000:
                raise ValueError('Benchmark member exceeds the extraction size limit: ' + member)
            (directory / ('model' + suffix)).write_bytes(source.read(info))
    repair = case.transpose_time if transpose_time is None else transpose_time
    if repair:
        path = directory / 'model.tim'
        lines = path.read_text(encoding='latin-1').splitlines()
        path.write_text('\n'.join(
            '    {} {} {}'.format(words[1], words[0], words[2])
            if len(words := line.split()) == 3 else line for line in lines
        ) + '\n', encoding='latin-1')
    return directory / 'model'


def read_core(basename, directory):
    import gurobipy as gb

    path = directory / 'reference.mps'
    shutil.copyfile(str(basename) + '.cor', path)
    return gb.read(str(path))
