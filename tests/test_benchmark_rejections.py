import hashlib

import pytest

from smps.read import StochasticModel
from tests.benchmarks import BENCHMARKS, REJECTED, stage_benchmark

pytestmark = pytest.mark.benchmark


@pytest.mark.parametrize('case', REJECTED, ids=lambda case: case.name)
def test_documented_archive_limitations_are_explicit(case, benchmark_cache, tmp_path):
    basename = stage_benchmark(case, tmp_path)
    before = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in tmp_path.iterdir()}
    with pytest.raises(ValueError, match=case.error):
        StochasticModel(str(basename))
    assert {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in tmp_path.iterdir()} == before


def test_unmodified_siplib_time_markers_are_not_silently_repaired(benchmark_cache, tmp_path):
    case = next(case for case in BENCHMARKS if case.name == 'sizes5')
    basename = stage_benchmark(case, tmp_path, transpose_time=False)
    with pytest.raises(ValueError, match='Period could not be found'):
        StochasticModel(str(basename))
    corrected = stage_benchmark(case, tmp_path / 'corrected')
    for suffix in ('.cor', '.sto'):
        assert basename.with_suffix(suffix).read_bytes() == corrected.with_suffix(suffix).read_bytes()
    markers = [line.split() for line in corrected.with_suffix('.tim').read_text().splitlines()
               if len(line.split()) == 3]
    assert markers == [['Z01JJ01', 'D01JJ01', 'STAGE-1'], ['Z01JJ02', 'D01JJ02', 'STAGE-2']]
