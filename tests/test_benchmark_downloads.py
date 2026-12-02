import hashlib
from io import BytesIO
from zipfile import ZipFile

import pytest

from tests import fetch_benchmarks
from tests.benchmarks import ARCHIVES, Benchmark, stage_benchmark


def payload():
    stream = BytesIO()
    with ZipFile(stream, 'w') as archive:
        for suffix in ('.cor', '.tim', '.sto'):
            archive.writestr('source' + suffix, b'original data\r\n')
        archive.writestr('../escaped.txt', b'must not be extracted')
    return stream.getvalue()


def test_download_checksums_cache_and_extracts_only_selected_members(tmp_path, monkeypatch):
    data = payload()
    monkeypatch.setenv('SMPS_BENCHMARK_DIR', str(tmp_path / 'cache'))
    monkeypatch.setitem(ARCHIVES, 'fixture', ('https://example.invalid/fixture.zip', hashlib.sha256(data).hexdigest()))
    calls = []

    def response(url, timeout):
        calls.append((url, timeout))
        return BytesIO(data)

    monkeypatch.setattr(fetch_benchmarks, 'urlopen', response)
    first = fetch_benchmarks.download('fixture')
    assert fetch_benchmarks.download('fixture') == first
    assert len(calls) == 1
    case = Benchmark('fixture', 'test', 'fixture', ('source.cor', 'source.tim', 'source.sto'))
    destination = tmp_path / 'extracted'
    stage_benchmark(case, destination)
    assert {path.name: path.read_bytes() for path in destination.iterdir()} == {
        'model' + suffix: b'original data\r\n' for suffix in ('.cor', '.tim', '.sto')
    }
    assert not (tmp_path / 'escaped.txt').exists()


def test_bad_download_is_not_promoted_into_cache(tmp_path, monkeypatch):
    monkeypatch.setenv('SMPS_BENCHMARK_DIR', str(tmp_path))
    monkeypatch.setattr(fetch_benchmarks, 'urlopen', lambda *args, **kwargs: BytesIO(b'wrong archive'))
    with pytest.raises(ValueError, match='SHA-256 mismatch'):
        fetch_benchmarks.download('electric')
    assert list(tmp_path.iterdir()) == []


def test_existing_corrupt_cache_is_reported_without_overwriting(tmp_path, monkeypatch):
    monkeypatch.setenv('SMPS_BENCHMARK_DIR', str(tmp_path))
    path = tmp_path / 'electric.zip'
    path.write_bytes(b'corrupt cached file')

    def unexpected_download(*args, **kwargs):
        pytest.fail('A corrupt cache must be reported, not silently downloaded again.')

    monkeypatch.setattr(fetch_benchmarks, 'urlopen', unexpected_download)
    with pytest.raises(ValueError, match='SHA-256 mismatch'):
        fetch_benchmarks.download('electric')
    assert path.read_bytes() == b'corrupt cached file'
