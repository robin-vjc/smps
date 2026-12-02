from pathlib import Path

from setuptools.command.build_py import build_py


class BuildPy(build_py):
    def run(self):
        super().run()
        destination = Path(self.build_lib) / 'smps' / 'native'
        destination.mkdir(parents=True, exist_ok=True)
        for name in ('SMPSREAD.F90', 'FILEWRAPPER.F'):
            self.copy_file(str(Path(__file__).parent / 'docs' / name), str(destination / name))
