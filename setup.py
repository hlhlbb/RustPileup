import shutil, sys, subprocess
from pathlib import Path
from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext


class CargoBuild(build_ext):
    def build_extension(self, ext):
        subprocess.run(["cargo", "build", "--release", "--locked"], check=True)
        output = Path(self.get_ext_fullpath(ext.name))
        output.parent.mkdir(parents=True, exist_ok=True)
        suffix = ".dylib" if sys.platform == "darwin" else ".so"
        binary = "hic_pileup.dll" if sys.platform == "win32" else "libhic_pileup" + suffix
        shutil.copyfile(Path("target/release") / binary, output)


setup(
    ext_modules=[Extension("_hic_kernel", sources=[])],
    cmdclass={"build_ext": CargoBuild},
)
