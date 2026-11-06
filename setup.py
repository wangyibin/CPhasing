"""Optional native inversion scorer; NumPy remains the portable fallback."""
from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext


class InversionBuildExt(build_ext):
    def build_extensions(self):
        if self.compiler.compiler_type == "msvc":
            flags = ["/O2", "/fp:strict"]
        else:
            # Reassociation or fused multiply-add changes score ties and audits.
            flags = ["-O3", "-std=c11", "-fno-fast-math", "-ffp-contract=off",
                     "-fexcess-precision=standard"]
        for extension in self.extensions:
            extension.extra_compile_args = flags
        super().build_extensions()


setup(
    ext_modules=[Extension(
        "cphasing.algorithms.inversion._native",
        ["cphasing/algorithms/inversion/_native.c",
         "cphasing/algorithms/inversion/_scan.c",
         "cphasing/algorithms/inversion/_input.c"],
        depends=["cphasing/algorithms/inversion/_scan.h", "cphasing/algorithms/inversion/_input.h"],
        optional=True,
    )],
    cmdclass={"build_ext": InversionBuildExt},
)
