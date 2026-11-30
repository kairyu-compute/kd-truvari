from setuptools import setup
from setuptools_rust import Binding, RustExtension

rust_extensions = [
    RustExtension(
        "kd_truvari._rust_core",
        path="crates/kd-truvari-core/Cargo.toml",
        binding=Binding.PyO3,
        py_limited_api=True,
        features=["extension-module"],
    )
]

setup(
    rust_extensions=rust_extensions,
    options={"bdist_wheel": {"py_limited_api": "cp311"}},
)
