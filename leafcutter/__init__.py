from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("leafcutter")
except PackageNotFoundError:
    # running from a source checkout rather than an installed package
    __version__ = "unknown"
