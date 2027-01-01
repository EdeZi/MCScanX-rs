"""Supply the build compiler's runtime only to C++ children of GENESPACE."""
import os
from pathlib import Path


def engine_env(engine):
    directory = os.environ.get("MC_CXX_LIBDIR")
    if engine not in ("control", "upstream") or not directory:
        return None  # inherit the caller's environment
    if not (Path(directory) / "libstdc++.so.6").is_file():
        raise FileNotFoundError(f"No libstdc++.so.6 in {directory}")
    env = os.environ.copy()
    old = env.get("LD_LIBRARY_PATH")
    env["LD_LIBRARY_PATH"] = directory + (os.pathsep + old if old else "")
    return env
