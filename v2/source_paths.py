"""Check the archived v2/v3 solver files after moving the original study into v1."""
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# SHA-256 before and after adjusting only imports and source paths.
# All other scripts, including the original solvers in v1, must match byte for byte.
PATH_CHANGES = {
    "v2/cases.py": (
        "62f6fa879285c264b47909e38ca7687a5bf7cd1a96bdbacc5a41ebf6fb58938c",
        "1544578d4822dc61e230cc090a7a531ebeb1d442ebb13db48a38d555e50ff4c4",
    ),
    "v2/start.py": (
        "ad18c39630944ceb7989306bc3dcbd9eb2e0e7c9013dd59e030e8667ddb16986",
        "873a92d171d554654eff384a867217a795c7eefb4da20005d118d822df446ff7",
    ),
    "v3/equilibrium.py": (
        "5c5feaaead6e2a2e2f5df9f34feefdcc0f882c5a6553719bf9573e858ed61d0a",
        "16f28521d495d00b3a07b504498f14f8431ccc91d723effc029bb0d7d5aa8881",
    ),
    "v3/evolve.py": (
        "038bf12118def8b6b742615d22be698f2c81b209972f73f78ab3bf3c79071e04",
        "c1d13d4dfce8786824f4b5fb8330c5cee48a1db535d7c717698066ae879a2b51",
    ),
    "v3/reference.py": (
        "ddff728ae8904dd6ae5117c3977940416775a4e504d8b15886f4049b8a787404",
        "feec3f0a2844185335a0c3f85204be21492e60679326334ff3b4edfbd137f0f0",
    ),
}


def verified_sources(recorded):
    """Return current names and digests without modifying the original receipt."""
    result = {}
    for name, expected in recorded.items():
        path = Path(name)
        if path.is_absolute() or ".." in path.parts or path.drive:
            raise ValueError(f"Invalid source path: {name}")
        if len(path.parts) == 1:
            path = Path("v1") / path
        key = path.as_posix()
        actual = sha256((ROOT / path).read_bytes()).hexdigest()
        if actual != expected and PATH_CHANGES.get(key) != (expected, actual):
            raise ValueError(f"Source differs from the reference: {name}")
        if key in result:
            raise ValueError(f"Duplicate source: {key}")
        result[key] = actual
    return result
