"""Read one immutable NCBI parent/merged snapshot for native lineage checks."""
from __future__ import annotations

import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from .config_loader import config
from .input_contract import InputValidationError


class Taxonomy:
    def __init__(self, directory: Path):
        parents = directory / "parents.npy"
        merged = directory / "merged.json"
        self.parents = np.load(parents, mmap_mode="r", allow_pickle=False)
        if (self.parents.ndim != 1 or self.parents.dtype.kind not in "iu"
                or len(self.parents) < 2 or self.parents[1] != 1
                or self.parents.min() < 0 or self.parents.max() >= len(self.parents)):
            raise ValueError("Invalid NCBI parent index.")
        aliases = json.loads(merged.read_bytes())
        if not isinstance(aliases, dict) or any(
            not key.isdecimal() or type(value) is not int or value <= 0 for key, value in aliases.items()
        ):
            raise ValueError("Invalid NCBI merged IDs.")
        self.merged = {int(key): value for key, value in aliases.items()}
        digest = hashlib.sha256()
        for path in (parents, merged):
            with path.open("rb") as stream:
                digest.update(hashlib.file_digest(stream, "sha256").digest())
        self.generation = digest.hexdigest()

    @lru_cache(maxsize=16384)
    def lineage(self, taxid: int | None) -> tuple[int, ...]:
        """Resolve aliases. Root, synthetic constructs and broken paths give no evidence."""
        seen = set()
        while taxid in self.merged:
            if taxid in seen:
                return ()
            seen.add(taxid)
            taxid = self.merged[taxid]
        path = []
        while taxid != 1:
            if (not taxid or not 0 < taxid < len(self.parents)
                    or taxid == 32630 or taxid in seen):
                return ()
            seen.add(taxid)
            path.append(taxid)
            taxid = int(self.parents[taxid])
        return tuple(path)

    def incompatible(self, source: int | None, target: int | None) -> bool:
        left, right = self.lineage(source), self.lineage(target)
        return bool(left and right and left[0] not in right and right[0] not in left)


@lru_cache(maxsize=2)
def _load(directory: Path, signatures: tuple) -> Taxonomy:
    return Taxonomy(directory)


def configured_taxonomy() -> Taxonomy | None:
    path = config.get("taxonomy_path")
    if not path:
        return None
    try:
        directory = Path(path).resolve()
        files = [(directory / name).stat() for name in ("parents.npy", "merged.json")]
        return _load(directory, tuple((s.st_ino, s.st_size, s.st_ctime_ns) for s in files))
    except (OSError, ValueError, TypeError, EOFError, AttributeError) as exc:
        raise InputValidationError(
            "INVALID_TAXONOMY", "Configured taxonomy requires a valid parents.npy and merged.json."
        ) from exc
