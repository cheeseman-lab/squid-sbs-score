"""Find and load Squid fields laid out as `<acq>/0/<well>_<fov>_0_<channel>.tiff`."""

import re
from pathlib import Path

import numpy as np
import tifffile

from squid_sbs_score import CHANNELS

FIELD_RE = re.compile(r"([A-Z]\d+)_(\d+)_0_DAPI\.tiff$")


def image_dir(acq: str | Path) -> Path:
    """Return the folder holding the tiffs, given an acquisition folder or its `0` subfolder."""
    acq = Path(acq)
    return acq / "0" if (acq / "0").is_dir() else acq


def list_fields(acq: str | Path, wells: list[str] | None = None) -> list[tuple[str, int]]:
    """List (well, fov) pairs that have all five channel images."""
    folder = image_dir(acq)
    fields = []
    for f in folder.glob("*_0_DAPI.tiff"):
        m = FIELD_RE.search(f.name)
        if not m or (wells and m.group(1) not in wells):
            continue
        well, fov = m.group(1), int(m.group(2))
        if all((folder / f"{well}_{fov}_0_{c}.tiff").exists() for c in CHANNELS):
            fields.append((well, fov))
    return sorted(fields)


def pick_fields(fields: list[tuple[str, int]], n: int | None) -> list[tuple[str, int]]:
    """Take n fields spread evenly over the sorted list; all of them if n is None."""
    if n is None or n >= len(fields):
        return fields
    idx = np.linspace(0, len(fields) - 1, n).round().astype(int)
    return [fields[i] for i in sorted(set(idx))]


def load_field(acq: str | Path, well: str, fov: int, crop: int | None = None) -> np.ndarray:
    """Load one field as (CHANNEL, I, J) in DAPI, G, T, A, C order; optional centre crop in px."""
    folder = image_dir(acq)
    data = np.array([tifffile.imread(folder / f"{well}_{fov}_0_{c}.tiff") for c in CHANNELS])
    if crop and crop < min(data.shape[1:]):
        i0, j0 = (data.shape[1] - crop) // 2, (data.shape[2] - crop) // 2
        data = data[:, i0 : i0 + crop, j0 : j0 + crop]
    return data
