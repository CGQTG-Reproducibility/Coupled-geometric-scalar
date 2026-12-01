#!/usr/bin/env python3
"""Extract the reviewed historical public ZIP safely for direct Python execution.
Run `python reproduce.py --check` first to verify SHA256, CRC and trial counts.
"""
import pathlib
import zipfile
import reproduce
root=pathlib.Path(__file__).resolve().parent
reproduce.check()
with zipfile.ZipFile(reproduce.ZIP) as archive:
    for info in archive.infolist():
        path=pathlib.PurePosixPath(info.filename)
        if path.is_absolute() or ".." in path.parts or info.is_dir():
            raise ValueError(f"Unexpected ZIP entry: {info.filename}")
        if path.parts[0] not in ("historical",):
            continue  # docs and top-level scripts already tracked separately
        dest=root.joinpath(*path.parts)
        if dest.exists():
            if dest.read_bytes()!=archive.read(info):
                raise FileExistsError(f"Refusing to overwrite modified data: {dest}")
            continue
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(archive.read(info))
print("Verified and extracted original historical data/scripts into historical/")
