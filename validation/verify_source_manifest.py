#!/usr/bin/env python3
"""Verify byte identity of the original CGQTG F1/F2 manuscript figure sources.

Checks Git blob SHA-1 (object-header + full content) and source sizes for all
public source scripts, historical reference PNGs and data that have been staged.
No private repository access is required. Does not verify missing large blobs.
"""
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[1]
manifest=json.loads((ROOT/"validation"/"SOURCE_MANIFEST.json").read_text())
fail=[]
for item in manifest["source_files"]:
    path=ROOT/item["public_path"]
    if not path.is_file():
        fail.append(item["public_path"]+": MISSING")
        continue
    content=path.read_bytes()
    blob=hashlib.sha1(f"blob {len(content)}\0".encode()+content).hexdigest()
    if (blob,len(content))!=(item["git_blob_sha1"],item["bytes"]):
        fail.append(item["public_path"]+": MODIFIED")
print("Original source blob identity verified:",len(manifest["source_files"])-len(fail),
      "/",len(manifest["source_files"]))
if fail: raise SystemExit("\n".join(fail))
print("PASS_SOURCE_BLOB_IDENTITY (not proof of physical correctness or full manuscript reproducibility)")
