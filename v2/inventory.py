"""Write the original v2 archive receipt once, or verify it without any modifications."""
import argparse
import hashlib
import json
from pathlib import Path

from cases import BASE, HERE, RUNS, plan
from analyze import load, identify

RECEIPT = HERE / "analysis" / "inventory.json"


def summarize(path):
    files = sorted(p for p in path.rglob("*") if p.is_file())
    digest = hashlib.sha256()
    size = 0
    for p in files:
        with p.open("rb") as stream:
            content = hashlib.file_digest(stream, "sha256")
        digest.update(p.relative_to(path).as_posix().encode("utf8") + b"\0" + content.digest())
        size += p.stat().st_size
    cfg = load(path / "parameters.json")
    return dict(location=path.relative_to(BASE).as_posix(), revision=identify(cfg),
                settings=cfg, loading=load(path/"loading.json"), files=len(files),
                bytes=size, sha256=digest.hexdigest())


def inventory(create):
    if create and RECEIPT.exists():
        raise FileExistsError("Reference inventory already exists")
    expected = {} if create else load(RECEIPT)
    if not create and expected.keys() != plan().keys():
        raise ValueError("Archived and current case lists differ")
    result = {}
    for name in plan():
        path = RUNS / name
        if not (path/"complete.json").is_file():
            raise FileNotFoundError(f"Not validated: {path}")
        entry = summarize(path)
        if not create and entry != expected[name]:
            raise ValueError(f"Saved run has changed: {path}")
        result[name] = entry
        print(name,entry["files"],entry["bytes"],entry["revision"],flush=True)
    if create:
        with RECEIPT.open("x",encoding="utf8") as stream:
            json.dump(result,stream,indent=2)
            stream.write("\n")
    print("Total bytes",sum(e["bytes"] for e in result.values()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--create",action="store_true")
    inventory(cli.parse_args().create)
