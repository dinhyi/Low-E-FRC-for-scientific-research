"""Archive records for large, local-only data. Default mode is read-only."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path
from status import HERE,NAMES

ROOT = HERE.parent
RECEIPT = HERE/"analysis"/"archive.json"
REVISION = "0af14b1"


def read(p):
    return json.loads(p.read_text(encoding="utf8"))


def revision_file(name, revision=REVISION):
    content = subprocess.check_output(["git","show",f"{revision}:{name}"],cwd=ROOT)
    return hashlib.sha256(content).hexdigest()


def solver_revision(name, sources):
    if "v1/hill.py" not in sources:
        return REVISION
    if RECEIPT.exists():
        return read(RECEIPT)[name]["solver_revision"]
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def make_row(name):
    path = HERE/"runs"/name
    if read(path/"complete.json")["frames"]!=81:
        raise ValueError(name)
    cfg = read(path/"parameters.json")
    sources = dict(cfg["sources"])
    if "driver_sha256" in cfg:
        sources["v3/reference.py"] = cfg["driver_sha256"]
    revision = solver_revision(name, sources)
    for filename,expected in sources.items():
        if revision_file(filename, revision)!=expected:
            raise ValueError(f"Source hash differs from run: {filename}")
    files = sorted(p for p in path.rglob("*") if p.is_file())
    digest = hashlib.sha256()
    size = 0
    for p in files:
        with p.open("rb") as stream:
            content = hashlib.file_digest(stream,"sha256")
        digest.update(p.relative_to(path).as_posix().encode("utf8")+b"\0"+content.digest())
        size += p.stat().st_size
    return dict(directory=path.relative_to(ROOT).as_posix(),files=len(files),bytes=size,
                solver_revision=revision,sha256=digest.hexdigest(),parameters=cfg,
                loader=read(path/"loading.json"),results=read(path/"checks.json"),
                elapsed_s=read(path/"execution.json")["seconds"])


def run(create):
    if create and RECEIPT.exists():
        raise FileExistsError(RECEIPT)
    records = {name:make_row(name) for name in NAMES}
    if create:
        with RECEIPT.open("x",encoding="utf8") as out:
            json.dump(records,out,indent=2,allow_nan=False)
            out.write("\n")
    elif records!=read(RECEIPT):
        raise ValueError("Result folders changed since registration")
    print("Registered" if create else "Verified",
          sum(x["files"] for x in records.values()),"files,",
          sum(x["bytes"] for x in records.values()),"bytes")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create",action="store_true")
    run(parser.parse_args().create)
