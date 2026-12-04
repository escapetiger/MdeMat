#!/usr/bin/env python3
"""Check the current checkout's layer boundaries, names and metadata.

This is a source check. Numerical tests and installed-package verification
remain separate MATLAB operations.
"""
from pathlib import Path
from collections import defaultdict
import argparse
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]
LAYERS = {"utils", "data", "internal", "common", "custom", "application"}
ENTRYPOINTS = {"experiments.m"}
FORBIDDEN = {
    "utils": LAYERS - {"utils"},
    "data": {"common", "custom", "application"},
    "internal": {"common", "custom", "application"},
    "common": {"custom", "application"},
    "entrypoint": LAYERS - {"application"},
}
REFERENCE = re.compile(r"\bmdemat\.([A-Za-z]\w*)(?:\.([A-Za-z]\w*))?")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def module(path):
    parts = path.relative_to(ROOT / "toolbox/+mdemat").parts
    if len(parts) == 1 and parts[0] in ENTRYPOINTS:
        return "entrypoint", ""
    layer = parts[0].removeprefix("+")
    name = parts[1].removeprefix("+") if len(parts) > 2 and parts[1].startswith("+") else ""
    return layer, name


def cycles(edges):
    graph = defaultdict(set)
    for source, target in edges:
        if source != target:
            graph[source].add(target)
    active, finished, stack, found = set(), set(), [], set()

    def visit(node):
        if node in active:
            ring = stack[stack.index(node):]
            rotations = [tuple(ring[i:] + ring[:i]) for i in range(len(ring))]
            found.add(min(rotations))
            return
        if node in finished:
            return
        active.add(node)
        stack.append(node)
        for target in sorted(graph[node]):
            visit(target)
        stack.pop()
        active.remove(node)
        finished.add(node)

    for node in sorted(dict(graph)):
        visit(node)
    return [list(ring) for ring in sorted(found)]


def audit():
    metadata = json.loads((ROOT / "toolbox/resources/toolbox.json").read_text())
    failures, sources, edges = [], {}, set()
    if not re.fullmatch(r"\d+\.\d+\.\d+", metadata.get("version", "")):
        failures.append("Toolbox version must use major.minor.patch.")
    files = sorted((ROOT / "toolbox/+mdemat").rglob("*.m"))
    for path in files:
        relative = path.relative_to(ROOT).as_posix()
        layer, name = module(path)
        if layer not in LAYERS and layer != "entrypoint":
            failures.append({"UnknownLayer": relative})
        sources[relative] = digest(path)
        for number, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
            if line.lstrip().startswith("%"):
                continue
            for ref in REFERENCE.finditer(line):
                target_layer, target_module = ref.groups()
                if target_layer in FORBIDDEN.get(layer, set()):
                    failures.append({"UpwardReference": relative, "Line": number,
                                     "Target": ref.group(0)})
                if layer == target_layer == "common" and name and target_module:
                    edges.add((name, target_module))
    rings = cycles(edges)
    if rings:
        failures.append({"CommonModuleCycles": rings})
    payload = [p.relative_to(ROOT).as_posix() for p in (ROOT / "toolbox").rglob("*") if p.is_file()]
    folded = defaultdict(list)
    for path in payload:
        folded[path.casefold()].append(path)
    collisions = [v for v in folded.values() if len(v) > 1]
    if collisions:
        failures.append({"WindowsPathCollisions": collisions})
    if not sources:
        failures.append("The production source tree is empty.")
    return {"Schema": "MdeMat.architectureAudit", "Version": 1,
            "ToolboxVersion": metadata.get("version"),
            "Status": "SOURCE_CHECKED" if not failures else "FAILED",
            "ProductionFiles": len(sources), "SourceSHA256": sources,
            "RootEntrypoints": sorted(ENTRYPOINTS),
            "CommonModuleEdges": [list(edge) for edge in sorted(edges) if edge[0] != edge[1]],
            "WindowsPathCollisions": collisions, "Failures": failures,
            "Scope": "Current source boundaries and portable names; not a numerical or release certification."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-write", action="store_true")
    parser.add_argument("--output", type=Path, default=ROOT / "outputs/checks/architecture.json")
    options = parser.parse_args()
    report = audit()
    if not options.no_write:
        options.output.parent.mkdir(parents=True, exist_ok=True)
        options.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ["Status", "ToolboxVersion", "ProductionFiles", "Failures"]}))
    return bool(report["Failures"])


if __name__ == "__main__":
    raise SystemExit(main())
