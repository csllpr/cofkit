"""Build a new standalone COFKit topology directory from pinned RCSR exports.

Run from a checkout with COFKit's dependencies. No previous CGD directory,
index, PORMAKE distribution or external topology ZIP is used as input.
See docs/RCSR_TOPOLOGIES.md for selection and compatibility rules.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://raw.githubusercontent.com/rcsr-net/RCSR-content"
LEGACY = "104373cd3ecae76b77ca130802b3bf624afddc20"
JUNE = "580316c9352b747f5c309a93acd21a3a2b4034a3"
PLANES = "RCSRnets-2019-06-01.cgd"
VOLUME = "RCSRnets.cgd"
ORBITS = "3dall.txt"


@dataclass(frozen=True)
class Source:
    path: str
    sha256: str

    def read(self, directory: Path | None) -> bytes:
        if directory is None:
            with urlopen(f"{BASE}/{self.path}", timeout=180) as response:
                data = response.read()
        else:
            data = (directory / Path(self.path).name).read_bytes()
        if hashlib.sha256(data).hexdigest() != self.sha256:
            raise ValueError(f"Unexpected SHA-256 for {self.path}. Preserve original line endings.")
        return data


SOURCES = {
    PLANES: Source(f"{JUNE}/public/downloads/{PLANES}",
                   "1b089dd3c6bb55b4d28a3b676da39c681b88de1a4b877e774e18060ddc217d14"),
    VOLUME: Source(f"{LEGACY}/public/downloads/{VOLUME}",
                   "14ac4d1c32f6aed4bc06ad26ad5a545144740f88a56ebb4e0c2059a3717b7493"),
    ORBITS: Source(f"{LEGACY}/public/data/{ORBITS}",
                   "59b8c29b6676d5a1fc3cd2bece13eb6743db86f44a66ee1a75edd4a3d277310c"),
}

# Restrict each setting to z=0 and project to xy. The resulting affine
# operations must equal the corresponding Gavrog plane group, including glides.
XY_GROUP = {
    "p1": "P11m", "p2": "P112/m", "pm": "Pm11", "pg": "Pb11", "cm": "Cm11",
    "p2mm": "Pmmm", "p2mg": "Pmam", "p2gg": "Pbam", "c2mm": "Cmmm",
    "p4": "P4/m", "p4mm": "P4/mmm", "p4gm": "P4/mbm",
    "p3": "P-6", "p3m1": "P-6m2", "p31m": "P-62m",
    "p6": "P6/m", "p6mm": "P6/mmm",
}
# The supplemental plane records follow the first 3D block in the June file.
# Opt in explicitly to avoid widening default enumeration.
ADDITIONAL_LAYERS = {"bil", "dhe", "dhf", "dhg", "dhh", "hbt", "hnf", "jvh"}
# Preserve the text of the old net definitions, repairing only damaged labels.
CLEAN_NAME = {'"xby; xby"': "xby", '"rae CGD2014-2-"': "rae", '"rkf': "rkf", '"zbr': "zbr"}
EXCLUDED = {
    "lcw_component_3": "One-periodic component",
    "llw-z": "Zero-displacement self-loop in the historical definition",
    "moo-a": "Outside historical roster, alternate atom syntax",
    "dng": "Outside historical roster",
    "snv-x*": "Outside historical roster",
    "yfp": "Outside historical roster, joined to the end of yfo",
}
# Same abstract graph under a different June identifier. No automatic renames:
# legacy labels can distinguish decoration, embeddings and interpenetration.
JUNE_KEYS = {
    "ast-a": "ats-a", "bcu-b": "bcu", "bph": "raa", "cds-b": "cds",
    "cua-d": "cal-d", "cuz": "eye", "dnadnj-a": "dna", "dnv": "dnc",
    "eta-c": "eta", "fff-a": "tfy-a", "fnf": "dnf", "ftee-a": "tee-a",
    "mhq": "ftw", "nia-a-d": "nia-d-a", "raf": "raa", "rag": "rab",
    "sod-b": "sod", "test-": "dnb", "twf-t": "ftw-t", "xbo": "zbd", "ydq": "ydq-a",
}


def records(raw: bytes):
    # Retain record order, including repeated IDs. The older file joins the
    # END of yfo and the CRYSTAL of yfp. Split before reading either record.
    text = raw.decode("utf-8").replace("\r\n", "\n").replace("ENDCRYSTAL", "END\nCRYSTAL")
    for block in re.finditer(r"^[ \t]*CRYSTAL[ \t]*$.*?^END[ \t]*$", text, re.I | re.M | re.S):
        body = block.group().strip() + "\n"
        name = re.search(r"^[ \t]*NAME[ \t]+(.+)$", body, re.I | re.M)
        cell = re.search(r"^[ \t]*CELL[ \t]+(.+)$", body, re.I | re.M)
        if not name:
            raise ValueError("Unnamed RCSR record")
        yield name[1].strip(), len(cell[1].split()) if cell else 0, body


def lift_layer(block: str) -> str:
    """Embed the plane in xy with a unit dummy c, without wrapping edge images."""
    lines = []
    vertex = 0
    for line in block.splitlines():
        key, *fields = line.split()
        key = key.upper()
        if key in ("CRYSTAL", "END"):
            lines.append(key)
            continue
        if key == "GROUP":
            fields = [XY_GROUP[fields[0]]]
        elif key == "CELL":
            a, b, gamma = fields
            fields = [a, b, "1.00000", "90.0000", "90.0000", gamma]
        elif key == "NODE":
            vertex += 1
            _, degree, x, y = fields
            fields = [str(vertex), degree, x, y, "0.00000"]
        elif key == "EDGE":
            x, y, u, v = fields
            fields = [x, y, "0.00000", u, v, "0.00000"]
        elif key == "#" and fields[0] == "EDGE_CENTER":
            lines.append("# " + " ".join(fields + ["0.00000"]))
            continue
        elif key != "NAME":
            raise ValueError(f"Unexpected plane record: {line}")
        lines.append(f"  {key} " + " ".join(fields))
    return "\n".join(lines) + "\n"


def orbit_edges(name, vertices, centers):
    """Choose explicit representatives for the four supplementary 3D nets.

    EDGE_CENTER alone has no endpoints for COFKit. Use vertex orbits or
    reflect a known endpoint about its midpoint. Preserve integer images.
    """
    origin = vertices[0]
    if name == "bcu-b":
        yield origin, vertices[1]
    elif name == "cds-b":
        for midpoint in centers:
            yield origin, tuple(2*m - x for m, x in zip(midpoint, origin, strict=True))
    elif name == "sod-b":
        # Pm-3n: use the edge with midpoint (1/2-z, 1/2-y, 1/2-x).
        x, y, z = vertices[1]
        u, v, w = origin
        half = Decimal("0.5")
        yield ((y-half, half-x, z+half), (w+half-1, v+half, half-u))
    elif name == "eta-c":
        # P6(2)22. Pair a site with the translated twofold mate, then
        # with the 120-degree screw mate at z+2/3 (two components).
        x, y, z = origin
        yield (x, y-1, z), (1-x, 1-y, z)
        yield origin, (1-y, 1+x-y, z+Decimal(2)/3)
    else:
        raise ValueError(name)


def supplemental_records(raw: bytes) -> dict[str, str]:
    result = {}
    for block in re.split(r"(?m)^start\s*$", raw.decode("latin-1")):
        rows = [s.partition("!")[0].strip() for s in block.strip().splitlines()]
        if len(rows) < 2 or rows[1] not in {"bcu-b", "cds-b", "sod-b", "eta-c"}:
            continue
        name = rows[1]
        first = next(i for i, s in enumerate(rows) if re.fullmatch(r"V1\s+\d+", s))
        group = rows[first-3].split()[0].replace("(", "").replace(")", "")
        lines = ["CRYSTAL", f"  NAME {name}", f"  GROUP {group}", "  CELL " + " ".join(rows[first-2].split())]
        vertices, centers = [], []
        for i, row in enumerate(rows):
            m = re.fullmatch(r"([VE])(\d+)\s+(\d+)", row)
            if not m:
                continue
            xyz = rows[i+1].split()
            point = tuple(map(Decimal, xyz))
            if m[1] == "V":
                vertices.append(point)
                lines.append(f"  NODE {m[2]} {m[3]} " + " ".join(xyz))
            else:
                centers.append(point)
        for start, end in orbit_edges(name, vertices, centers):
            lines.append("  EDGE " + " ".join(f"{x:.5f}" for x in start+end))
        result[name] = "\n".join(lines + ["END", ""])
    return result


def generate(inputs: Path | None, output: Path, extra_layers: bool) -> None:
    from cofkit.topology_data import build_workspace_topology_index_payload

    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    data = {key: source.read(inputs) for key, source in SOURCES.items()}
    layers, volumes = {}, {}
    for name, arity, block in records(data[PLANES]):
        if arity == 3 and (extra_layers or name not in ADDITIONAL_LAYERS):
            layers[name] = lift_layer(block)
        elif name == "koh":
            # The June release supplies explicit EDGE endpoints for koh.
            volumes[name] = block
    for raw_name, arity, block in records(data[VOLUME]):
        if arity != 6 or raw_name in EXCLUDED:
            continue
        name = CLEAN_NAME.get(raw_name, raw_name)
        if raw_name != name:
            block = block.replace("NAME " + raw_name, "NAME " + name, 1)
        # Later entries win for the four repeated volume IDs in this snapshot.
        volumes[name] = block
    extra = supplemental_records(data[ORBITS])
    volumes.update(extra)
    if layers.keys() & volumes.keys():
        raise ValueError("Ambiguous dimensionality for a topology ID")
    trees = {"2D": layers, "3D": volumes}
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "topologies"
        for dim, tree in trees.items():
            folder = stage / dim.lower()
            folder.mkdir(parents=True)
            for name, block in tree.items():
                if not re.fullmatch(r"[a-z0-9_-]+", name):
                    raise ValueError(f"Unsafe topology ID {name!r}")
                (folder / f"{name}.cgd").write_bytes(block.encode("utf-8"))
        index = build_workspace_topology_index_payload(stage)
        # This indexer normally skips unreadable input. Never publish a partial catalog.
        if len(index["entries"]) != len(layers)+len(volumes) or any(
            {e["id"] for e in index["entries"] if e["dimensionality"] == dim} != set(tree)
            for dim, tree in trees.items()
        ):
            raise ValueError("Generated CGDs and index IDs disagree")
        archives = {"2D": PLANES, "3D": VOLUME}
        metadata = {
            "format_version": 2,
            "generator": "scripts/generate_rcsr_topologies.py",
            "archives_found": archives,
            "sources": {k: {"url": f"{BASE}/{s.path}", "sha256": s.sha256} for k, s in SOURCES.items()},
            "import_summary": {
                d: {"archive": archives[d], "imported_files": len(tree),
                    "indexed_topologies": len(tree), "skipped_files": 0}
                for d, tree in trees.items()
            },
            "skipped_files": {"2D": [], "3D": []},
            "optional_layers_omitted": sorted(ADDITIONAL_LAYERS - layers.keys()),
            "xy_settings": XY_GROUP,
            "volume_source_overrides": {**dict.fromkeys(extra, ORBITS), "koh": PLANES},
            "volume_exclusions": EXCLUDED,
            "volume_name_repairs": CLEAN_NAME,
            "volume_june_graph_ids": JUNE_KEYS,
            "volume_legacy_keys_only": ["msx", "pti", "tfm", "xay"],
            "notes": [
                "Counts are indexed IDs. Different decorations can share an underlying graph.",
                "June graph IDs describe component keys, never lookup aliases.",
                "The two tfz records are 3D only. The duplicate pry filename was never an independent ID.",
            ],
        }
        for filename, obj in (("index.json", index), ("import-metadata.json", metadata)):
            (stage / filename).write_bytes((json.dumps(obj, indent=2, sort_keys=True)+"\n").encode())
        stage.rename(output)
    print(f"Generated {len(layers)} 2D and {len(volumes)} 3D entries in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--inputs", type=Path, help="Directory containing the three pinned RCSR files")
    source.add_argument("--download", action="store_true", help="Fetch pinned files from the RCSR repository")
    parser.add_argument("--output", type=Path, required=True, help="New directory to create")
    parser.add_argument("--all-layers", action="store_true", help="Include the eight additional plane nets")
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT / "src"))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    generate(args.inputs, args.output, args.all_layers)
