# Generating COFKit topology data from RCSR

The default catalog contains **192 planar and 2,401 three-dimensional IDs**. They are lookup identifiers, not a count of different abstract graphs or a guarantee of construction for a given pair. The installed package reads its own CGDs and index offline. The generator is a maintainer tool. It never imports a PORMAKE database or a third-party 2D archive.

## Regenerate in a new directory

From a checkout with the project dependencies available, choose one of the following. Use a different output directory for each run.

```sh
uv run --locked python scripts/generate_rcsr_topologies.py --download --output out/rcsr
uv run --locked python scripts/generate_rcsr_topologies.py --inputs /path/to/rcsr --output out/rcsr-offline
```

For offline generation place the three files below under their original basenames. Preserve the raw bytes, including mixed line endings. The generator verifies the source SHA-256 values before parsing. A source update requires a deliberate change to these pins and a review of the affected names.

| Input | Use |
|---|---|
| [RCSRnets-2019-06-01.cgd](https://github.com/rcsr-net/RCSR-content/blob/580316c9352b747f5c309a93acd21a3a2b4034a3/public/downloads/RCSRnets-2019-06-01.cgd) | Plane nets and the explicit-edge definition of koh |
| [RCSRnets.cgd](https://github.com/rcsr-net/RCSR-content/blob/104373cd3ecae76b77ca130802b3bf624afddc20/public/downloads/RCSRnets.cgd) | 3D settings and identifiers for existing COFids |
| [3dall.txt](https://github.com/rcsr-net/RCSR-content/blob/104373cd3ecae76b77ca130802b3bf624afddc20/public/data/3dall.txt) | Vertex and edge-center records for bcu-b, cds-b, eta-c and sod-b |

Output includes the two CGD directories, a fresh compatibility index, and [source metadata](../src/cofkit/data/topologies/import-metadata.json). The output path must be new. Inspect the staged data with `TopologyRepository.from_workspace_data(data_dir="out/rcsr")`. To update a checkout, replace the entire generated directory in a separate branch. Overlaying an old folder can leave removed files available for reindexing. Use a new process when switching libraries because repositories cache their index and definitions.

## Plane groups

For every planar record, the generator keeps a, b and γ, inserts unit c, sets α and β to 90°, and appends z = 0 to node positions, endpoints and edge centers. It retains edge translations outside the primary cell. Unit c is an auxiliary coordinate, independent of the physical stacking distance.

The 3D setting must induce the source plane group's operations on xy. For instance, the default unique-b setting of P2/m projects extra operations onto xy. P112/m uses c as its unique axis. The generator maps the plane symbols once, with no per-net exceptions. The following settings change 31 records relative to the archived library.

| Plane group | Archived symbol on affected records | Generated setting | Changes |
|---|---|---|---:|
| p2 | P2/m | P112/m | 9 |
| p2mg | Pmma or Pmbm | Pmam | 8 |
| pg | Pmc2_1 | Pb11 | 6 |
| cm | Amm2 | Cm11 | 5 |
| pm | Pmm2 | Pm11 | 1 |
| p1 | Pm | P11m | 1 |
| p4gm | Pbam | P4/mbm | 1 |

The catalog lists tfz and tfz-d only in 3D. Use `--all-layers` to add bil, dhe, dhf, dhg, dhh, hbt, hnf and jvh, bringing the planar catalog from 192 to 200 entries.

## Three-dimensional records

The earlier RCSR export preserves the topology associated with existing COFids. Some June identifiers changed meaning. In particular, historical dnv and fnf correspond to the June graphs dnc and dnf. The metadata records these graph correspondences for reference. The resolver does not substitute a new net based solely on a shared graph key. The earlier definitions of msx, pti, tfm and xay are retained.

The generator keeps the last record for the repeated names fnf, xbo, xba-a and bpw, cleans four damaged name lines, splits the joined yfo/yfp terminator and preserves fog's explicit hexagonal setting. It excludes lcw_component_3 (rank one), llw-z (zero-displacement self-loop) and the redundant file pry.cgd (internal ID pyr). pyr.cgd remains. The default catalog excludes ceq.

For the four entries from 3dall.txt, the generator converts edge centers into explicit edge representatives. It uses the two bcu-b vertex orbits, reflection about each cds-b midpoint, the twofold and screw mates of eta-c, and a symmetry-equivalent edge of sod-b. The two interpenetrating components of eta-c must remain distinct from an isolated eta net. Check these edge representatives when integrating with another reader. Graph correspondence alone cannot validate atomistic structures or simulation outputs.

## Compatibility and provenance

Use `TopologyRepository.from_rcsr_archives` to load external ZIP archives without modifying them. Changing the set of available nets can affect automatic topology selection and decomposition even when a specific net’s definition stays the same.

The database reference is O’Keeffe et al., [The Reticular Chemistry Structure Resource (RCSR) Database of, and Symbols for, Crystal Nets](https://doi.org/10.1021/ar800124u). The plane-group convention follows the [Gavrog operator table](https://github.com/odf/gavrog/blob/15f3cad6c8150847fa9347397235a24f728274a9/src/org/gavrog/joss/geometry/sgtable.data#L27-L128). Topology graph correspondences refer to the [Systre June 2019 archive](https://github.com/odf/gavrog/releases/tag/Systre-19.6.0) and the [earlier RCSR keys](https://github.com/rcsr-net/RCSR-content/blob/104373cd3ecae76b77ca130802b3bf624afddc20/public/downloads/RCSRnets.arc). Retain attribution and review the upstream data terms before redistribution.
