# cofkit architecture

## Current modules

- `cofkit.geometry`
  - vector helpers
  - local motif frames
  - shared proper rigid alignment for source attachment poses and ring refinement; optional initial rotation fixes otherwise-undetermined molecular roll for collinear point sets (RDKit quaternion alignment, an existing runtime dependency)
- `cofkit.model`
  - domain dataclasses for motifs, monomers, reaction templates, reaction events, assembly state, and candidates
- `cofkit.attachment`
  - neutral versioned recipe dataclasses, strict JSON loading, recipe checksums and exact periodic heavy-graph comparison with known atom correspondences; COFid remains unchanged
- `cofkit.attachment_decompose`
  - captures source-to-canonical-precursor atom maps before fragment aggregation, preserves complete reaction groups and the decorated cell, and records reference connectivity plus explicit/inferred-bond provenance; boroxine residue oxygen is mapped to a fixed retained precursor oxygen
- `cofkit.attachment_build`
  - binds whole precursor graphs to recipe atom indices, consumes fixed site/image assignments, fits rigid poses to placement hints, and reuses the product graph and reaction realizers. Connectivity verification is independent of seed geometry. Batch, engine and ring adapters route supplied recipes here; no topology-specific attachment whitelist is used
- `cofkit.reactions`
  - builtin reaction library plus linkage-profile registry for pair-role ordering, bridge targets, batch-library prefixes, and realization hooks
- `cofkit.product_graph`
  - periodic product graph with motif consumption tracking and validation
- `cofkit.planner`
  - topology hints, repository-backed net compatibility checks, and net planning
- `cofkit.topology_importers`
  - dependency-free RCSR CGD-style archive parsing and archive discovery/configuration
- `cofkit.topology_data`
  - index generation from local CGDs and loading of index entries, full definitions and import metadata
- `cofkit.topology_index`
  - topology definition and index dataclasses
- `cofkit.topology_repository`
  - index-backed topology listing, filtering, loading, and builtin fallback handling
- `cofkit.search`
  - discrete assignment plans and backtracking reaction-event assignment
- `cofkit.chem`
  - registry-backed motif metadata, lightweight molecule parsing, geometric motif detection, optional RDKit/SMARTS-backed binary-bridge monomer construction, and bridge-geometry helpers
- `cofkit.reaction_realization`
  - registry-backed atomistic bond/deletion realization for the currently implemented binary-bridge products
- `cofkit.batch_models`
  - neutral batch-facing dataclasses and compatibility aliases for pair and run summaries
  - shared `CIFExportOutcome` separates artifact delivery from legacy construction status and validation; binary and ring CLI reports serialize the same status/reasons/error/diagnostic contract. Batch outcome counts include every manifest record, not only retained top results
- `cofkit.build_workflows`
  - workflow-family registry that isolates binary-bridge and ring-forming builders from the reserved composite-topology workflow
- `cofkit.monomer_library`
  - extracted monomer-role resolution, detector-backed library loading, and explicit-library regrouping
- `cofkit.node_shape`
  - whole-monomer node-shape classification (square / rectangular / tetrahedral) for 4-connecting monomers from the embedded conformer's connector geometry (pairwise-angle fingerprint of the four motif-frame origins), plus canonical topology node-shape labels; used by batch topology selection and net planning to filter confident shape mismatches out of enumerated topologies, while explicitly requested topologies stay planned and report the conflict as a warning. `unknown` (insufficient geometric evidence) never excludes a topology; the retained graph-automorphism family label is diagnostic only
- `cofkit.single_node_topologies`
  - symmetry-expanded `2D` one-node topology layouts and explicit `P1` node/edge-orbit reconstruction for shared batch and single-pair generation
- `cofkit.single_node_topologies_3d`
  - `3D` one-node topology layouts and explicit primitive-cell expansions for `dia` and `pcu`
- `cofkit.indexed_topology_layouts`
  - generic layout reconstruction from chemistry-compatible indexed topologies for more complex `node-node` and `node-linker` cases beyond the handcrafted one-node families
- `cofkit.topology_symmetry`
  - optional `gemmi`-backed space-group expansion of indexed `2D` and `3D` topologies into explicit `P1` node/edge graphs for metadata scans and future builder reuse
- `cofkit.topology_builders`
  - shared topology-family builder registry for supported one-node and indexed-topology pair generation across batch and direct single-pair flows
- `cofkit.embedding`
  - simple periodic cell and monomer-pose initialization from topology hints and motif/reaction geometry, including lower-symmetry `hcb` cells when asymmetric trigonal monomers cannot satisfy a symmetric hexagonal metric
- `cofkit.soft_relax`
  - experimental in-process soft-repulsion clash-repair pass on the staged CIF before validation bucketing (opt-in via `--soft-relax` / `BatchGenerationConfig.soft_relax`); strain relief, not physical relaxation
- `cofkit.seed_placement`
  - bounded atomistic contact screening of unstacked 2D imine/azine/hydrazone/vinylene node/linker seeds, with rigid rolls and lateral span alternatives; reuses validation criteria, protects each realized bridge, and records construction diagnostics without claiming physical relaxation
- `cofkit.optimizer`
  - dependency-free continuous refinement of rigid monomer poses and independent active lattice vectors from the existing bridge targets/directions; 2D preserves c padding, 3D refines a/b/c. Affine cell steps have principal-stretch bounds and rank guards; affine/coupled proposals must improve the existing score without worsening any individual linkage-distance residual, and all site/image assignments remain fixed
- `cofkit.ring_geometry`
  - owns ring profiles, arrangement/attachment measurements and conservative rigid pose refinement; reactive points and exocyclic anchors guide rotations/translations, with no tradeoff that worsens measured ring maxima or exocyclic residuals. This is seed construction, not physical relaxation
- `cofkit.scoring`
  - first-pass candidate ranking from event coverage, topology priors, bridge geometry, and unreacted penalties
- `cofkit.cif`
  - legal P1 CIF export with atomistic output when monomer coordinates exist and coarse fallback pseudo-sites otherwise
  - intended intra-monomer and realized reaction edges retain their translations through coordinate wrapping; bond lengths never choose a different periodic partner
- `cofkit.periodic_geometry`
  - shared P1 shift parsing/formatting and algebraic bond rebasing (`g' = g + floor(f_j) - floor(f_i)`), used by CIF export and soft-relax coordinate writing; also owns image enumeration and cell face widths
  - conservative periodic fractional spatial candidates for both decomposition distance bonding and soft-relax contacts, with endpoint-roundoff padding; consumers retain their exact geometry, image and acceptance policies
- `cofkit.decompose_cif`
  - dependency-light CIF atom and explicit-bond extraction for decomposition workflows, using `gemmi` rather than ASE for the primary path
- `cofkit.cif_checks`
  - shared ordered-cell/atom and charge-assignment checks; `charge_input_geometry_report` diagnoses coincident sites before EQeq without deleting atoms or changing geometry, using periodic or Cartesian distances according to the requested charge method
- `cofkit.decompose`
  - CIF decomposition into recovered monomer SMILES and a COFid for the buildable binary-bridge linkages, with optional conservative topology detection from embedded COFid metadata or the recovered periodic linkage graph; this logic is adapted from the deCOFpose project at `https://github.com/r-fedorov/deCOFpose`
  - detects enol-imine/keto-enamine bond representations without a pre-cut tautomer rewrite; inverse keto-aldehyde repair confines carbonyl reduction to the selected linkage-bearing carbocycles, preserving remote scaffold functional groups
  - event-mode distance fallback preserves ambiguity when changed reaction-cut orders on unchanged periodic heavy edges contradict high-confidence explicit linkage evidence; diagnostics retain the unselected fallback COFid
- `cofkit.decompose_bond_orders`
  - shared pre-detection normalization for explicit Kekule CIFs: short H-explicit CH=N links constrain a valence-preserving perfect matching of neutral C/N conjugated components; the remaining matching favors the original bond assignment and then the shorter contacts, so equal-preservation ties follow the geometry instead of the atom row order. Both event and legacy graph construction use the normalized orders while retaining every distinct periodic candidate edge and recording changes in metadata. Per-pair periodic edge multiplicities are passed into normalization to validate per-atom periodic valences before mutation. A failing proposal is retried with parallel-image bond orders fixed; rejection leaves only that component unchanged. This does not expand the cell or infer new connectivity.
- `cofkit.engine`
  - orchestration layer that combines planning, assignment, product-graph construction, initial embedding, optimization, and candidate scoring
- `cofkit.batch`
  - batch binary-bridge generation over monomer libraries, including RDKit-backed monomer caching, detector-backed library autodiscovery, `3+3` / `3+2` / `4+4` / `4+2` / `6+2` pair handling, symmetry-expanded one-node topology builders, indexed-topology fallback, manifest output, process-level pair execution, and CIF export enabled by default
- `cofkit.validation`
  - coarse post-generation validation / triage into `valid`, `warning`, `needs_optimization`, `hard_invalid`, `hard_hard_invalid`, and `unvalidated` buckets using CIF-backed network, clash, and cell checks plus bridge-linkage geometry recomputed from the final exported coordinates and periodic bond images (assembly-time seed bridge metrics are informational only); every report carries a per-check coverage map (`measured` / `no_contacts` / `missing_data` / `not_applicable` / `skipped`), and records with required-but-unmeasured checks classify as `unvalidated` rather than valid
- `cofkit.graspa`
  - EQeq-backed charge assignment plus packaged gRASPA/RASPA2 Monte Carlo run preparation, execution, and result parsing for one CIF
- `cofkit.cli`
  - installable top-level command-line router for grouped `build`, `analyze`, and `calculate` namespaces
- `cofkit.cli_build`
  - build-facing command registration and handlers for single-pair generation, batch workflows, template discovery, and default-library generation
- `cofkit.cli_analyze`
  - analyze-facing command registration and handlers for output classification, CIF-to-COFid decomposition, and Zeo++ pore analysis
- `cofkit.cli_calculate`
  - calculate-facing command registration and handlers for the current LAMMPS and gRASPA external-tool workflows

## Current pipeline

1. reaction selection
2. net planning
3. assignment
4. product graph construction
5. initial embedding
6. continuous optimization
7. bounded seed-placement contact screening for supported 2D node/linker assemblies
8. scoring

## Batch flow

1. load monomer libraries from `examples/batch_test_monomers/`-style explicit text inputs or detector-scanned generic `.txt` inputs
2. build/cache `MonomerSpec` objects, optionally through RDKit/SMARTS motif detection
3. enumerate supported pairings from the selected binary-bridge linkage profile and the discovered or detected role-specific libraries
4. enumerate all applicable default topologies per pair, spanning the supported one-node families plus the current curated indexed-topology subset, restricted to the configured `BatchGenerationConfig.target_dimensionality` (an explicit topology id of the other dimensionality is rejected at generator construction), and filter out confident node-shape mismatches for 4-connecting monomers (square vs rectangular vs tetrahedral; `unknown` shapes keep connectivity-only behavior, the filter can be disabled via `BatchGenerationConfig.shape_aware_topology_filter` / `--no-shape-aware-topology-filter` / `NetPlanner(shape_aware_topology_filter=False)`, and explicitly requested topologies are never shape-filtered — they build with a `shape_warnings` note instead)
5. route supported one-node and indexed-topology pair cases through the shared topology-builder registry used by both batch generation and direct single-pair input
6. write `manifest.jsonl` and `summary.md` (including a construction-settings section recording the requested/autodetect conformer budgets, shape-aware ensemble floor, embedding seed, and cofkit version; per-record provenance lives in `monomers.jsonl` and manifest metadata)
7. run pair generation through a process pool by default in the practical batch CLIs (`8` workers unless overridden)
8. export one CIF per successful topology-specific structure by default, routing it into `cifs/valid`, `cifs/warning`, `cifs/needs_optimization`, `cifs/unvalidated`, or `cifs/hard_invalid`
9. block CIF export for `hard_hard_invalid` structures while still recording them in manifests
10. isolate per-record failures: realization/CIF-export/validation exceptions are caught per candidate (`export-failed`), any other pair-task exception is caught per pair (`pair-task-failed`, serial loop and pool workers alike), each recorded as `TypeName: message` in the manifest, `record_failures`, and `summary.md`, with partial staging output removed; an unwritable output root is a run-level failure probed up front (`error: ...` on the CLI) rather than a per-record error
11. optionally reclassify a finished output tree into `valid`, `warning`, `needs_optimization`, `hard_invalid`, `hard_hard_invalid`, and `unvalidated`

## CLI flow

1. `cofkit.cli` parses a grouped user-facing command surface instead of relying on one flat namespace or ad hoc example-specific argument handling.
2. `cofkit.cli_build`, `cofkit.cli_analyze`, and `cofkit.cli_calculate` own the grouped `cofkit build ...`, `cofkit analyze ...`, and `cofkit calculate ...` surfaces.
3. Single-pair build commands route through the same `BatchStructureGenerator.generate_monomer_pair_candidate(s)` path used by the batch engine, so topology dispatch and validation/export behavior stay aligned.
4. Batch build commands delegate monomer-role resolution and generic-library autodetection to `cofkit.monomer_library` rather than keeping that logic inside the CLI or the example wrappers.
5. The legacy scripts in `examples/` are now thin wrappers over the shared CLI entry points, which reduces drift between documented workflows and the installed interface.
6. Internal build-family routing is now modeled explicitly: the current `cofkit.batch` implementation remains the `binary_bridge` workflow, while ring-forming and reserved composite-topology-unit builders use separate workflow families so new assembly logic does not leak into the existing pair-generation path.

## Scope and limitations

See [CURRENT_SCOPE.md](docs/CURRENT_SCOPE.md) for supported workflows and limitations. Named bilayer registries are supported; open-ended stacking search and stacking-aware scoring remain outside the current implementation.

## Topology flow

1. Maintainers generate the bundled CGDs from pinned RCSR source records with [scripts/generate_rcsr_topologies.py](scripts/generate_rcsr_topologies.py). The generator chooses symmetry settings for layers in the xy plane and preserves the historical meaning of 3D IDs.
2. `RCSRArchiveImporter` reads `CRYSTAL` records from CGDs in the generated `2d/` and `3d/` directories under `src/cofkit/data/topologies/` or from explicitly supplied ZIP archives.
3. `cofkit.topology_data` builds `index.json` from CGD files. The index includes `two_monomer_*` compatibility metadata and `zero_linker_*` periodic-graph diagnostics.
4. `TopologyRepository` uses the bundled index by default and lazily loads full topology definitions from local CGDs. Creating a new repository refreshes its index and data-root snapshot. Symmetry expansion and decomposition's derived graphs share a bounded preparation-cache budget. Keys include the expansion's structural inputs, and coordinate lookup preserves the original tolerance and first-match order through conservative spatial candidates.
5. `NetPlanner` prefilters index entries by target dimensionality and sorted monomer connectivities.
6. `cofkit.single_node_topologies` currently expands the supported one-node `2D` nets (`hcb`, `hca`, `fes`, `fxt`, plus explicit high-connectivity opt-ins) into explicit `P1` cells for batch and direct single-pair generation.
7. `cofkit.single_node_topologies_3d` currently expands the first supported one-node `3D` family (`dia`, `pcu`) into explicit primitive cells for high-connectivity generation.
8. `cofkit.topology_symmetry` now handles a much broader set of indexed `2D` and `3D` space groups for topology-chemistry scans by reconstructing full `P1` node/edge graphs through crystallographic symmetry operations.
9. `cofkit.indexed_topology_layouts` converts chemistry-compatible indexed topologies into builder-ready layout objects for the current explicit indexed-generation path.
10. `cofkit.topology_builders` chooses the current supported one-node or indexed-layout builder for each pair/topology request so batch and direct single-pair paths share the same construction logic.
11. Explicit external archive paths still work through `TopologyRepository.from_rcsr_archives(...)` and the archive discovery helpers, but they are optional advanced inputs rather than required setup.
12. If no real topology matches, builtin hints remain available as fallback.

The default [RCSR library](docs/RCSR_TOPOLOGIES.md) has 192 planar and 2,401 three-dimensional IDs. Both dimensions share one lookup namespace. The builder determines eligibility for a specific monomer pair.

## Practical chemistry surface

The current end-to-end binary-bridge path now covers:

- `imine_bridge`
- `hydrazone_bridge`
- `azine_bridge`
- `keto_enamine_bridge`
- `boronate_ester_bridge`
- `vinylene_bridge`

The current batch autodetect surface is aligned to the practical RDKit motif registry:

- `amine`
- `aldehyde`
- `hydrazine`
- `hydrazide`
- `boronic_acid`
- `catechol`
- `keto_aldehyde`
- `activated_methylene`

The generated example library under [`examples/default_monomers_library`](examples/default_monomers_library) is produced by running the detector over the curated 1,324-record source in [`examples/batch_test_monomers`](examples/batch_test_monomers) and serves as a stable explicit-library snapshot of the current role-detection behavior. Raw and processed canonical-SMILES sets are identical; the snapshot supports all six binary-bridge templates.

## Design principles

- reaction-aware rather than connector-aware
- hypergraph-capable for ring-forming events
- ensemble output rather than single deterministic structure
- scientifically honest separation between seed assembly and physical relaxation
- keep scoring and optimization separate even when they share bridge-geometry metrics
