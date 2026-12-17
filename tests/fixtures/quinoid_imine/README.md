# Synthetic quinoid-imine bond-order regressions

`A.cif.gz`, `B.cif.gz`, and `C.cif.gz` are self-contained periodic imine COF
structures built with `cofkit` and exported as external-style `P1` CIFs (with
monomer instance prefixes removed) whose explicit Kekule `_ccdc_geom_bond_type`
records have been perturbed into a valence-preserving quinoid matching across
the conjugated `sp2` graph.

Each fixture preserves exact atom coordinates, periodic bond images, and total
atom valences while assigning `S` to a subset of short `CH=N` imine linkages
and shifting double bonds into adjacent aromatic rings. `manifest.json` records
the uncompressed SHA-256 digest, independent pre-perturbation linkage oracle
(`expected_cuts`), and expected binary precursor multiplicities.

| Label | Topology | Atoms | Bonds | Real imines | Quinoid-flipped | Expected precursors |
|---|---|---:|---:|---:|---:|---|
| A | `hcb` | 212 | 232 | 12 | 8 | 4 trialdehyde + 6 diamine |
| B | `sql` | 148 | 162 | 8 | 4 | 2 tetraaldehyde + 4 diamine |
| C | `sql` | 188 | 206 | 8 | 4 | 2 tetraamine + 4 dialdehyde |
