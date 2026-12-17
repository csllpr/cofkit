# Third-Party Data and Software Notices

The MIT license in [`LICENSE`](LICENSE) applies to `cofkit`'s original source
code and documentation. Bundled third-party data files and derived templates
remain subject to their respective upstream terms and attributions listed below.

## Bundled Third-Party Derivatives (MIT)

### RASPA2 guest molecule definitions

- **Files:** `src/cofkit/data/graspa/widom_template/{Ar,CH4,CO2,He,N2,O2}_RASPA.def`
  and corresponding parameter rows in `src/cofkit/data/graspa/guest_forcefields.json`
- **Upstream:** `iRASPA/RASPA2` (`molecules/ExampleDefinitions`, commit
  `6498ab1eec9c8e0f063dcd0d71dd7add372c529b`),
  <https://github.com/iRASPA/RASPA2>
- **License:** MIT — full copyright and permission notice in
  [`LICENSES/RASPA2-MIT.txt`](LICENSES/RASPA2-MIT.txt)
- **Notes:** Site labels are namespaced for `cofkit` and one-site definitions
  are normalized to rigid groups for backend interoperability. `Ar_RASPA.def`
  uses NIST REFPROP / Tegeler, Span, and Wagner (1999) critical constants.

### gRASPA simulation template and guest definitions

- **Files:** `src/cofkit/data/graspa/widom_template/{CO2,H2,N2,SO2,TIP4P}_DREIDING.def`,
  `{Xe,Kr}_GENERICMOFS.def`, `force_field.def`,
  `force_field_mixing_rules.def`, and `pseudo_atoms.def`
- **Upstream:** `snurr-group/gRASPA`, <https://github.com/snurr-group/gRASPA>
- **License:** MIT — full copyright and permission notice in
  [`LICENSES/gRASPA-MIT.txt`](LICENSES/gRASPA-MIT.txt)

## Literature Parameter Tables

### UFF and DREIDING framework parameters

- **Files:** `src/cofkit/_uff_reference.py`, `src/cofkit/_dreiding_reference.py`,
  and `src/cofkit/data/forcefields/registry.json`
- **Sources:**
  - UFF: A. K. Rappe, C. J. Casewit, K. S. Colwell, W. A. Goddard III, and
    W. M. Skiff, *J. Am. Chem. Soc.* **114**, 10024–10035 (1992),
    DOI `10.1021/ja00051a040` (cross-checked against RDKit's BSD-3-Clause UFF
    parameter table, <https://github.com/rdkit/rdkit>).
  - DREIDING: S. L. Mayo, B. D. Olafson, and W. A. Goddard III,
    *J. Phys. Chem.* **94**, 8897–8909 (1990), DOI `10.1021/j100389a010`, with
    Cu/Ni/Mg substitutions from Rappe et al. (1992).
- **Notes:** These modules store published numerical physical constants in
  original `cofkit` Python tables; no third-party GPL-licensed force-field
  parameter files are bundled.

## Non-MIT Carved-Out Data Collections

### Reticular Chemistry Structure Resource (RCSR) topological nets

- **Files:** `src/cofkit/data/topologies/{2d,3d}/*.cgd`, `index.json`, and
  `import-metadata.json`
- **Upstream:** `rcsr-net/RCSR-content` (`RCSRnets-2019-06-01.cgd`,
  `RCSRnets.cgd`, `3dall.txt`), <https://rcsr.net>
- **Citation:** M. O'Keeffe, M. A. Peskov, S. J. Ramsden, and O. M. Yaghi,
  *Acc. Chem. Res.* **41**, 1782–1789 (2008), DOI `10.1021/ar800124u`.
- **Terms:** The RCSR repository does not publish a standalone open-source
  license file. `cofkit`'s MIT license does **not** apply to or sublicense the
  RCSR-derived net data. Retain attribution to RCSR and verify upstream data
  terms before independent redistribution. Maintainers can regenerate the
  catalog from upstream inputs using `scripts/generate_rcsr_topologies.py`
  (see [`docs/RCSR_TOPOLOGIES.md`](docs/RCSR_TOPOLOGIES.md)).

### Example monomer SMILES lists

- **Files:** `examples/batch_test_monomers/*.txt` and
  `examples/default_monomers_library/`
- **Terms:** Plain SMILES lists compiled for benchmarking and examples.
  Individual upstream chemical-compilation attributions remain unconfirmed, and
  these lists are not claimed under `cofkit`'s MIT copyright.

## Referenced Upstream Projects (Not Bundled)

- **ToBaCCo:** <https://github.com/tobacco-mofs/tobacco> (conceptual reference
  for topology-guided assembly)
- **deCOFpose:** <https://github.com/grynova-ccc/deCOFpose> (MIT; reference for
  CIF decomposition benchmarking)
- **LAMMPS Interface:** <https://github.com/peteboyd/lammps_interface>
  (reference for LAMMPS UFF/DREIDING export formulas)
