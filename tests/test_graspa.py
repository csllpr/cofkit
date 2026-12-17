import contextlib
import csv
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch


from cofkit.cli import main as cli_main
from cofkit.graspa import (
    COFKIT_EQEQ_ENV_VAR,
    COFKIT_GRASPA_ENV_VAR,
    COFKIT_RASPA2_ENV_VAR,
    FRAMEWORK_CHARGE_SOURCE_EQEQ_STAGED_CIF,
    FRAMEWORK_CHARGE_SOURCE_NEUTRAL_PSEUDO_ATOMS,
    GUEST_CHARGE_SOURCE_GUEST_MODELS,
    EqeqChargeSettings,
    GraspaConfigurationError,
    GraspaMixtureComponentSettings,
    GraspaMixtureSettings,
    GraspaIsothermSettings,
    GraspaParseError,
    GraspaWidomSettings,
    PACKAGED_GUEST_FORCEFIELD_METADATA,
    _copy_widom_template_assets,
    _parse_isotherm_result_file,
    _parse_mixture_result_files,
    _parse_widom_result_files,
    _render_isotherm_simulation_input,
    _validate_eos_component,
    resolve_eqeq_binary,
    resolve_graspa_binary,
    resolve_raspa2_binary,
    run_graspa_mixture_workflow,
    run_graspa_isotherm_workflow,
    run_graspa_widom_workflow,
)
from cofkit.guest_bundles import GuestBundleError, load_guest_bundle


# cited: argon reference EOS of Tegeler, Span, and Wagner, J. Phys. Chem. Ref.
# Data 28, 779-850 (1999), doi:10.1063/1.556037 — the values used by NIST
# REFPROP; RASPA2 molecule definitions carry Tc in kelvin and Pc in pascal.
_ARGON_REFERENCE_TC_KELVIN = 150.687
_ARGON_REFERENCE_PC_PA = 4_863_000.0
_ARGON_REFERENCE_ACENTRIC_FACTOR = -0.00219
# Pre-fix regression values (impact-review claim T1-17): upstream RASPA2's
# argon.def repeats its O2 critical constants, and cofkit had imported them.
_ARGON_LEGACY_OXYGEN_TC_KELVIN = 154.58
_ARGON_LEGACY_OXYGEN_PC_PA = 5_043_000.0
_ARGON_LEGACY_OXYGEN_ACENTRIC_FACTOR = 0.0
_PR_GAS_CONSTANT = 8.31446261815324  # J/(mol K), CODATA 2018


def _critical_constants_from_definition(definition_text: str) -> tuple[float, float, float]:
    rows = [
        line.strip()
        for line in definition_text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    return tuple(float(row) for row in rows[:3])


def _peng_robinson_fugacity_coefficient(
    temperature: float,
    pressure: float,
    tc: float,
    pc: float,
    omega: float,
) -> float:
    # Independent pure-component Peng-Robinson evaluation used to check staged
    # critical constants against reference behavior; the MC backend computes
    # phi internally from the staged .def constants, cofkit never does.
    a = 0.45724 * _PR_GAS_CONSTANT**2 * tc**2 / pc
    b = 0.07780 * _PR_GAS_CONSTANT * tc / pc
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    alpha = (1.0 + kappa * (1.0 - math.sqrt(temperature / tc))) ** 2
    big_a = a * alpha * pressure / (_PR_GAS_CONSTANT**2 * temperature**2)
    big_b = b * pressure / (_PR_GAS_CONSTANT * temperature)

    def cubic(z: float) -> float:
        return (
            z**3
            - (1.0 - big_b) * z**2
            + (big_a - 3.0 * big_b**2 - 2.0 * big_b) * z
            - (big_a * big_b - big_b**2 - big_b**3)
        )

    grid = [big_b + (10.0 - big_b) * i / 2000 for i in range(1, 2001)]
    root = None
    previous_z, previous_value = grid[0], cubic(grid[0])
    for z in grid[1:]:
        value = cubic(z)
        if (value > 0.0) != (previous_value > 0.0):
            low, high = previous_z, z
            low_sign = cubic(low) > 0.0
            for _ in range(200):
                mid = 0.5 * (low + high)
                if (cubic(mid) > 0.0) == low_sign:
                    low = mid
                else:
                    high = mid
            root = 0.5 * (low + high)
        previous_z, previous_value = z, value
    if root is None:
        raise AssertionError("no positive Peng-Robinson compressibility root found")
    sqrt2 = math.sqrt(2.0)
    ln_phi = (
        (root - 1.0 - big_b)
        - math.log(root - big_b)
        - (big_a / (2.0 * sqrt2 * big_b))
        * math.log((root + (1.0 + sqrt2) * big_b) / (root + (1.0 - sqrt2) * big_b))
    )
    return math.exp(ln_phi)


class GraspaWidomTests(unittest.TestCase):
    def test_load_guest_bundle_rejects_legacy_schema_without_forcefield_metadata(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            bundle_path = Path(temp_dir) / "legacy_guest.json"
            bundle_path.write_text(json.dumps({"version": 1, "name": "CH4"}), encoding="utf-8")

            with self.assertRaises(GuestBundleError) as raised:
                load_guest_bundle(bundle_path)

        self.assertIn("expected 2", str(raised.exception))
        self.assertIn("force-field provenance", str(raised.exception))

    def test_load_guest_bundle_requires_forcefield_metadata(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            bundle_path = Path(temp_dir) / "missing_forcefield_metadata.json"
            bundle_path.write_text(json.dumps({"version": 2, "name": "CH4"}), encoding="utf-8")

            with self.assertRaises(GuestBundleError) as raised:
                load_guest_bundle(bundle_path)

        self.assertIn("parameter_family", str(raised.exception))

    def test_load_guest_bundle_requires_synchronized_lammps_section(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            bundle_path = temp_path / "bad_guest.json"
            bundle_path.write_text(
                json.dumps(
                    {
                        "version": 2,
                        "name": "CH4",
                        "parameter_family": "dreiding",
                        "parameter_source": "test methane model",
                        "raspa": {
                            "molecule_definition": "# methane\n",
                            "pseudo_atom_rows": [
                                "C_ch4 yes C C 0 12.01070 0.0 0.0 1.0 0.720 0 0 relative 0",
                            ],
                            "mixing_rule_rows": [
                                "C_ch4 lennard-jones 148.0 3.73",
                            ],
                        },
                    }
                ),
                encoding="utf-8",
            )

            with self.assertRaises(GuestBundleError) as raised:
                load_guest_bundle(bundle_path)

            self.assertIn("lammps", str(raised.exception))

    def test_load_guest_bundle_accepts_guest_parameter_family_independent_of_framework(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            bundle_path = self._write_guest_bundle(Path(temp_dir) / "raspa_guest.json")
            raw = json.loads(bundle_path.read_text(encoding="utf-8"))
            raw["parameter_family"] = "raspa_example_molecule"
            bundle_path.write_text(json.dumps(raw), encoding="utf-8")

            bundle = load_guest_bundle(bundle_path)

        self.assertEqual(bundle.parameter_family, "raspa_example_molecule")

    def test_resolve_eqeq_binary_requires_configuration(self):
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(GraspaConfigurationError) as raised:
                resolve_eqeq_binary()

        self.assertIn(COFKIT_EQEQ_ENV_VAR, str(raised.exception))

    def test_resolve_graspa_binary_requires_configuration(self):
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(GraspaConfigurationError) as raised:
                resolve_graspa_binary()

        self.assertIn(COFKIT_GRASPA_ENV_VAR, str(raised.exception))

    def test_resolve_raspa2_binary_requires_configuration(self):
        with patch.dict(os.environ, {}, clear=True):
            with self.assertRaises(GraspaConfigurationError) as raised:
                resolve_raspa2_binary()

        self.assertIn(COFKIT_RASPA2_ENV_VAR, str(raised.exception))

    def test_run_graspa_widom_workflow_prepares_inputs_and_parses_results(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "example_framework.cif"
            cofid = "3:amine:Nc1ccc(-c2cc(-c3ccc(N)cc3)cc(-c3ccc(N)cc3)c2)cc1.2:aldehyde:O=Cc1ccc(C=O)cc1&&hcb&&imine"
            cif_path.write_text(
                f"# COFid: {cofid}\n"
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_widom_workflow(
                    cif_path,
                    output_dir=temp_path / "widom_out",
                    eqeq_settings=EqeqChargeSettings(),
                    widom_settings=GraspaWidomSettings(),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(result.unit_cells, (1, 2, 3))
            self.assertEqual(len(result.component_results), 6)
            self.assertTrue(Path(result.eqeq_charged_cif).is_file())
            self.assertTrue(Path(result.results_csv_path).is_file())
            self.assertTrue(Path(result.report_path).is_file())
            self.assertFalse((Path(result.eqeq_run_dir) / "data_C.cif").exists())
            self.assertTrue((Path(result.widom_run_dir) / "Xe_GENERICMOFS.def").is_file())
            self.assertTrue((Path(result.widom_run_dir) / "Kr_GENERICMOFS.def").is_file())
            self.assertEqual(Path(result.eqeq_charged_cif).read_text(encoding="utf-8").splitlines()[0], f"# COFid: {cofid}")
            self.assertEqual(
                Path(result.widom_framework_cif).read_text(encoding="utf-8").splitlines()[0],
                f"# COFid: {cofid}",
            )
            self.assertIn(
                "\nC1 C 0.1 0.1 0.1",
                Path(result.eqeq_charged_cif).read_text(encoding="utf-8"),
            )
            self.assertIn(
                "\nC C 0.1 0.1 0.1",
                Path(result.widom_framework_cif).read_text(encoding="utf-8"),
            )
            mixing_rules_text = (Path(result.widom_run_dir) / "force_field_mixing_rules.def").read_text(encoding="utf-8")
            self.assertIn("// standard DREIDING Tables I-II (Mayo et al., J. Phys. Chem. 1990)", mixing_rules_text)
            self.assertRegex(
                mixing_rules_text,
                re.compile(r"^Br\s+lennard-jones\s+186\.1924\s+3\.51905\b", re.MULTILINE),
            )
            self.assertNotIn("126.2900", mixing_rules_text)
            guest_metadata = json.loads(
                (Path(result.widom_run_dir) / "guest_forcefield_metadata.json").read_text(encoding="utf-8")
            )
            self.assertEqual(guest_metadata["framework_forcefield"], "dreiding")
            self.assertEqual(
                guest_metadata["framework_forcefield_id"],
                "dreiding-standard-1990-cofkit-1.0",
            )
            framework_metadata_path = Path(result.widom_run_dir) / "framework_forcefield_metadata.json"
            framework_metadata = json.loads(framework_metadata_path.read_text(encoding="utf-8"))
            self.assertEqual(framework_metadata["schema_version"], 1)
            self.assertEqual(framework_metadata["id"], "dreiding-standard-1990-cofkit-1.0")
            self.assertEqual(result.framework_forcefield_metadata, framework_metadata)
            self.assertEqual(
                [(guest["name"], guest["parameter_family"]) for guest in guest_metadata["guests"]],
                [
                    ("TIP4P_DREIDING", "dreiding"),
                    ("CO2_DREIDING", "dreiding"),
                    ("N2_DREIDING", "dreiding"),
                    ("SO2_DREIDING", "dreiding"),
                    ("Xe_GENERICMOFS", "genericmofs"),
                    ("Kr_GENERICMOFS", "genericmofs"),
                ],
            )

            simulation_input = Path(result.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("UseGPUReduction yes", simulation_input)
            self.assertIn("UseFastHostRNG yes", simulation_input)
            self.assertIn("FrameworkName framework", simulation_input)
            self.assertIn("UnitCells 0 1 2 3", simulation_input)
            self.assertIn("NumberOfBlocks 5", simulation_input)
            self.assertIn("NumberOfProductionCycles     2000000", simulation_input)
            self.assertIn("Component 3 MoleculeName              SO2_DREIDING", simulation_input)
            self.assertIn("Component 4 MoleculeName              Xe_GENERICMOFS", simulation_input)
            self.assertIn("Component 5 MoleculeName              Kr_GENERICMOFS", simulation_input)

            eqeq_audit = json.loads((Path(result.eqeq_run_dir) / "eqeq_invocation.json").read_text(encoding="utf-8"))
            self.assertEqual(eqeq_audit["argv"][0], "example_framework.cif")
            self.assertEqual(eqeq_audit["argv"][4], "ewald")

            graspa_audit = json.loads((Path(result.widom_run_dir) / "graspa_invocation.json").read_text(encoding="utf-8"))
            self.assertEqual(graspa_audit["framework_name"], "framework")
            self.assertEqual(graspa_audit["unit_cells"], [1, 2, 3])
            self.assertEqual(graspa_audit["components"], ["TIP4P_DREIDING", "CO2_DREIDING", "N2_DREIDING", "SO2_DREIDING", "Xe_GENERICMOFS", "Kr_GENERICMOFS"])

            csv_text = Path(result.results_csv_path).read_text(encoding="utf-8")
            self.assertIn("component,widom_energy,widom_energy_errorbar,henry,henry_errorbar", csv_text)
            self.assertIn("CO2_DREIDING", csv_text)
            self.assertIn("Xe_GENERICMOFS", csv_text)
            self.assertIn("Kr_GENERICMOFS", csv_text)

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(report["unit_cells"], [1, 2, 3])
            self.assertTrue(report["widom_settings"]["use_gpu_reduction"])
            self.assertTrue(report["widom_settings"]["use_fast_host_rng"])
            self.assertEqual(report["widom_settings"]["number_of_blocks"], 5)
            self.assertEqual(report["widom_settings"]["production_cycles"], 2000000)
            self.assertIsNone(report["widom_settings"]["widom_moves_per_component"])
            self.assertEqual(
                report["guest_forcefield_metadata_paths"],
                [str(Path(result.widom_run_dir) / "guest_forcefield_metadata.json")],
            )
            self.assertEqual(
                report["framework_forcefield_metadata_paths"],
                [str(framework_metadata_path)],
            )
            self.assertEqual(report["framework_forcefield_metadata"], framework_metadata)
            self.assertEqual(report["component_results"][1]["component"], "CO2_DREIDING")
            self.assertEqual(report["component_results"][1]["henry"], 2e-05)
            self.assertEqual(report["component_results"][4]["component"], "Xe_GENERICMOFS")
            self.assertEqual(report["component_results"][4]["henry"], 5e-05)
            self.assertEqual(report["component_results"][5]["component"], "Kr_GENERICMOFS")
            self.assertEqual(report["component_results"][5]["henry"], 6e-05)
            # A24/T4-21: the report identifies which charges entered the engine.
            self.assertEqual(
                report["charge_provenance"]["framework"],
                FRAMEWORK_CHARGE_SOURCE_EQEQ_STAGED_CIF,
            )
            self.assertEqual(
                report["charge_provenance"]["guests"],
                GUEST_CHARGE_SOURCE_GUEST_MODELS,
            )
            self.assertFalse(any("did not enter the engine" in warning for warning in report["warnings"]))

    def test_run_graspa_widom_workflow_without_cif_charges_reports_unused_eqeq_work(self):
        """A24/T4-21: with use_charges_from_cif_file=False the backend ignores
        the EQeq-staged framework charges; the report must say so."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "example_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_widom_workflow(
                    cif_path,
                    output_dir=temp_path / "widom_out",
                    eqeq_settings=EqeqChargeSettings(),
                    widom_settings=GraspaWidomSettings(use_charges_from_cif_file=False),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(
                result.charge_provenance["framework"],
                FRAMEWORK_CHARGE_SOURCE_NEUTRAL_PSEUDO_ATOMS,
            )
            self.assertTrue(any("did not enter the engine" in warning for warning in result.warnings))
            simulation_input = Path(result.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("UseChargesFromCIFFile no", simulation_input)
            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(
                report["charge_provenance"]["framework"],
                FRAMEWORK_CHARGE_SOURCE_NEUTRAL_PSEUDO_ATOMS,
            )

    def test_run_graspa_isotherm_workflow_accepts_external_guest_bundle(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            bundle_path = self._write_guest_bundle(temp_path / "ch4_bundle.json")
            cif_path = temp_path / "external_guest_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_isotherm_workflow(
                    cif_path,
                    output_dir=temp_path / "external_guest_out",
                    eqeq_settings=EqeqChargeSettings(),
                    isotherm_settings=GraspaIsothermSettings(
                        component="methane_custom",
                        guest_bundles=(str(bundle_path),),
                        pressures=(100000.0,),
                    ),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(result.isotherm_settings.component, "CH4_CUSTOM")
            point = result.point_results[0]
            run_dir = Path(point.pressure_run_dir)
            self.assertTrue((run_dir / "CH4_CUSTOM.def").is_file())
            simulation_input = Path(point.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("Component 0 MoleculeName             CH4_CUSTOM", simulation_input)
            self.assertNotIn("RotationProbability", simulation_input)
            self.assertAlmostEqual(point.loading_mol_per_kg, 0.25)

            pseudo_atoms_text = (run_dir / "pseudo_atoms.def").read_text(encoding="utf-8")
            self.assertIn("#number of pseudo atoms\n24", pseudo_atoms_text)
            self.assertIn("C_ch4", pseudo_atoms_text)
            mixing_rules_text = (run_dir / "force_field_mixing_rules.def").read_text(encoding="utf-8")
            self.assertIn("C_ch4          lennard-jones   148.0000   3.73000", mixing_rules_text)
            metadata = json.loads((run_dir / "guest_forcefield_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["guests"][0]["source"], "guest_bundle")
            self.assertEqual(metadata["guests"][0]["parameter_family"], "dreiding")
            self.assertEqual(metadata["guests"][0]["parameter_source"], "test methane model")

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(report["isotherm_settings"]["component"], "CH4_CUSTOM")
            self.assertEqual(report["isotherm_settings"]["guest_bundles"], [str(bundle_path)])
            self.assertEqual(
                report["guest_forcefield_metadata_paths"],
                [str(run_dir / "guest_forcefield_metadata.json")],
            )

    def test_run_graspa_widom_workflow_preserves_stacking_suffix_in_eqeq_outputs(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "stacked_framework.cif"
            cofid = "3:amine:Nc1ccc(-c2cc(-c3ccc(N)cc3)cc(-c3ccc(N)cc3)c2)cc1.2:aldehyde:O=Cc1ccc(C=O)cc1&&hcb&&imine"
            cif_path.write_text(
                f"# COFid: {cofid} stacking=AA\n"
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_widom_workflow(
                    cif_path,
                    output_dir=temp_path / "stacked_widom_out",
                    eqeq_settings=EqeqChargeSettings(),
                    widom_settings=GraspaWidomSettings(components=("Xe_GENERICMOFS",)),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(
                Path(result.eqeq_charged_cif).read_text(encoding="utf-8").splitlines()[0],
                f"# COFid: {cofid} stacking=AA",
            )
            self.assertEqual(
                Path(result.widom_framework_cif).read_text(encoding="utf-8").splitlines()[0],
                f"# COFid: {cofid} stacking=AA",
            )

    def test_packaged_guest_forcefield_metadata_declares_tagged_parameter_families(self):
        metadata = {entry.name: entry for entry in PACKAGED_GUEST_FORCEFIELD_METADATA}

        self.assertEqual(
            set(metadata),
            {
                "TIP4P_DREIDING", "CO2_DREIDING", "H2_DREIDING", "N2_DREIDING", "SO2_DREIDING", "Xe_GENERICMOFS", "Kr_GENERICMOFS",
                "He_RASPA", "Ar_RASPA", "CH4_RASPA", "O2_RASPA", "CO2_RASPA", "N2_RASPA",
            },
        )
        for component in ("TIP4P_DREIDING", "CO2_DREIDING", "H2_DREIDING", "N2_DREIDING", "SO2_DREIDING"):
            self.assertEqual(metadata[component].model_tag, "DREIDING")
            self.assertEqual(metadata[component].parameter_family, "dreiding")
            self.assertEqual(metadata[component].vdw_treatment, "truncated")
            self.assertTrue(metadata[component].default_widom)
        for component in ("Xe_GENERICMOFS", "Kr_GENERICMOFS"):
            self.assertEqual(metadata[component].model_tag, "GENERICMOFS")
            self.assertEqual(metadata[component].parameter_family, "genericmofs")
            self.assertEqual(metadata[component].parameter_source, "RASPA GenericMOFs force field.")
            self.assertIn("distinct from", metadata[component].provenance_note)
            self.assertTrue(metadata[component].default_widom)
        for component in ("He_RASPA", "Ar_RASPA", "CH4_RASPA", "O2_RASPA", "CO2_RASPA", "N2_RASPA"):
            self.assertEqual(metadata[component].model_tag, "RASPA")
            self.assertEqual(metadata[component].parameter_family, "raspa_example_molecule")
            self.assertEqual(metadata[component].vdw_treatment, "shifted")
            self.assertFalse(metadata[component].default_widom)
            self.assertFalse(metadata[component].supports_hybrid_guest_restart)
            self.assertTrue(metadata[component].pseudo_atom_rows)
            self.assertTrue(metadata[component].mixing_rule_rows)
            self.assertEqual(metadata[component].license, "MIT")
        self.assertTrue(
            all("compatible_framework_forcefields" not in entry.to_dict() for entry in metadata.values())
        )

    def test_packaged_guest_can_be_paired_explicitly_with_uff_framework(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            run_dir = Path(temp_dir)
            _copy_widom_template_assets(run_dir, ("CO2_DREIDING",), forcefield="uff")

            self.assertTrue((run_dir / "CO2_DREIDING.def").is_file())
            mixing_rules = (run_dir / "force_field_mixing_rules.def").read_text(encoding="utf-8")
            self.assertIn("// standard UFF Table I (Rappe et al., J. Am. Chem. Soc. 1992)", mixing_rules)
            metadata = json.loads((run_dir / "guest_forcefield_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["framework_forcefield"], "uff")
            self.assertEqual(metadata["guests"][0]["name"], "CO2_DREIDING")
            self.assertNotIn("compatible_framework_forcefields", metadata["guests"][0])

    def test_raspa_example_models_stage_shifted_binary_assets(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            run_dir = Path(temp_dir)
            _copy_widom_template_assets(
                run_dir,
                ("CH4_RASPA", "CO2_RASPA"),
                forcefield="dreiding",
            )

            self.assertTrue((run_dir / "CH4_RASPA.def").is_file())
            self.assertTrue((run_dir / "CO2_RASPA.def").is_file())
            pseudo_atoms = (run_dir / "pseudo_atoms.def").read_text(encoding="utf-8")
            self.assertIn("CH4_raspa yes C C", pseudo_atoms)
            self.assertIn("O_co2_raspa yes O O", pseudo_atoms)
            mixing_rules = (run_dir / "force_field_mixing_rules.def").read_text(encoding="utf-8")
            self.assertRegex(mixing_rules, re.compile(r"shifted\n# general rule tailcorrections"))
            self.assertIn("CH4_raspa lennard-jones 158.5 3.72", mixing_rules)
            self.assertIn("O_co2_raspa lennard-jones 85.671 3.017", mixing_rules)
            metadata = json.loads(
                (run_dir / "guest_forcefield_metadata.json").read_text(encoding="utf-8")
            )
            self.assertEqual(metadata["schema_version"], 3)
            self.assertEqual([guest["name"] for guest in metadata["guests"]], ["CH4_RASPA", "CO2_RASPA"])
            self.assertTrue(all(guest["vdw_treatment"] == "shifted" for guest in metadata["guests"]))

    def test_packaged_molecule_definitions_use_strict_graspa_header_layout(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            for metadata in PACKAGED_GUEST_FORCEFIELD_METADATA:
                with self.subTest(component=metadata.name):
                    run_dir = temp_path / metadata.name
                    run_dir.mkdir()
                    _copy_widom_template_assets(
                        run_dir,
                        (metadata.name,),
                        forcefield="dreiding",
                    )

                    lines = (run_dir / f"{metadata.name}.def").read_text(encoding="utf-8").splitlines()
                    self.assertTrue(lines[0].startswith("#"))
                    for line_index in (1, 2, 3):
                        float(lines[line_index].split()[0])
                    self.assertTrue(lines[4].startswith("#"))
                    self.assertGreater(int(lines[5].strip()), 0)

                    mixing_lines = (run_dir / "force_field_mixing_rules.def").read_text(
                        encoding="utf-8"
                    ).splitlines()
                    mixing_count = int(mixing_lines[5])
                    interaction_rows = mixing_lines[7 : 7 + mixing_count]
                    self.assertEqual(len(interaction_rows), mixing_count)
                    for row in interaction_rows:
                        terms = row.split("//", 1)[0].split()
                        self.assertGreaterEqual(len(terms), 4)
                        float(terms[2])
                        float(terms[3])

    def test_packaged_argon_pr_eos_constants_match_nist_reference_set(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            run_dir = Path(temp_dir)
            _copy_widom_template_assets(run_dir, ("Ar_RASPA", "O2_RASPA"), forcefield="dreiding")
            argon_constants = _critical_constants_from_definition(
                (run_dir / "Ar_RASPA.def").read_text(encoding="utf-8")
            )
            oxygen_constants = _critical_constants_from_definition(
                (run_dir / "O2_RASPA.def").read_text(encoding="utf-8")
            )

        self.assertEqual(
            argon_constants,
            (
                _ARGON_REFERENCE_TC_KELVIN,
                _ARGON_REFERENCE_PC_PA,
                _ARGON_REFERENCE_ACENTRIC_FACTOR,
            ),
        )
        # Regression guard for T1-17: the pre-fix argon definition repeated the
        # bundled oxygen critical constants (upstream RASPA2's argon.def does).
        self.assertEqual(oxygen_constants[:2], (154.581, _ARGON_LEGACY_OXYGEN_PC_PA))
        self.assertNotEqual(argon_constants[0], oxygen_constants[0])
        self.assertNotEqual(argon_constants[1], oxygen_constants[1])

    def test_argon_fixed_fugacity_and_zero_pressure_are_distinct_from_pr_eos(self):
        pr_eos_settings = GraspaIsothermSettings(component="Ar_RASPA", fugacity_coefficient="PR-EOS")
        pr_eos_input = _render_isotherm_simulation_input(
            pr_eos_settings, unit_cells=(1, 1, 1), pressure=100_000.0
        )
        self.assertIn("FugacityCoefficient      PR-EOS", pr_eos_input)

        fixed_input = _render_isotherm_simulation_input(
            replace(pr_eos_settings, fugacity_coefficient=0.95),
            unit_cells=(1, 1, 1),
            pressure=100_000.0,
        )
        self.assertIn("FugacityCoefficient      0.95", fixed_input)
        self.assertNotIn("PR-EOS", fixed_input)

        zero_pressure_input = _render_isotherm_simulation_input(
            pr_eos_settings, unit_cells=(1, 1, 1), pressure=0.0
        )
        self.assertIn("FugacityCoefficient      1", zero_pressure_input)
        self.assertNotIn("PR-EOS", zero_pressure_input)

        # Packaged argon passes EOS validation with the corrected constants.
        _validate_eos_component("Ar_RASPA", ())

    def test_staged_argon_pr_eos_run_uses_corrected_critical_constants(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "argon_isotherm_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_isotherm_workflow(
                    cif_path,
                    output_dir=temp_path / "argon_isotherm",
                    eqeq_settings=EqeqChargeSettings(),
                    isotherm_settings=GraspaIsothermSettings(
                        component="Ar_RASPA",
                        pressures=(5_000_000.0,),
                        fugacity_coefficient="PR-EOS",
                    ),
                    graspa_timeout_seconds=30.0,
                )

            point = result.point_results[0]
            pressure_run_dir = Path(point.simulation_input_path).parent
            staged_constants = _critical_constants_from_definition(
                (pressure_run_dir / "Ar_RASPA.def").read_text(encoding="utf-8")
            )
            self.assertEqual(
                staged_constants,
                (
                    _ARGON_REFERENCE_TC_KELVIN,
                    _ARGON_REFERENCE_PC_PA,
                    _ARGON_REFERENCE_ACENTRIC_FACTOR,
                ),
            )
            simulation_input = Path(point.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("FugacityCoefficient      PR-EOS", simulation_input)

        # Independent PR-EOS evaluation at the staged state point (298 K, 5 MPa):
        # the corrected reference-EOS constants give phi ~= 0.920, measurably
        # different from the pre-fix oxygen constants, so prior Ar_RASPA PR-EOS
        # outputs are affected.
        phi_corrected = _peng_robinson_fugacity_coefficient(298.0, 5_000_000.0, *staged_constants)
        phi_legacy = _peng_robinson_fugacity_coefficient(
            298.0,
            5_000_000.0,
            _ARGON_LEGACY_OXYGEN_TC_KELVIN,
            _ARGON_LEGACY_OXYGEN_PC_PA,
            _ARGON_LEGACY_OXYGEN_ACENTRIC_FACTOR,
        )
        self.assertAlmostEqual(phi_corrected, 0.9201, places=3)
        self.assertLess(phi_corrected, 1.0)
        self.assertGreater(abs(phi_corrected - phi_legacy) / phi_corrected, 1.0e-3)

    def test_raspa_example_binary_rejects_truncated_default_variant(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            cif_path = Path(temp_dir) / "mixed_convention_framework.cif"
            cif_path.write_text("data_example\n", encoding="utf-8")

            with self.assertRaises(ValueError) as raised:
                run_graspa_mixture_workflow(
                    cif_path,
                    mixture_settings=GraspaMixtureSettings(
                        components=(
                            GraspaMixtureComponentSettings("CH4_RASPA", 0.5),
                            GraspaMixtureComponentSettings("CO2_DREIDING", 0.5),
                        ),
                    ),
                )

        self.assertIn("incompatible global RASPA nonbonded conventions", str(raised.exception))
        self.assertIn("CH4_RASPA", str(raised.exception))
        self.assertIn("CO2_DREIDING", str(raised.exception))

    def test_external_guest_can_be_paired_explicitly_with_uff_framework(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            bundle_path = self._write_guest_bundle(temp_path / "ch4_bundle.json")
            bundle = load_guest_bundle(bundle_path)
            run_dir = temp_path / "uff_external"
            run_dir.mkdir()

            _copy_widom_template_assets(
                run_dir,
                ("CH4_CUSTOM",),
                forcefield="uff",
                guest_bundles=(bundle,),
            )

            metadata = json.loads((run_dir / "guest_forcefield_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["framework_forcefield"], "uff")
            self.assertEqual(metadata["guests"][0]["name"], "CH4_CUSTOM")
            self.assertNotIn("compatible_framework_forcefields", metadata["guests"][0])

    def test_binary_guests_can_be_paired_explicitly_with_uff_framework(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            run_dir = Path(temp_dir)
            _copy_widom_template_assets(
                run_dir,
                ("CO2_DREIDING", "Xe_GENERICMOFS"),
                forcefield="uff",
            )

            metadata = json.loads((run_dir / "guest_forcefield_metadata.json").read_text(encoding="utf-8"))
            self.assertEqual(metadata["framework_forcefield"], "uff")
            self.assertEqual(
                [guest["name"] for guest in metadata["guests"]],
                ["CO2_DREIDING", "Xe_GENERICMOFS"],
            )

    def test_run_graspa_widom_workflow_supports_uff_forcefield_assets_for_xe(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "uff_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_widom_workflow(
                    cif_path,
                    output_dir=temp_path / "uff_widom_out",
                    eqeq_settings=EqeqChargeSettings(),
                    widom_settings=GraspaWidomSettings(components=("Xe_GENERICMOFS",), forcefield="uff"),
                    graspa_timeout_seconds=30.0,
                )

            mixing_rules_text = (Path(result.widom_run_dir) / "force_field_mixing_rules.def").read_text(encoding="utf-8")
            self.assertEqual(result.widom_settings.forcefield, "uff")
            self.assertIn("// standard UFF Table I (Rappe et al., J. Am. Chem. Soc. 1992)", mixing_rules_text)
            self.assertIn("C              lennard-jones    52.8384", mixing_rules_text)
            self.assertIn("Br             lennard-jones   126.3089", mixing_rules_text)
            metadata = json.loads(
                (Path(result.widom_run_dir) / "guest_forcefield_metadata.json").read_text(encoding="utf-8")
            )
            self.assertEqual(metadata["guests"][0]["model_tag"], "GENERICMOFS")
            self.assertEqual(metadata["guests"][0]["parameter_family"], "genericmofs")
            self.assertEqual(metadata["guests"][0]["parameter_source"], "RASPA GenericMOFs force field.")
            self.assertNotIn("compatible_framework_forcefields", metadata["guests"][0])
            self.assertIn("distinct from", metadata["guests"][0]["provenance_note"])

    def test_calculate_graspa_widom_cli_prints_json_report(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "cli_example.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )
            output_dir = temp_path / "cli_widom"
            buffer = io.StringIO()

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                with contextlib.redirect_stdout(buffer):
                    cli_main(
                        [
                            "calculate",
                            "graspa-widom",
                            str(cif_path),
                            "--output-dir",
                            str(output_dir),
                            "--forcefield",
                            "uff-standard-1992-cofkit-1.0",
                            "--component",
                            "Xe_GENERICMOFS",
                            "--component",
                            "Kr_GENERICMOFS",
                            "--widom-moves-per-component",
                            "2500",
                            "--json",
                        ]
                    )

            report = json.loads(buffer.getvalue())
            self.assertEqual(report["output_dir"], str(output_dir.resolve()))
            self.assertEqual(report["unit_cells"], [1, 2, 3])
            self.assertEqual(report["widom_settings"]["widom_moves_per_component"], 2500)
            self.assertEqual(report["widom_settings"]["production_cycles"], 5000)
            self.assertEqual(
                report["widom_settings"]["forcefield"],
                "uff-standard-1992-cofkit-1.0",
            )
            self.assertEqual(report["framework_forcefield_metadata"]["family"], "uff")
            self.assertEqual(len(report["component_results"]), 2)
            self.assertEqual(report["component_results"][0]["component"], "Xe_GENERICMOFS")
            self.assertEqual(report["component_results"][1]["component"], "Kr_GENERICMOFS")

    def test_run_raspa2_widom_workflow_prepares_inputs_and_parses_results(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_raspa2 = self._write_fake_raspa2_binary(temp_path / "simulate")
            cif_path = temp_path / "raspa2_widom_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_RASPA2_ENV_VAR: str(fake_raspa2),
                },
                clear=False,
            ):
                result = run_graspa_widom_workflow(
                    cif_path,
                    output_dir=temp_path / "raspa2_widom_out",
                    eqeq_settings=EqeqChargeSettings(),
                    widom_settings=GraspaWidomSettings(components=("CO2_DREIDING", "Xe_GENERICMOFS"), backend="raspa2"),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(result.raspa_backend, "raspa2")
            self.assertEqual(result.unit_cells, (1, 2, 3))
            self.assertEqual([row.component for row in result.component_results], ["CO2_DREIDING", "Xe_GENERICMOFS"])
            self.assertAlmostEqual(result.component_results[0].henry, 1.0e-5)
            self.assertTrue(Path(result.data_file_paths[0]).parent.name == "System_0")

            simulation_input = Path(result.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("SimulationType                MonteCarlo", simulation_input)
            self.assertIn("NumberOfCycles                2000000", simulation_input)
            self.assertIn("Forcefield                    COFKit", simulation_input)
            self.assertIn("Framework 0", simulation_input)
            self.assertIn("UnitCells 1 2 3", simulation_input)
            self.assertIn("ExternalTemperature 298", simulation_input)
            self.assertIn("MoleculeDefinition        COFKit", simulation_input)
            self.assertNotIn("UseGPUReduction", simulation_input)
            self.assertNotIn("UnitCells 0", simulation_input)

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(report["raspa_backend"], "raspa2")
            self.assertEqual(report["widom_settings"]["backend"], "raspa2")
            self.assertEqual(report["raspa_binary"], str(fake_raspa2.resolve()))

    def test_run_graspa_isotherm_workflow_prepares_inputs_and_parses_results(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "adsorption_framework.cif"
            cofid = "3:aldehyde:O=Cc1cc(C=O)cc(C=O)c1.2:hydrazide:CCOc1cc(C(=O)NN)cc(C(=O)NN)c1OCC&&hcb&&hydrazone"
            cif_path.write_text(
                f"# COFid: {cofid}\n"
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )
            initial_restart_file = temp_path / "restartfile"
            initial_restart_file.write_text("initial restart sentinel\n", encoding="utf-8")

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_isotherm_workflow(
                    cif_path,
                    output_dir=temp_path / "isotherm_out",
                    eqeq_settings=EqeqChargeSettings(),
                    isotherm_settings=GraspaIsothermSettings(component="CO2_DREIDING", pressures=(10000.0, 500000.0)),
                    initial_restart_file=initial_restart_file,
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(result.unit_cells, (1, 2, 3))
            self.assertEqual(len(result.point_results), 2)
            self.assertTrue(Path(result.eqeq_charged_cif).is_file())
            self.assertTrue(Path(result.results_csv_path).is_file())
            self.assertTrue(Path(result.report_path).is_file())
            self.assertTrue(Path(result.isotherm_framework_cif).is_file())
            self.assertEqual(Path(result.eqeq_charged_cif).read_text(encoding="utf-8").splitlines()[0], f"# COFid: {cofid}")
            self.assertEqual(
                Path(result.isotherm_framework_cif).read_text(encoding="utf-8").splitlines()[0],
                f"# COFid: {cofid}",
            )

            first_point = result.point_results[0]
            second_point = result.point_results[1]
            self.assertEqual(first_point.component, "CO2_DREIDING")
            self.assertEqual(first_point.pressure, 10000.0)
            self.assertAlmostEqual(first_point.loading_mol_per_kg, 0.025)
            self.assertAlmostEqual(first_point.loading_g_per_l, 0.25)
            self.assertAlmostEqual(first_point.heat_of_adsorption_kj_per_mol, -20.1)
            self.assertEqual(second_point.pressure, 500000.0)
            self.assertAlmostEqual(second_point.loading_mol_per_kg, 1.25)
            self.assertAlmostEqual(second_point.loading_g_per_l, 12.5)
            self.assertAlmostEqual(second_point.heat_of_adsorption_kj_per_mol, -25.0)
            self.assertIsNotNone(first_point.initial_restart_file_path)
            self.assertEqual(
                Path(first_point.initial_restart_file_path).read_text(encoding="utf-8"),
                "initial restart sentinel\n",
            )
            self.assertEqual(Path(first_point.initial_restart_file_path).name, "restartfile")
            self.assertEqual(Path(first_point.initial_restart_file_path).parent.parts[-2:], ("RestartInitial", "System_0"))

            simulation_input = Path(first_point.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("NumberOfBlocks 5", simulation_input)
            self.assertIn("Component 0 MoleculeName             CO2_DREIDING", simulation_input)
            self.assertIn("Pressure     10000", simulation_input)
            self.assertIn("TranslationProbability   1", simulation_input)
            self.assertIn("RotationProbability      1", simulation_input)
            self.assertIn("ReinsertionProbability   1", simulation_input)
            self.assertIn("SwapProbability          1", simulation_input)
            self.assertNotIn("WidomProbability", simulation_input)

            csv_text = Path(result.results_csv_path).read_text(encoding="utf-8")
            self.assertIn("pressure_pa", csv_text)
            self.assertIn("loading_mol_per_kg", csv_text)
            self.assertIn("heat_of_adsorption_kj_per_mol", csv_text)

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(report["unit_cells"], [1, 2, 3])
            self.assertEqual(report["isotherm_settings"]["component"], "CO2_DREIDING")
            self.assertEqual(report["isotherm_settings"]["pressures"], [10000.0, 500000.0])
            self.assertEqual(report["point_results"][0]["loading_mol_per_kg"], 0.025)
            self.assertEqual(report["point_results"][0]["loading_mmol_per_g"], 0.025)
            self.assertEqual(report["point_results"][1]["loading_mol_per_kg"], 1.25)
            self.assertTrue(Path(report["point_results"][0]["initial_restart_file_path"]).is_file())

    def test_calculate_graspa_isotherm_cli_prints_json_report(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "cli_adsorption_example.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )
            output_dir = temp_path / "cli_isotherm"
            buffer = io.StringIO()

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                with contextlib.redirect_stdout(buffer):
                    cli_main(
                        [
                            "calculate",
                            "graspa-isotherm",
                            str(cif_path),
                            "--output-dir",
                            str(output_dir),
                            "--component",
                            "Xe_GENERICMOFS",
                            "--pressure",
                            "10000",
                            "--pressure",
                            "100000",
                            "--fugacity-coefficient",
                            "PR-EOS",
                            "--json",
                        ]
                    )

            report = json.loads(buffer.getvalue())
            self.assertEqual(report["output_dir"], str(output_dir.resolve()))
            self.assertEqual(report["unit_cells"], [1, 2, 3])
            self.assertEqual(report["isotherm_settings"]["component"], "Xe_GENERICMOFS")
            self.assertEqual(report["isotherm_settings"]["fugacity_coefficient"], "PR-EOS")
            self.assertEqual(len(report["point_results"]), 2)
            self.assertEqual(report["point_results"][0]["pressure"], 10000.0)
            self.assertEqual(report["point_results"][1]["pressure"], 100000.0)

            simulation_input = Path(report["point_results"][0]["simulation_input_path"]).read_text(encoding="utf-8")
            self.assertIn("FugacityCoefficient      PR-EOS", simulation_input)
            self.assertNotIn("RotationProbability", simulation_input)

    def test_calculate_graspa_isotherm_cli_supports_raspa2_backend(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_raspa2 = self._write_fake_raspa2_binary(temp_path / "simulate")
            cif_path = temp_path / "cli_raspa2_adsorption_example.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )
            output_dir = temp_path / "cli_raspa2_isotherm"
            buffer = io.StringIO()

            with patch.dict(
                os.environ,
                {COFKIT_EQEQ_ENV_VAR: str(fake_eqeq)},
                clear=False,
            ):
                with contextlib.redirect_stdout(buffer):
                    cli_main(
                        [
                            "calculate",
                            "graspa-isotherm",
                            str(cif_path),
                            "--output-dir",
                            str(output_dir),
                            "--backend",
                            "raspa2",
                            "--raspa2-path",
                            str(fake_raspa2),
                            "--component",
                            "CO2_DREIDING",
                            "--pressure",
                            "100000",
                            "--json",
                        ]
                    )

            report = json.loads(buffer.getvalue())
            self.assertEqual(report["raspa_backend"], "raspa2")
            self.assertEqual(report["isotherm_settings"]["backend"], "raspa2")
            self.assertEqual(report["point_results"][0]["loading_mol_per_kg"], 0.25)
            self.assertIsNone(report["point_results"][0]["loading_g_per_l"])
            self.assertEqual(report["point_results"][0]["heat_of_adsorption_kj_per_mol"], -21.0)

            simulation_input = Path(report["point_results"][0]["simulation_input_path"]).read_text(encoding="utf-8")
            self.assertIn("ExternalPressure 100000", simulation_input)
            self.assertIn("NumberOfCycles                200000", simulation_input)
            self.assertIn("MoleculeDefinition       COFKit", simulation_input)
            self.assertNotIn("Pressure     100000", simulation_input)

    def test_run_graspa_mixture_workflow_prepares_inputs_and_parses_selectivity(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "mixture_framework.cif"
            cofid = "3:amine:Nc1ccc(-c2ccc(N)cc2)cc1.2:aldehyde:O=Cc1ccc(C=O)cc1&&sql&&imine"
            cif_path.write_text(
                f"# COFid: {cofid}\n"
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_mixture_workflow(
                    cif_path,
                    output_dir=temp_path / "mixture_out",
                    eqeq_settings=EqeqChargeSettings(),
                    mixture_settings=GraspaMixtureSettings(
                        components=(
                            GraspaMixtureComponentSettings("Kr_GENERICMOFS", 0.1, fugacity_coefficient="PR-EOS"),
                            GraspaMixtureComponentSettings("Xe_GENERICMOFS", 0.9, fugacity_coefficient="PR-EOS"),
                        ),
                        pressures=(10000.0, 100000.0),
                    ),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(result.unit_cells, (1, 2, 3))
            self.assertEqual(len(result.point_results), 2)
            self.assertTrue(Path(result.eqeq_charged_cif).is_file())
            self.assertTrue(Path(result.component_results_csv_path).is_file())
            self.assertTrue(Path(result.selectivity_results_csv_path).is_file())
            self.assertTrue(Path(result.report_path).is_file())
            self.assertEqual(Path(result.eqeq_charged_cif).read_text(encoding="utf-8").splitlines()[0], f"# COFid: {cofid}")
            self.assertEqual(
                Path(result.mixture_framework_cif).read_text(encoding="utf-8").splitlines()[0],
                f"# COFid: {cofid}",
            )

            first_point = result.point_results[0]
            self.assertEqual(first_point.pressure, 10000.0)
            self.assertEqual(first_point.component_results[0].component, "Kr_GENERICMOFS")
            self.assertAlmostEqual(first_point.component_results[0].loading_mol_per_kg, 0.01)
            self.assertAlmostEqual(first_point.component_results[1].loading_mol_per_kg, 0.18)
            self.assertAlmostEqual(first_point.component_results[0].adsorbed_mol_fraction, 0.01 / 0.19)
            self.assertAlmostEqual(first_point.component_results[1].adsorbed_mol_fraction, 0.18 / 0.19)
            self.assertAlmostEqual(first_point.selectivity_results[0].selectivity, 0.5)
            self.assertAlmostEqual(first_point.selectivity_results[1].selectivity, 2.0)
            self.assertTrue(math.isnan(first_point.selectivity_results[1].selectivity_errorbar))
            self.assertIsNone(first_point.selectivity_results[1].to_dict()["selectivity_errorbar"])

            simulation_input = Path(first_point.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("MolFraction              0.1", simulation_input)
            self.assertIn("MolFraction              0.9", simulation_input)
            self.assertIn("IdentityChangeProbability 1", simulation_input)
            self.assertIn("FugacityCoefficient      PR-EOS", simulation_input)
            self.assertNotIn("RotationProbability", simulation_input)

            component_csv_text = Path(result.component_results_csv_path).read_text(encoding="utf-8")
            self.assertIn("adsorbed_mol_fraction", component_csv_text)
            self.assertIn("Kr_GENERICMOFS", component_csv_text)
            self.assertIn("Xe_GENERICMOFS", component_csv_text)
            selectivity_csv_text = Path(result.selectivity_results_csv_path).read_text(encoding="utf-8")
            self.assertIn("selectivity", selectivity_csv_text)
            self.assertIn("Kr_GENERICMOFS", selectivity_csv_text)
            self.assertIn("Xe_GENERICMOFS", selectivity_csv_text)

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(report["unit_cells"], [1, 2, 3])
            self.assertEqual(len(report["point_results"]), 2)
            self.assertEqual(report["point_results"][0]["component_results"][0]["feed_mol_fraction"], 0.1)
            self.assertEqual(report["point_results"][0]["selectivity_results"][1]["selectivity"], 2.0)

    def test_calculate_graspa_mixture_cli_prints_json_report(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_graspa = self._write_fake_graspa_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "cli_mixture_example.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )
            output_dir = temp_path / "cli_mixture"
            buffer = io.StringIO()

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                with contextlib.redirect_stdout(buffer):
                    cli_main(
                        [
                            "calculate",
                            "graspa-mixture",
                            str(cif_path),
                            "--output-dir",
                            str(output_dir),
                            "--component",
                            "CO2_DREIDING:0.25",
                            "--component",
                            "N2_DREIDING:0.75",
                            "--pressure",
                            "10000",
                            "--pressure",
                            "100000",
                            "--fugacity-coefficient",
                            "PR-EOS",
                            "--json",
                        ]
                    )

            report = json.loads(buffer.getvalue())
            self.assertEqual(report["output_dir"], str(output_dir.resolve()))
            self.assertEqual(report["unit_cells"], [1, 2, 3])
            self.assertEqual(len(report["mixture_settings"]["components"]), 2)
            self.assertEqual(report["mixture_settings"]["components"][0]["component"], "CO2_DREIDING")
            self.assertEqual(report["mixture_settings"]["components"][1]["component"], "N2_DREIDING")
            self.assertEqual(len(report["point_results"]), 2)
            self.assertEqual(len(report["point_results"][0]["component_results"]), 2)
            self.assertEqual(len(report["point_results"][0]["selectivity_results"]), 2)
            self.assertAlmostEqual(report["point_results"][0]["selectivity_results"][1]["selectivity"], 2.0)

            simulation_input = Path(report["point_results"][0]["simulation_input_path"]).read_text(encoding="utf-8")
            self.assertIn("MolFraction              0.25", simulation_input)
            self.assertIn("MolFraction              0.75", simulation_input)
            self.assertIn("IdentityChangeProbability 1", simulation_input)
            self.assertIn("RotationProbability      1", simulation_input)
            self.assertIn("FugacityCoefficient      PR-EOS", simulation_input)

    def test_run_raspa2_mixture_workflow_prepares_inputs_and_parses_selectivity(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake")
            fake_raspa2 = self._write_fake_raspa2_binary(temp_path / "simulate")
            cif_path = temp_path / "raspa2_mixture_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_RASPA2_ENV_VAR: str(fake_raspa2),
                },
                clear=False,
            ):
                result = run_graspa_mixture_workflow(
                    cif_path,
                    output_dir=temp_path / "raspa2_mixture_out",
                    eqeq_settings=EqeqChargeSettings(),
                    mixture_settings=GraspaMixtureSettings(
                        components=(
                            GraspaMixtureComponentSettings("Kr_GENERICMOFS", 0.1),
                            GraspaMixtureComponentSettings("Xe_GENERICMOFS", 0.9),
                        ),
                        pressures=(100000.0,),
                        backend="raspa2",
                    ),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(result.raspa_backend, "raspa2")
            first_point = result.point_results[0]
            self.assertAlmostEqual(first_point.component_results[0].loading_mol_per_kg, 0.1)
            self.assertAlmostEqual(first_point.component_results[1].loading_mol_per_kg, 1.8)
            self.assertAlmostEqual(first_point.selectivity_results[0].selectivity, 0.5)
            self.assertTrue(math.isnan(first_point.component_results[0].loading_g_per_l))
            self.assertTrue(math.isnan(first_point.component_results[0].heat_of_adsorption_kj_per_mol))

            simulation_input = Path(first_point.simulation_input_path).read_text(encoding="utf-8")
            self.assertIn("ExternalPressure 100000", simulation_input)
            self.assertIn("MolFraction              0.1", simulation_input)
            self.assertIn("MolFraction              0.9", simulation_input)
            self.assertIn("IdentityChangeProbability 1", simulation_input)
            self.assertNotIn("UseGPUReduction", simulation_input)

    def test_run_graspa_mixture_workflow_leaves_composition_unavailable_for_nan_loading(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(
                temp_path / "graspa_fake",
                mixture_loading_overrides={2: math.nan},
            )
            cif_path = temp_path / "mixture_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_mixture_workflow(
                    cif_path,
                    output_dir=temp_path / "mixture_out",
                    eqeq_settings=EqeqChargeSettings(),
                    mixture_settings=GraspaMixtureSettings(
                        components=(
                            GraspaMixtureComponentSettings("Kr_GENERICMOFS", 0.1, fugacity_coefficient="PR-EOS"),
                            GraspaMixtureComponentSettings("Xe_GENERICMOFS", 0.9, fugacity_coefficient="PR-EOS"),
                        ),
                        pressures=(10000.0,),
                    ),
                    graspa_timeout_seconds=30.0,
                )

            first_point = result.point_results[0]
            kr_result = first_point.component_results[0]
            xe_result = first_point.component_results[1]
            self.assertEqual(kr_result.component, "Kr_GENERICMOFS")
            self.assertEqual(xe_result.component, "Xe_GENERICMOFS")
            self.assertAlmostEqual(kr_result.loading_mol_per_kg, 0.01)
            self.assertTrue(math.isnan(xe_result.loading_mol_per_kg))
            # No fabricated complete composition from an incomplete denominator.
            self.assertTrue(math.isnan(kr_result.adsorbed_mol_fraction))
            self.assertTrue(math.isnan(xe_result.adsorbed_mol_fraction))
            for selectivity_result in first_point.selectivity_results:
                self.assertTrue(math.isnan(selectivity_result.selectivity))

            self.assertTrue(
                any(
                    "Adsorbed mixture composition is unavailable" in warning
                    and "Xe_GENERICMOFS" in warning
                    for warning in first_point.warnings
                )
            )
            self.assertTrue(
                any("Adsorbed mixture composition is unavailable" in warning for warning in result.warnings)
            )
            self.assertTrue(
                any("selectivity values are non-finite" in warning for warning in result.warnings)
            )

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            report_components = report["point_results"][0]["component_results"]
            self.assertIsNone(report_components[0]["adsorbed_mol_fraction"])
            self.assertIsNone(report_components[1]["adsorbed_mol_fraction"])
            self.assertAlmostEqual(report_components[0]["loading_mol_per_kg"], 0.01)
            self.assertIsNone(report_components[1]["loading_mol_per_kg"])
            self.assertTrue(
                any(
                    "Adsorbed mixture composition is unavailable" in warning
                    for warning in report["point_results"][0]["warnings"]
                )
            )
            self.assertTrue(
                any("Adsorbed mixture composition is unavailable" in warning for warning in report["warnings"])
            )
            self.assertIsNone(report["point_results"][0]["selectivity_results"][0]["selectivity"])

            with Path(result.component_results_csv_path).open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 2)
            for row in rows:
                self.assertEqual(row["adsorbed_mol_fraction"], "nan")
                self.assertNotEqual(row["adsorbed_mol_fraction"], "1.0")
            rows_by_component = {row["component"]: row for row in rows}
            self.assertAlmostEqual(float(rows_by_component["Kr_GENERICMOFS"]["loading_mol_per_kg"]), 0.01)
            self.assertEqual(rows_by_component["Xe_GENERICMOFS"]["loading_mol_per_kg"], "nan")

    def test_run_graspa_mixture_workflow_zero_total_loading_reports_measured_zero(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_graspa_binary(
                temp_path / "graspa_fake",
                mixture_loading_overrides={1: 0.0, 2: 0.0},
            )
            cif_path = temp_path / "mixture_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_mixture_workflow(
                    cif_path,
                    output_dir=temp_path / "mixture_out",
                    eqeq_settings=EqeqChargeSettings(),
                    mixture_settings=GraspaMixtureSettings(
                        components=(
                            GraspaMixtureComponentSettings("Kr_GENERICMOFS", 0.1, fugacity_coefficient="PR-EOS"),
                            GraspaMixtureComponentSettings("Xe_GENERICMOFS", 0.9, fugacity_coefficient="PR-EOS"),
                        ),
                        pressures=(10000.0,),
                    ),
                    graspa_timeout_seconds=30.0,
                )

            first_point = result.point_results[0]
            for component_result in first_point.component_results:
                self.assertEqual(component_result.loading_mol_per_kg, 0.0)
                self.assertTrue(math.isnan(component_result.adsorbed_mol_fraction))
                self.assertTrue(math.isfinite(component_result.feed_mol_fraction))
            for selectivity_result in first_point.selectivity_results:
                self.assertTrue(math.isnan(selectivity_result.selectivity))

            self.assertTrue(
                any(
                    "total adsorbed loading is zero" in warning and "measured zero" in warning
                    for warning in first_point.warnings
                )
            )
            self.assertTrue(
                any("total adsorbed loading is zero" in warning for warning in result.warnings)
            )

            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            report_components = report["point_results"][0]["component_results"]
            self.assertEqual(report_components[0]["loading_mol_per_kg"], 0.0)
            self.assertIsNone(report_components[0]["adsorbed_mol_fraction"])
            self.assertTrue(
                any(
                    "total adsorbed loading is zero" in warning
                    for warning in report["point_results"][0]["warnings"]
                )
            )

    def test_calculate_help_lists_graspa_widom(self):
        buffer = io.StringIO()
        with self.assertRaises(SystemExit), contextlib.redirect_stdout(buffer):
            cli_main(["calculate", "--help"])

        self.assertIn("graspa-widom", buffer.getvalue())
        self.assertIn("graspa-isotherm", buffer.getvalue())
        self.assertIn("graspa-mixture", buffer.getvalue())
        self.assertIn("hybrid-mdmc", buffer.getvalue())

    def _write_guest_bundle(self, path: Path) -> Path:
        path.write_text(
            json.dumps(
                {
                    "version": 2,
                    "name": "CH4_CUSTOM",
                    "aliases": ["methane_custom"],
                    "rotatable": False,
                    "parameter_family": "dreiding",
                    "parameter_source": "test methane model",
                    "raspa": {
                        "molecule_definition": (
                            "# critical constants: Temperature [T], Pressure [Pa], and Acentric factor [-]\n"
                            "190.564\n"
                            "4599000.0\n"
                            "0.011\n"
                            "#Number Of Atoms\n"
                            " 1\n"
                            "# Number of groups\n"
                            "1\n"
                            "# methane-group\n"
                            "rigid\n"
                            "# number of atoms\n"
                            "1\n"
                            "# atomic positions\n"
                            "0 C_ch4     0.0 0.0 0.0\n"
                            "# Chiral centers Bond  BondDipoles Bend  UrayBradley InvBend  Torsion Imp. Torsion Bond/Bond Stretch/Bend Bend/Bend Stretch/Torsion Bend/Torsion IntraVDW IntraCoulomb\n"
                            "               0    0            0    0            0       0        0            0         0            0         0               0            0        0            0\n"
                            "# Number of config moves\n"
                            "0\n"
                        ),
                        "pseudo_atom_rows": [
                            "C_ch4      yes     C     C     0          16.04300    0.0      0.0          1.0      0.720  0            0           relative           0",
                        ],
                        "mixing_rule_rows": [
                            "C_ch4          lennard-jones   148.0000   3.73000      // test methane guest bundle",
                        ],
                    },
                    "lammps": {
                        "units": "real",
                        "atom_style": "full",
                        "site_order": ["C_ch4"],
                        "pair_style": "lj/cut/coul/long",
                        "pair_coeff_rows": [
                            "C_ch4 lennard-jones 148.0000 3.73000",
                        ],
                    },
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        return path

    def _write_fake_eqeq_binary(self, path: Path, *, strip_leading_cofid_comment: bool = False) -> Path:
        path.write_text(
            f"#!{sys.executable}\n"
            "from __future__ import annotations\n"
            "import json\n"
            "import sys\n"
            "from pathlib import Path\n"
            "\n"
            f"strip_leading_cofid_comment = {strip_leading_cofid_comment!r}\n"
            "\n"
            "args = sys.argv[1:]\n"
            "if len(args) < 8:\n"
            "    sys.stderr.write('insufficient arguments\\n')\n"
            "    sys.exit(2)\n"
            "\n"
            "input_name = args[0]\n"
            "lambda_value = float(args[1])\n"
            "h_i0 = float(args[2])\n"
            "method = args[4]\n"
            "input_path = Path(input_name)\n"
            "if not input_path.is_file():\n"
            "    sys.stderr.write('missing input\\n')\n"
            "    sys.exit(3)\n"
            "\n"
            "stem = f'{input_name}_EQeq_{method}_{lambda_value:.2f}_{h_i0:.2f}'\n"
            "input_text = input_path.read_text(encoding='utf-8')\n"
            "if strip_leading_cofid_comment and input_text.startswith('# COFid: '):\n"
            "    _, _, input_text = input_text.partition('\\n')\n"
            "import gemmi\n"
            "block = gemmi.cif.read_string(input_text).sole_block()\n"
            "labels = list(block.find_loop('_atom_site_label'))\n"
            "block.set_pair('_audit_creation_method', 'test')\n"
            "table = block.find_loop('_atom_site_label').get_loop()\n"
            "table.add_columns(['_atom_site_charge'], '0.0')\n"
            "doc = gemmi.cif.Document()\n"
            "doc.add_copied_block(block)\n"
            "doc.write_file(stem + '.cif')\n"
            "Path(stem + '.json').write_text(json.dumps({'argv': args}, indent=2), encoding='utf-8')\n"
            "Path('eqeq_invocation.json').write_text(json.dumps({'argv': args}, indent=2), encoding='utf-8')\n"
            "sys.stdout.write('fake eqeq stdout\\n')\n"
            "sys.stderr.write('fake eqeq stderr\\n')\n",
            encoding="utf-8",
        )
        path.chmod(path.stat().st_mode | stat.S_IEXEC)
        return path

    def test_parse_widom_result_files_mixed_schema_merges_disjoint_components(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "mixed.data"
            data_path.write_text(
                "================Rosenbluth Summary For Component [0] (CO2_DREIDING)================\n"
                "Averaged Excess Chemical Potential: -11.00 +/- 0.11\n"
                "Averaged Henry Coefficient [mol/kg/Pa]: 2.00000000e-05 +/- 2.00000000e-06\n"
                "\n"
                "Average Widom excess contribution:\n"
                "==================================\n"
                "[N2_DREIDING] Average Widom excess chemical potential:   -12.00 +/- 0.120000 [-]\n"
                "\n"
                "Average Henry coefficient:\n"
                "==========================\n"
                "[N2_DREIDING] Average Henry coefficient:  3.00000000e-05 +/- 3.00000000e-06 [mol/kg/Pa]\n",
                encoding="utf-8",
            )

            diagnostics: list[str] = []
            results = _parse_widom_result_files((data_path,), diagnostics=diagnostics)

            self.assertEqual([result.component for result in results], ["CO2_DREIDING", "N2_DREIDING"])
            self.assertEqual(
                [result.source_schema for result in results],
                ["graspa", "raspa2"],
            )
            self.assertEqual(results[1].henry, 3.0e-05)
            self.assertTrue(any("Mixed-schema" in diagnostic for diagnostic in diagnostics))

    def test_parse_widom_result_files_detection_is_content_based(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            # A RASPA2-layout file with a gRASPA-looking name must still parse
            # under the RASPA2 schema: detection follows content, not names.
            data_path = Path(temp_dir) / "graspa_output_rosenbluth.data"
            data_path.write_text(
                "Average Widom excess contribution:\n"
                "==================================\n"
                "[Xe_GENERICMOFS] Average Widom excess chemical potential:   -9.00 +/- 0.090000 [-]\n"
                "\n"
                "Average Henry coefficient:\n"
                "==========================\n"
                "[Xe_GENERICMOFS] Average Henry coefficient:  4.00000000e-05 +/- 4.00000000e-06 [mol/kg/Pa]\n",
                encoding="utf-8",
            )

            results = _parse_widom_result_files((data_path,))

            self.assertEqual(len(results), 1)
            self.assertEqual(results[0].component, "Xe_GENERICMOFS")
            self.assertEqual(results[0].source_schema, "raspa2")
            self.assertEqual(results[0].henry, 4.0e-05)

    def test_parse_widom_result_files_mixed_schema_conflicting_duplicate_raises(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "conflicting.data"
            data_path.write_text(
                "================Rosenbluth Summary For Component [0] (CO2_DREIDING)================\n"
                "Averaged Excess Chemical Potential: -11.00 +/- 0.11\n"
                "Averaged Henry Coefficient [mol/kg/Pa]: 2.00000000e-05 +/- 2.00000000e-06\n"
                "\n"
                "Average Henry coefficient:\n"
                "==========================\n"
                "[CO2_DREIDING] Average Henry coefficient:  9.00000000e-05 +/- 9.00000000e-06 [mol/kg/Pa]\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(GraspaParseError, "Ambiguous mixed-schema"):
                _parse_widom_result_files((data_path,), diagnostics=[])

    def test_parse_widom_result_files_mixed_schema_identical_duplicate_dedupes(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "duplicated.data"
            data_path.write_text(
                "================Rosenbluth Summary For Component [0] (CO2_DREIDING)================\n"
                "Averaged Excess Chemical Potential: -11.00 +/- 0.11\n"
                "Averaged Henry Coefficient [mol/kg/Pa]: 2.00000000e-05 +/- 2.00000000e-06\n"
                "\n"
                "Average Widom excess contribution:\n"
                "==================================\n"
                "[CO2_DREIDING] Average Widom excess chemical potential:   -11.00 +/- 0.110000 [-]\n"
                "\n"
                "Average Henry coefficient:\n"
                "==========================\n"
                "[CO2_DREIDING] Average Henry coefficient:  2.00000000e-05 +/- 2.00000000e-06 [mol/kg/Pa]\n",
                encoding="utf-8",
            )

            diagnostics: list[str] = []
            results = _parse_widom_result_files((data_path,), diagnostics=diagnostics)

            self.assertEqual(len(results), 1)
            self.assertEqual(results[0].component, "CO2_DREIDING")
            self.assertTrue(any("identical values" in diagnostic for diagnostic in diagnostics))

    def test_parse_mixture_result_files_mixed_schema_recovers_all_components(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "mixed_mixture.data"
            data_path.write_text(
                "=====================BLOCK AVERAGES (LOADING: mol/kg)=============\n"
                "COMPONENT [1] (CH4_DREIDING)\n"
                "Overall: Average: 0.50000, ErrorBar: 0.05000\n"
                "----------------------------------------------------------\n"
                "==============================================================\n"
                "Number of molecules:\n"
                "====================\n"
                "\n"
                "Component 1 [N2_DREIDING]\n"
                "-------------------------------------------------------------\n"
                "Average loading absolute [mol/kg framework]       0.2500000000 +/-       0.0250000000 [-]\n"
                "\n"
                "Average Widom Rosenbluth factor:\n",
                encoding="utf-8",
            )
            settings = GraspaMixtureSettings(
                components=(
                    GraspaMixtureComponentSettings(component="CH4_DREIDING", mol_fraction=0.5),
                    GraspaMixtureComponentSettings(component="N2_DREIDING", mol_fraction=0.5),
                )
            )

            result = _parse_mixture_result_files(
                (data_path,),
                mixture_settings=settings,
                pressure=100000.0,
                pressure_run_dir=Path(temp_dir),
                simulation_input_path=Path(temp_dir) / "simulation.input",
                graspa_stdout_log_path=Path(temp_dir) / "stdout.log",
                graspa_stderr_log_path=Path(temp_dir) / "stderr.log",
            )

            self.assertEqual(
                {component.component for component in result.component_results},
                {"CH4_DREIDING", "N2_DREIDING"},
            )
            self.assertEqual(
                dict(result.component_source_schemas),
                {"CH4_DREIDING": "graspa", "N2_DREIDING": "raspa2"},
            )
            loadings = {
                component.component: component.loading_mol_per_kg
                for component in result.component_results
            }
            self.assertAlmostEqual(loadings["CH4_DREIDING"], 0.5)
            self.assertAlmostEqual(loadings["N2_DREIDING"], 0.25)
            self.assertTrue(any("Mixed-schema" in warning for warning in result.warnings))

    def test_parse_mixture_result_files_conflicting_schemas_raise(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "conflicting_mixture.data"
            data_path.write_text(
                "=====================BLOCK AVERAGES (LOADING: mol/kg)=============\n"
                "COMPONENT [1] (CH4_DREIDING)\n"
                "Overall: Average: 0.50000, ErrorBar: 0.05000\n"
                "----------------------------------------------------------\n"
                "==============================================================\n"
                "Number of molecules:\n"
                "====================\n"
                "\n"
                "Component 0 [CH4_DREIDING]\n"
                "-------------------------------------------------------------\n"
                "Average loading absolute [mol/kg framework]       0.9000000000 +/-       0.0900000000 [-]\n"
                "\n"
                "Average Widom Rosenbluth factor:\n",
                encoding="utf-8",
            )
            settings = GraspaMixtureSettings(
                components=(GraspaMixtureComponentSettings(component="CH4_DREIDING", mol_fraction=1.0),)
            )

            with self.assertRaisesRegex(GraspaParseError, "Ambiguous mixed-schema"):
                _parse_mixture_result_files(
                    (data_path,),
                    mixture_settings=settings,
                    pressure=100000.0,
                    pressure_run_dir=Path(temp_dir),
                    simulation_input_path=Path(temp_dir) / "simulation.input",
                    graspa_stdout_log_path=Path(temp_dir) / "stdout.log",
                    graspa_stderr_log_path=Path(temp_dir) / "stderr.log",
                )

    def test_parse_mixture_result_files_missing_component_reports_per_schema_coverage(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "incomplete_mixture.data"
            data_path.write_text(
                "=====================BLOCK AVERAGES (LOADING: mol/kg)=============\n"
                "COMPONENT [1] (CH4_DREIDING)\n"
                "Overall: Average: 0.50000, ErrorBar: 0.05000\n"
                "----------------------------------------------------------\n",
                encoding="utf-8",
            )
            settings = GraspaMixtureSettings(
                components=(
                    GraspaMixtureComponentSettings(component="CH4_DREIDING", mol_fraction=0.5),
                    GraspaMixtureComponentSettings(component="N2_DREIDING", mol_fraction=0.5),
                )
            )

            with self.assertRaises(GraspaParseError) as raised:
                _parse_mixture_result_files(
                    (data_path,),
                    mixture_settings=settings,
                    pressure=100000.0,
                    pressure_run_dir=Path(temp_dir),
                    simulation_input_path=Path(temp_dir) / "simulation.input",
                    graspa_stdout_log_path=Path(temp_dir) / "stdout.log",
                    graspa_stderr_log_path=Path(temp_dir) / "stderr.log",
                )

            message = str(raised.exception)
            self.assertIn("missing ['N2_DREIDING']", message)
            self.assertIn("gRASPA block sections provide ['CH4_DREIDING']", message)

    def test_parse_isotherm_result_file_mixed_schema_agreement_warns(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "mixed_isotherm.data"
            data_path.write_text(
                "=====================BLOCK AVERAGES (LOADING: mol/kg)=============\n"
                "COMPONENT [1] (CO2_DREIDING)\n"
                "Overall: Average: 0.25000, ErrorBar: 0.02500\n"
                "----------------------------------------------------------\n"
                "Number of molecules:\n"
                "====================\n"
                "\n"
                "Average loading absolute [mol/kg framework]       0.2500000000 +/-       0.0250000000 [-]\n"
                "\n"
                "Enthalpy of adsorption:\n",
                encoding="utf-8",
            )

            parsed = _parse_isotherm_result_file(data_path, component="CO2_DREIDING")

            self.assertIsNotNone(parsed)
            values, schema, warnings = parsed
            self.assertEqual(schema, "graspa")
            self.assertAlmostEqual(values["loading_mol_per_kg"][0], 0.25)
            self.assertTrue(any("Mixed-schema" in warning for warning in warnings))

    def test_parse_isotherm_result_file_mixed_schema_conflict_raises(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_path = Path(temp_dir) / "conflicting_isotherm.data"
            data_path.write_text(
                "=====================BLOCK AVERAGES (LOADING: mol/kg)=============\n"
                "COMPONENT [1] (CO2_DREIDING)\n"
                "Overall: Average: 0.25000, ErrorBar: 0.02500\n"
                "----------------------------------------------------------\n"
                "Number of molecules:\n"
                "====================\n"
                "\n"
                "Average loading absolute [mol/kg framework]       0.7500000000 +/-       0.0750000000 [-]\n"
                "\n"
                "Enthalpy of adsorption:\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(GraspaParseError, "Ambiguous mixed-schema"):
                _parse_isotherm_result_file(data_path, component="CO2_DREIDING")

    def test_run_graspa_widom_workflow_mixed_schema_output_parses_with_diagnostic(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_mixed_schema_widom_binary(temp_path / "graspa_fake")
            cif_path = temp_path / "example_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                result = run_graspa_widom_workflow(
                    cif_path,
                    output_dir=temp_path / "widom_out",
                    eqeq_settings=EqeqChargeSettings(),
                    widom_settings=GraspaWidomSettings(components=("CO2_DREIDING", "N2_DREIDING")),
                    graspa_timeout_seconds=30.0,
                )

            self.assertEqual(
                [component.component for component in result.component_results],
                ["CO2_DREIDING", "N2_DREIDING"],
            )
            self.assertEqual(
                [component.source_schema for component in result.component_results],
                ["graspa", "raspa2"],
            )
            self.assertTrue(any("Mixed-schema" in warning for warning in result.warnings))
            report = json.loads(Path(result.report_path).read_text(encoding="utf-8"))
            self.assertEqual(report["component_results"][0]["source_schema"], "graspa")
            self.assertEqual(report["component_results"][1]["source_schema"], "raspa2")

    def test_run_graspa_widom_workflow_strict_component_check_names_missing_components(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            fake_eqeq = self._write_fake_eqeq_binary(temp_path / "eqeq_fake", strip_leading_cofid_comment=True)
            fake_graspa = self._write_fake_mixed_schema_widom_binary(
                temp_path / "graspa_fake", drop_last_component=True
            )
            cif_path = temp_path / "example_framework.cif"
            cif_path.write_text(
                "data_example\n"
                "_cell_length_a 26.0\n"
                "_cell_length_b 13.0\n"
                "_cell_length_c 9.0\n"
                "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
                "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
                "C1 C 0.1 0.1 0.1\n",
                encoding="utf-8",
            )

            with patch.dict(
                os.environ,
                {
                    COFKIT_EQEQ_ENV_VAR: str(fake_eqeq),
                    COFKIT_GRASPA_ENV_VAR: str(fake_graspa),
                },
                clear=False,
            ):
                with self.assertRaises(GraspaParseError) as raised:
                    run_graspa_widom_workflow(
                        cif_path,
                        output_dir=temp_path / "widom_out",
                        eqeq_settings=EqeqChargeSettings(),
                        widom_settings=GraspaWidomSettings(components=("CO2_DREIDING", "N2_DREIDING")),
                        graspa_timeout_seconds=30.0,
                    )

            message = str(raised.exception)
            self.assertIn("do not match the requested components exactly", message)
            self.assertIn("missing ['N2_DREIDING']", message)

    def _write_fake_raspa2_binary(self, path: Path) -> Path:
        path.write_text(
            f"#!{sys.executable}\n"
            "from __future__ import annotations\n"
            "import json\n"
            "import re\n"
            "import sys\n"
            "from pathlib import Path\n"
            "\n"
            "simulation_input = Path('simulation.input')\n"
            "if not simulation_input.is_file():\n"
            "    sys.stderr.write('missing simulation.input\\n')\n"
            "    sys.exit(2)\n"
            "\n"
            "text = simulation_input.read_text(encoding='utf-8')\n"
            "if 'SimulationType                MonteCarlo' not in text:\n"
            "    sys.stderr.write('missing RASPA2 simulation type\\n')\n"
            "    sys.exit(3)\n"
            "framework_match = re.search(r'^FrameworkName\\s+(\\S+)', text, re.MULTILINE)\n"
            "unit_cells_match = re.search(r'^UnitCells\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)', text, re.MULTILINE)\n"
            "pressure_match = re.search(r'^ExternalPressure\\s+(\\S+)', text, re.MULTILINE)\n"
            "components = re.findall(r'^Component\\s+\\d+\\s+MoleculeName\\s+(\\S+)', text, re.MULTILINE)\n"
            "mol_fractions = [float(value) for value in re.findall(r'^\\s*MolFraction\\s+(\\S+)', text, re.MULTILINE)]\n"
            "if framework_match is None or unit_cells_match is None or not components:\n"
            "    sys.stderr.write('missing framework/unitcells/components config\\n')\n"
            "    sys.exit(4)\n"
            "framework_name = framework_match.group(1)\n"
            "pressure = float(pressure_match.group(1)) if pressure_match is not None else 0.0\n"
            "if 'WidomProbability' in text:\n"
            "    mode = 'widom'\n"
            "elif mol_fractions and len(components) > 1:\n"
            "    mode = 'mixture'\n"
            "else:\n"
            "    mode = 'isotherm'\n"
            "framework_cif = Path(framework_name + '.cif')\n"
            "if not framework_cif.is_file():\n"
            "    sys.stderr.write('missing framework cif\\n')\n"
            "    sys.exit(5)\n"
            "unit_cells = [int(unit_cells_match.group(1)), int(unit_cells_match.group(2)), int(unit_cells_match.group(3))]\n"
            "Path('raspa2_invocation.json').write_text(\n"
            "    json.dumps(\n"
            "        {\n"
            "            'mode': mode,\n"
            "            'framework_name': framework_name,\n"
            "            'unit_cells': unit_cells,\n"
            "            'pressure': pressure,\n"
            "            'components': components,\n"
            "            'mol_fractions': mol_fractions,\n"
            "        },\n"
            "        indent=2,\n"
            "    ),\n"
            "    encoding='utf-8',\n"
            ")\n"
            "output_dir = Path('Output') / 'System_0'\n"
            "output_dir.mkdir(parents=True, exist_ok=True)\n"
            "data_path = output_dir / f'output_{framework_name}_{unit_cells[0]}.{unit_cells[1]}.{unit_cells[2]}_fake.data'\n"
            "if mode == 'widom':\n"
            "    sections = ['Average Widom excess contribution:', '==================================']\n"
            "    for index, component in enumerate(components):\n"
            "        energy = -10.0 - index\n"
            "        energy_err = 0.1 + index * 0.01\n"
            "        sections.append(f'[{component}] Average Widom excess chemical potential:   {energy:.2f} +/- {energy_err:.6f} [-]')\n"
            "    sections.extend(['', 'Average Henry coefficient:', '=========================='])\n"
            "    for index, component in enumerate(components):\n"
            "        henry = (index + 1) * 1.0e-5\n"
            "        henry_err = (index + 1) * 1.0e-6\n"
            "        sections.append(f'[{component}] Average Henry coefficient:  {henry:.8e} +/- {henry_err:.8e} [mol/kg/Pa]')\n"
            "    data_path.write_text('\\n'.join(sections) + '\\n', encoding='utf-8')\n"
            "elif mode == 'mixture':\n"
            "    sections = ['Number of molecules:', '====================', '']\n"
            "    for index, (component, mol_fraction) in enumerate(zip(components, mol_fractions), start=1):\n"
            "        loading_mol = pressure / 100000.0 * mol_fraction * index\n"
            "        loading_err = loading_mol * 0.1\n"
            "        sections.extend([\n"
            "            f'Component {index - 1} [{component}]',\n"
            "            '-------------------------------------------------------------',\n"
            "            f'Average loading absolute [mol/kg framework]       {loading_mol:.10f} +/-       {loading_err:.10f} [-]',\n"
            "            '',\n"
            "        ])\n"
            "    sections.append('Average Widom Rosenbluth factor:')\n"
            "    data_path.write_text('\\n'.join(sections) + '\\n', encoding='utf-8')\n"
            "else:\n"
            "    loading_mol = pressure / 100000.0 * 0.25\n"
            "    loading_err = loading_mol * 0.1\n"
            "    heat = -20.0 - pressure / 100000.0\n"
            "    data_path.write_text(\n"
            "        'Number of molecules:\\n'\n"
            "        '====================\\n\\n'\n"
            "        f'Average loading absolute [mol/kg framework]       {loading_mol:.10f} +/-       {loading_err:.10f} [-]\\n\\n'\n"
            "        'Enthalpy of adsorption:\\n'\n"
            "        '=======================\\n\\n'\n"
            "        '\\tTotal enthalpy of adsorption\\n'\n"
            "        '\\t----------------------------\\n'\n"
            "        f'\\tAverage          {-3200.0:.5f} +/-          {52.0:.6f} [K]\\n'\n"
            "        f'\\t                   {heat:.5f} +/-           {0.5:.6f} [KJ/MOL]\\n',\n"
            "        encoding='utf-8',\n"
            "    )\n"
            "sys.stdout.write('fake raspa2 stdout\\n')\n",
            encoding="utf-8",
        )
        path.chmod(path.stat().st_mode | stat.S_IEXEC)
        return path

    def _write_fake_graspa_binary(
        self,
        path: Path,
        *,
        mixture_loading_overrides: dict[int, float] | None = None,
    ) -> Path:
        override_items = ", ".join(
            f"{index}: float('nan')" if math.isnan(value) else f"{index}: {value!r}"
            for index, value in (mixture_loading_overrides or {}).items()
        )
        path.write_text(
            f"#!{sys.executable}\n"
            "from __future__ import annotations\n"
            "import json\n"
            "import re\n"
            "import sys\n"
            "from pathlib import Path\n"
            "\n"
            "simulation_input = Path('simulation.input')\n"
            "if not simulation_input.is_file():\n"
            "    sys.stderr.write('missing simulation.input\\n')\n"
            "    sys.exit(2)\n"
            "\n"
            "text = simulation_input.read_text(encoding='utf-8')\n"
            "framework_match = re.search(r'^FrameworkName\\s+(\\S+)', text, re.MULTILINE)\n"
            "unit_cells_match = re.search(r'^UnitCells\\s+0\\s+(\\d+)\\s+(\\d+)\\s+(\\d+)', text, re.MULTILINE)\n"
            "pressure_match = re.search(r'^Pressure\\s+(\\S+)', text, re.MULTILINE)\n"
            "components = re.findall(r'^Component\\s+\\d+\\s+MoleculeName\\s+(\\S+)', text, re.MULTILINE)\n"
            "mol_fractions = [float(value) for value in re.findall(r'^\\s*MolFraction\\s+(\\S+)', text, re.MULTILINE)]\n"
            "if framework_match is None or unit_cells_match is None or pressure_match is None:\n"
            "    sys.stderr.write('missing framework/unitcells config\\n')\n"
            "    sys.exit(3)\n"
            "\n"
            "framework_name = framework_match.group(1)\n"
            "pressure = float(pressure_match.group(1))\n"
            "if 'WidomProbability' in text:\n"
            "    mode = 'widom'\n"
            "elif mol_fractions and len(components) > 1:\n"
            "    mode = 'mixture'\n"
            "else:\n"
            "    mode = 'isotherm'\n"
            "framework_cif = Path(framework_name + '.cif')\n"
            "if not framework_cif.is_file():\n"
            "    sys.stderr.write('missing framework cif\\n')\n"
            "    sys.exit(4)\n"
            "\n"
            "unit_cells = [int(unit_cells_match.group(1)), int(unit_cells_match.group(2)), int(unit_cells_match.group(3))]\n"
            "Path('graspa_invocation.json').write_text(\n"
            "    json.dumps(\n"
            "        {\n"
            "            'mode': mode,\n"
            "            'framework_name': framework_name,\n"
            "            'unit_cells': unit_cells,\n"
            "            'pressure': pressure,\n"
            "            'components': components,\n"
            "            'mol_fractions': mol_fractions,\n"
            "        },\n"
            "        indent=2,\n"
            "    ),\n"
            "    encoding='utf-8',\n"
            ")\n"
            "\n"
            "output_dir = Path('Output')\n"
            "output_dir.mkdir(exist_ok=True)\n"
            "data_path = output_dir / 'System_0_fake.data'\n"
            "if mode == 'widom':\n"
            "    sections = []\n"
            "    for index, component in enumerate(components):\n"
            "        energy = -10.0 - index\n"
            "        energy_err = 0.1 + index * 0.01\n"
            "        henry = (index + 1) * 1.0e-5\n"
            "        henry_err = (index + 1) * 1.0e-6\n"
            "        sections.append(\n"
            "            '================Rosenbluth Summary For Component '\n"
            "            f'[{index}] ({component})================\\n'\n"
            "            f'Averaged Excess Chemical Potential: {energy:.2f} +/- {energy_err:.2f}\\n'\n"
            "            f'Averaged Henry Coefficient [mol/kg/Pa]: {henry:.8e} +/- {henry_err:.8e}\\n'\n"
            "        )\n"
            "    data_path.write_text('\\n'.join(sections), encoding='utf-8')\n"
            "elif mode == 'mixture':\n"
            "    sections = [\n"
            "        '================= MOL FRACTIONS =================',\n"
            "    ]\n"
            "    for index, (component, mol_fraction) in enumerate(zip(components, mol_fractions), start=1):\n"
            "        sections.append(f'Component [{index}] ({component}), Mol Fraction: {mol_fraction:.5f}')\n"
            "    sections.append('=================================================')\n"
            "    sections.append('==============================================================')\n"
            "    sections.append('============= BLOCK AVERAGES (HEAT OF ADSORPTION: kJ/mol) =========')\n"
            "    for index, (component, mol_fraction) in enumerate(zip(components, mol_fractions), start=1):\n"
            "        heat = -15.0 - index - pressure / 100000.0\n"
            "        heat_err = 0.5\n"
            "        sections.extend([\n"
            "            f'COMPONENT [{index}] ({component})',\n"
            "            f'Overall: Average: {heat:.5f}, ErrorBar: {heat_err:.5f}',\n"
            "            '-----------------------------',\n"
            "        ])\n"
            "    sections.append('==============================================================')\n"
            "    sections.append('=====================BLOCK AVERAGES (LOADING: mol/kg)=============')\n"
            "    for index, (component, mol_fraction) in enumerate(zip(components, mol_fractions), start=1):\n"
            "        loading_mol = pressure / 100000.0 * mol_fraction * index\n"
            f"        loading_overrides = {{{override_items}}}\n"
            "        if index in loading_overrides:\n"
            "            loading_mol = loading_overrides[index]\n"
            "        loading_err = loading_mol * 0.1\n"
            "        sections.extend([\n"
            "            f'COMPONENT [{index}] ({component})',\n"
            "            f'Overall: Average: {loading_mol:.5f}, ErrorBar: {loading_err:.5f}',\n"
            "            '----------------------------------------------------------',\n"
            "        ])\n"
            "    sections.append('==============================================================')\n"
            "    sections.append('=====================BLOCK AVERAGES (LOADING: g/L)=============')\n"
            "    for index, (component, mol_fraction) in enumerate(zip(components, mol_fractions), start=1):\n"
            "        loading_mol = pressure / 100000.0 * mol_fraction * index\n"
            "        loading_err = loading_mol * 0.1\n"
            "        loading_gpl = loading_mol * 10.0\n"
            "        loading_gpl_err = loading_err * 10.0\n"
            "        sections.extend([\n"
            "            f'COMPONENT [{index}] ({component})',\n"
            "            f'Overall: Average: {loading_gpl:.5f}, ErrorBar: {loading_gpl_err:.5f}',\n"
            "            '----------------------------------------------------------',\n"
            "        ])\n"
            "    data_path.write_text('\\n'.join(sections) + '\\n', encoding='utf-8')\n"
            "else:\n"
            "    component = components[0]\n"
            "    loading_mol = pressure / 100000.0 * 0.25\n"
            "    loading_err = loading_mol * 0.1\n"
            "    loading_gpl = loading_mol * 10.0\n"
            "    loading_gpl_err = loading_err * 10.0\n"
            "    heat = -20.0 - pressure / 100000.0\n"
            "    heat_err = 0.5\n"
            "    data_path.write_text(\n"
            "        '==============================================================\\n'\n"
            "        '=====================BLOCK AVERAGES (LOADING: mol/kg)=============\\n'\n"
            "        f'COMPONENT [1] ({component})\\n'\n"
            "        f'Overall: Average: {loading_mol:.5f}, ErrorBar: {loading_err:.5f}\\n'\n"
            "        '----------------------------------------------------------\\n'\n"
            "        '==============================================================\\n'\n"
            "        '=====================BLOCK AVERAGES (LOADING: g/L)=============\\n'\n"
            "        f'COMPONENT [1] ({component})\\n'\n"
            "        f'Overall: Average: {loading_gpl:.5f}, ErrorBar: {loading_gpl_err:.5f}\\n'\n"
            "        '----------------------------------------------------------\\n'\n"
            "        '==============================================================\\n'\n"
            "        '============= BLOCK AVERAGES (HEAT OF ADSORPTION: kJ/mol) =========\\n'\n"
            "        f'COMPONENT [1] ({component})\\n'\n"
            "        f'Overall: Average: {heat:.5f}, ErrorBar: {heat_err:.5f}\\n'\n"
            "        '-----------------------------\\n',\n"
            "        encoding='utf-8',\n"
            "    )\n"
            "sys.stdout.write('fake graspa stdout\\n')\n",
            encoding="utf-8",
        )
        path.chmod(path.stat().st_mode | stat.S_IEXEC)
        return path

    def _write_fake_mixed_schema_widom_binary(self, path: Path, *, drop_last_component: bool = False) -> Path:
        drop_clause = "components = components[:-1]\n" if drop_last_component else ""
        path.write_text(
            f"#!{sys.executable}\n"
            "from __future__ import annotations\n"
            "import re\n"
            "import sys\n"
            "from pathlib import Path\n"
            "\n"
            "simulation_input = Path('simulation.input')\n"
            "if not simulation_input.is_file():\n"
            "    sys.stderr.write('missing simulation.input\\n')\n"
            "    sys.exit(2)\n"
            "text = simulation_input.read_text(encoding='utf-8')\n"
            "components = re.findall(r'^Component\\s+\\d+\\s+MoleculeName\\s+(\\S+)', text, re.MULTILINE)\n"
            "if not components:\n"
            "    sys.stderr.write('missing components\\n')\n"
            "    sys.exit(3)\n"
            f"{drop_clause}"
            "output_dir = Path('Output')\n"
            "output_dir.mkdir(exist_ok=True)\n"
            "data_path = output_dir / 'System_0_fake.data'\n"
            "sections = []\n"
            "graspa_components = components[:1]\n"
            "raspa2_components = components[1:]\n"
            "for index, component in enumerate(graspa_components):\n"
            "    sections.append(\n"
            "        '================Rosenbluth Summary For Component '\n"
            "        f'[{index}] ({component})================\\n'\n"
            "        f'Averaged Excess Chemical Potential: {-10.0 - index:.2f} +/- {0.1 + index * 0.01:.2f}\\n'\n"
            "        f'Averaged Henry Coefficient [mol/kg/Pa]: {(index + 1) * 1.0e-5:.8e} +/- {(index + 1) * 1.0e-6:.8e}\\n'\n"
            "    )\n"
            "if raspa2_components:\n"
            "    sections.append('Average Widom excess contribution:\\n==================================')\n"
            "    for offset, component in enumerate(raspa2_components, start=1):\n"
            "        sections.append(\n"
            "            f'[{component}] Average Widom excess chemical potential:   {-10.0 - offset:.2f} +/- {0.1 + offset * 0.01:.6f} [-]'\n"
            "        )\n"
            "    sections.append('\\nAverage Henry coefficient:\\n==========================')\n"
            "    for offset, component in enumerate(raspa2_components, start=1):\n"
            "        sections.append(\n"
            "            f'[{component}] Average Henry coefficient:  {(offset + 1) * 1.0e-5:.8e} +/- {(offset + 1) * 1.0e-6:.8e} [mol/kg/Pa]'\n"
            "        )\n"
            "data_path.write_text('\\n'.join(sections) + '\\n', encoding='utf-8')\n"
            "sys.stdout.write('fake mixed-schema graspa stdout\\n')\n",
            encoding="utf-8",
        )
        path.chmod(path.stat().st_mode | stat.S_IEXEC)
        return path


if __name__ == "__main__":
    unittest.main()
