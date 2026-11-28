"""`mechanet review`: finished structures collect did not accept, the cycles they hold up, decisions."""

import contextlib
import io
import sys
import unittest
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parent))


from mechanet.cli import main  # noqa: E402
from mechanet.review import classify, describe_changes  # noqa: E402

REFERENCES = {
    "temperature_K": 298.15,
    "protocol_id": "synthetic test references",
    "H2": {"energy_e0_eV": -6.77398545, "free_energy_correction_eV": -0.121865, "phase": "gas"},
    "H2O": {
        "energy_e0_eV": -14.24029443,
        "free_energy_correction_eV": -0.017671,
        "phase": "liquid",
        "Gcorr_pressure_bar": 0.031,
    },
    "oxygen_reference": {"method": "water_formation", "delta_G_2H2O_to_O2_2H2_eV": 4.92, "temperature_K": 298.15},
}
META = {
    "atom_ids": ["a0003", "a0011", "a0058", "a0065", "a0066", "a0079", "d_a0065", "p_a0065"],
    "symbols": ["Fe", "Ni", "O", "O", "O", "H", "O", "H"],
}


def run_cli(*argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main(list(argv))
    return code, out.getvalue()


class DescribeTests(unittest.TestCase):
    def test_a_proton_relay_reads_in_order(self):
        topology = {
            "lost_bonds": [["a0058", "a0079"], ["d_a0065", "p_a0065"]],
            "new_bonds": [["a0058", "p_a0065"], ["a0066", "a0079"]],
            "lost_active_metal_contacts": [["a0003", "a0065"]],
            "microstate": {"status": "metal_attachment_changed", "reason": "active metal-ligand contacts changed"},
        }
        self.assertEqual(
            describe_changes(topology, META),
            [
                "H p_a0065 moved from O d_a0065 to O a0058",
                "H a0079 moved from O a0058 to O a0066",
                "O a0065 is no longer bound to Fe a0003",
                "a bond between the metal and an adsorbate or ligand changed",
            ],
        )

    def test_bonds_contacts_and_reasons(self):
        topology = {
            "lost_bonds": [["a0065", "d_a0065"]],
            "new_bonds": [["a0058", "a0066"]],
            "new_active_metal_contacts": [["a0011", "a0058"]],
            "missing_expected_bonds": [["a0065", "d_a0065"], ["d_a0065", "p_a0065"]],
            "shared_proton_transfers": [{"H": "a0079", "from": "a0058", "to": "a0066"}],
            "microstate": {"status": "outside_site_model", "reason": "p_a0065 is not bonded to any oxygen"},
        }
        self.assertEqual(
            describe_changes(topology, META),
            [
                "the O a0065–O d_a0065 bond broke",
                "a O a0058–O a0066 bond formed",
                "the shared H a0079 moved from O a0058 to O a0066",
                "the expected O d_a0065–H p_a0065 bond is missing",
                "O a0058 is now bound to Ni a0011",
                "outside the site model: p_a0065 is not bonded to any oxygen",
            ],
        )
        self.assertEqual(
            describe_changes({"microstate": {"status": "unlisted_microstate"}}, META),
            ["the new arrangement of the sites is not an intermediate of this campaign"],
        )

    def test_classify(self):
        def row(valid, assigned, status="connectivity_retained", usable=True):
            topology = {"status": status, "valid_for_assigned_node": usable, "assigned_node_id": assigned}
            return {
                "state_id": "s",
                "node_id": "n",
                "final_valid": valid,
                "final_assigned_node_id": assigned,
                "final_topology": topology,
            }

        self.assertEqual(classify(row(True, "n")), ("accepted", "n"))
        self.assertEqual(classify(row(True, "m", "reassigned_to_existing_node")), ("reassigned", "m"))
        self.assertEqual(classify(row(True, "n", "accepted_by_explicit_review")), ("reviewed", "n"))
        self.assertEqual(classify(row(True, "m", "assigned_by_explicit_review")), ("reviewed", "m"))
        self.assertEqual(
            classify(row(False, None, "changed_connectivity_needs_review", usable=False)), ("needs_review", None)
        )
        self.assertEqual(classify(row(False, "n")), ("rejected", None))


if __name__ == "__main__":
    unittest.main()
