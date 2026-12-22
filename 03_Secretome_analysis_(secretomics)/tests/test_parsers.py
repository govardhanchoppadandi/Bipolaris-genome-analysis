"""Small offline regression tests for TSV headers and NetGPI class labels."""
import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

netgpi = load("netgpi", "03_NetGPI/run_bipolaris_netgpi.py")

class NetGPITest(unittest.TestCase):
    def test_negative_and_positive(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "summary.txt"
            f.write_text("# NetGPI 1.1\na\t3\tNot GPI-Anchored\t-\t0.99\t*\nb\t4\tGPI-Anchored\t2\t0.90\tA\n")
            gpi, negative, lengths = netgpi.parse_netgpi_summary(f)
            self.assertEqual(gpi, {"b"})
            self.assertEqual(negative, {"a"})
            netgpi.validate_predictions({"a":SimpleNamespace(seq="AAA"), "b":SimpleNamespace(seq="AAAA")}, gpi, negative, lengths)
            with self.assertRaises(ValueError):
                netgpi.validate_predictions({"a":SimpleNamespace(seq="AA"), "b":SimpleNamespace(seq="AAAA")}, gpi, negative, lengths)
            f.write_text("a 3 Not GPI-Anchored - 0.99 *\na 3 GPI-Anchored 2 0.90 A\n")
            with self.assertRaises(ValueError):
                netgpi.parse_netgpi_summary(f)

class SignalPTest(unittest.TestCase):
    def test_tab_separated_prediction_ids(self):
        sp = load("signalp_fastas", "01_SignalP_workflow/signalp_fastas.py")
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "predictions.txt"
            f.write_text("# SignalP-6.0\na hypothetical protein description\tSP\t0.01\t0.99\nb description\tOTHER\t1\t0\n")
            self.assertEqual(sp.load_predictions(f), {"a": "SP", "b": "OTHER"})
            f.write_text("a\tSP\t0.01\t0.99\na\tOTHER\t1\t0\n")
            with self.assertRaises(ValueError):
                sp.load_predictions(f)

    def test_descriptive_header_and_recovery(self):
        try:
            import Bio
        except ImportError:
            self.skipTest("Biopython not installed")
        sp = load("signalp_fastas", "01_SignalP_workflow/signalp_fastas.py")
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            f = d / "prediction_results.txt"
            source = d / "proteome.faa"
            source.write_text(">a hypothetical protein description\nAMZ\n>b description\nAAAA\n")
            f.write_text("# SignalP-6.0\na hypothetical protein description\tSP\t0.01\t0.99\nb description\tOTHER\t1\t0\n")
            records, replacements, _ = sp.clean_records(source)
            selected = sp.selected_records(records, sp.load_predictions(f))
            self.assertEqual([r.id for r in selected], ["a"])
            self.assertEqual(str(selected[0].seq), "AMX")
            self.assertEqual(replacements["Z"], 1)

if __name__ == "__main__":
    unittest.main()
