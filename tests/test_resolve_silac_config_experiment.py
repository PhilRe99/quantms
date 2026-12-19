"""Regression tests for experiment-wide SILAC chemistry resolution."""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESOLVER_SCRIPT = REPO_ROOT / "bin/resolve_silac_config_experiment.py"
DEFAULT_CHEMISTRY = REPO_ROOT / "assets/silac_chemistry.json"

sys.path.insert(0, str(REPO_ROOT / "bin"))
import resolve_silac_config_experiment as resolver  # noqa: E402


class ResolverTestCase(unittest.TestCase):
    """Base test case providing temporary metadata writers and CLI invocation."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory(prefix="silac-resolver-test-")
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.openms = self.root / "study_config.tsv"
        self.design = self.root / "study_openms_design.tsv"
        self.sdrf = self.root / "study.sdrf.tsv"
        self.chemistry = self.root / "chemistry.json"
        self.output = self.root / "silac_config.json"
        self.chemistry.write_text(DEFAULT_CHEMISTRY.read_text())

    def write_openms(self, rows, fieldnames=None):
        columns = fieldnames or [
            "URI",
            "Filename",
            "FixedModifications",
            "VariableModifications",
            "Label",
        ]
        with self.openms.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, delimiter="\t", fieldnames=columns)
            writer.writeheader()
            for row in rows:
                writer.writerow(row)

    def write_design(self, file_rows, sample_rows=None, include_separator=True):
        lines = ["Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample"]
        for fg, frac, filepath, label, sample in file_rows:
            lines.append(f"{fg}\t{frac}\t{filepath}\t{label}\t{sample}")
        if include_separator:
            lines.append("")
            lines.append("Sample\tMSstats_Condition\tMSstats_BioReplicate")
            for sample, condition, rep in (sample_rows or [("1", "A", "1"), ("2", "B", "2")]):
                lines.append(f"{sample}\t{condition}\t{rep}")
        self.design.write_text("\n".join(lines) + "\n")

    def write_sdrf(self, rows, header=None):
        columns = header or ["source name", "comment[data file]", "comment[label]"]
        lines = ["\t".join(columns)]
        for row in rows:
            lines.append("\t".join(row))
        self.sdrf.write_text("\n".join(lines) + "\n")

    def write_duplex_fixture(
        self,
        filename="run1.raw",
        design_path="run1.mzML",
        uri="ftp://example.org/data/run1.raw",
        fixed="Carbamidomethyl (C)",
        variable="Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
        sdrf_labels=("SILAC light", "SILAC heavy"),
        design_labels=("1", "2"),
    ):
        self.write_openms([
            {
                "URI": uri,
                "Filename": filename,
                "FixedModifications": fixed,
                "VariableModifications": variable,
                "Label": "SILAC",
            }
        ])
        self.write_design([
            (1, 1, design_path, label, str(idx))
            for idx, label in enumerate(design_labels, start=1)
        ])
        self.write_sdrf([
            (f"S{idx}", filename.strip(), label)
            for idx, label in enumerate(sdrf_labels, start=1)
        ])

    def run_cli(self, chemistry=None, extra_args=()):
        self.output.unlink(missing_ok=True)
        command = [
            sys.executable,
            str(RESOLVER_SCRIPT),
            str(self.openms),
            str(self.design),
            str(self.sdrf),
            str(self.output),
            str(chemistry or self.chemistry),
            *extra_args,
        ]
        return subprocess.run(command, capture_output=True, text=True)

    def load_output(self):
        return json.loads(self.output.read_text())


class AcquisitionNormalizationAndMatchingTests(ResolverTestCase):
    def test_run_stem_strips_compression_and_spectra_extensions(self):
        cases = [
            ("run1.raw", "run1"),
            ("run1.RAW", "run1"),
            ("run1.mzML", "run1"),
            ("run1.MZML", "run1"),
            ("dir/sub/run1.raw.gz", "run1"),
            ("dir/sub/run1.mzML.gz", "run1"),
            ("dir/sub/run1.raw.tar.gz", "run1"),
            ("dir/sub/run1.mzML.tar", "run1"),
            ("dir/sub/run1.RAW.ZIP", "run1"),
            ("  dir/run.v1.2 final.raw.gz  ", "run.v1.2 final"),
            (".raw", ""),
            (".raw.gz", ""),
        ]
        for filename, expected in cases:
            with self.subTest(filename=filename):
                self.assertEqual(resolver.run_stem(filename), expected)

    def test_compressed_and_converted_filenames_match_and_preserve_sdrf_key(self):
        cases = [
            ("0600_F1_R1.raw.gz", "0600_F1_R1.raw"),
            ("0600_F1_R1.mzML.gz", "0600_F1_R1.mzML"),
            ("run.v1.2 final.RAW.tar.gz", "converted/run.v1.2 final.mzML"),
            ("dir/run1.raw", "other/run1.mzML"),
        ]
        for filename, design_path in cases:
            with self.subTest(filename=filename):
                self.write_duplex_fixture(
                    filename=filename,
                    design_path=design_path,
                    uri="ftp://pride.example/archive/different%20name.raw.gz?download=1",
                )
                result = self.run_cli()
                self.assertEqual(result.returncode, 0, result.stderr)
                config = self.load_output()
                self.assertEqual(list(config.keys()), [filename])
                self.assertEqual(config[filename]["ffm_labels"], "[][Lys8,Arg10]")

    def test_whitespace_in_metadata_fields_is_trimmed_consistently(self):
        self.write_openms([
            {
                "URI": "ftp://example.org/run1.raw",
                "Filename": "  run1.raw  ",
                "FixedModifications": "Carbamidomethyl (C)",
                "VariableModifications": "Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
                "Label": " SILAC ",
            }
        ])
        self.write_design([
            (1, 1, "  run1.mzML ", " 1 ", "1"),
            (1, 1, "  run1.mzML ", " 2 ", "2"),
        ])
        self.write_sdrf([
            ("S1", " run1.raw ", " SILAC light "),
            ("S2", " run1.raw ", " SILAC heavy "),
        ])
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(list(self.load_output().keys()), ["run1.raw"])

    def test_missing_unexpected_and_duplicate_acquisitions_fail(self):
        # Missing in experimental design
        self.write_openms([
            {"URI": "r1.raw", "Filename": "r1.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
            {"URI": "r2.raw", "Filename": "r2.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
        ])
        self.write_design([(1, 1, "r1.mzML", "1", "1"), (1, 1, "r1.mzML", "2", "2")])
        self.write_sdrf([
            ("S1", "r1.raw", "SILAC light"), ("S2", "r1.raw", "SILAC heavy"),
            ("S3", "r2.raw", "SILAC light"), ("S4", "r2.raw", "SILAC heavy"),
        ])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Acquisition mismatch in experimental design", result.stderr)
        self.assertIn("missing=['r2']", result.stderr)
        self.assertFalse(self.output.exists())

        # Unexpected in SDRF
        self.write_openms([
            {"URI": "r1.raw", "Filename": "r1.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
        ])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Acquisition mismatch in SDRF", result.stderr)
        self.assertIn("unexpected=['r2']", result.stderr)

        # Duplicate exact filename in OpenMS config
        self.write_openms([
            {"URI": "a/r1.raw", "Filename": "r1.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
            {"URI": "b/r1.raw", "Filename": "r1.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
        ])
        self.write_sdrf([("S1", "r1.raw", "SILAC light"), ("S2", "r1.raw", "SILAC heavy")])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate acquisition in OpenMS configuration", result.stderr)

        # Duplicate normalized stem across distinct directories
        self.write_openms([
            {"URI": "a/r1.raw", "Filename": "dir1/r1.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
            {"URI": "b/r1.raw", "Filename": "dir2/r1.raw", "FixedModifications": "", "VariableModifications": "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", "Label": "SILAC"},
        ])
        self.write_design([
            (1, 1, "dir1/r1.mzML", "1", "1"), (1, 1, "dir1/r1.mzML", "2", "2"),
            (2, 1, "dir2/r1.mzML", "1", "3"), (2, 1, "dir2/r1.mzML", "2", "4"),
        ])
        self.write_sdrf([
            ("S1", "dir1/r1.raw", "SILAC light"), ("S2", "dir1/r1.raw", "SILAC heavy"),
            ("S3", "dir2/r1.raw", "SILAC light"), ("S4", "dir2/r1.raw", "SILAC heavy"),
        ])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate acquisition r1 in OpenMS configuration", result.stderr)

    def test_malformed_openms_and_experimental_design_errors(self):
        # Non-SILAC label
        self.write_duplex_fixture()
        self.write_openms([
            {"URI": "run1.raw", "Filename": "run1.raw", "FixedModifications": "", "VariableModifications": "", "Label": "label free sample"},
        ])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Unexpected label", result.stderr)

        # Missing required OpenMS column
        self.write_openms([{"URI": "run1.raw", "Label": "SILAC"}], fieldnames=["URI", "Label"])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("has no Filename column", result.stderr)

        # Missing table separator in experimental design
        self.write_duplex_fixture()
        self.write_design([(1, 1, "run1.mzML", "1", "1"), (1, 1, "run1.mzML", "2", "2")], include_separator=False)
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Missing experimental design table separator", result.stderr)

        # Duplicate design label
        self.write_design([(1, 1, "run1.mzML", "1", "1"), (1, 1, "run1.mzML", "1", "2")])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate design label 1", result.stderr)

        # Unsupported design label
        self.write_design([(1, 1, "run1.mzML", "1", "1"), (1, 1, "run1.mzML", "4", "2")])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Unsupported design label", result.stderr)


class ChannelTopologyAndSdrfTests(ResolverTestCase):
    def test_duplex_light_heavy_and_light_medium_and_nt_encoding(self):
        cases = [
            (
                ("SILAC light", "SILAC heavy"),
                "Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
                "[][Lys8,Arg10]",
                "Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
                [0, 1, 1],
            ),
            (
                ("SILAC light", "SILAC medium"),
                "Oxidation (M),Label:2H(4) (K),Label:13C(6) (R)",
                "[][Lys4,Arg6]",
                "Oxidation (M),Label:2H(4) (K),Label:13C(6) (R)",
                [0, 1, 1],
            ),
            (
                ("NT=SILAC light;AC=PRIDE:0000326", "NT=SILAC Medium;AC=PRIDE:0000327"),
                "Oxidation (M),Label:2H(4) (K),Label:13C(6) (R)",
                "[][Lys4,Arg6]",
                "Oxidation (M),Label:2H(4) (K),Label:13C(6) (R)",
                [0, 1, 1],
            ),
        ]
        for sdrf_labels, variable, expected_ffm, expected_var, expected_bin in cases:
            with self.subTest(sdrf_labels=sdrf_labels):
                self.write_duplex_fixture(variable=variable, sdrf_labels=sdrf_labels)
                result = self.run_cli()
                self.assertEqual(result.returncode, 0, result.stderr)
                entry = self.load_output()["run1.raw"]
                self.assertEqual(entry["ffm_labels"], expected_ffm)
                self.assertEqual(entry["variable_modifications"], expected_var)
                self.assertEqual(entry["binary_modifications"], expected_bin)
                self.assertEqual(entry["chemistry_source"], "sdrf_declared")

    def test_triplex_chemistry_and_binary_group_alignment(self):
        self.write_duplex_fixture(
            variable=(
                "Acetyl (Protein N-term),Oxidation (M),"
                "Label:2H(4) (K),Label:13C(6) (R),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)"
            ),
            sdrf_labels=("SILAC light", "SILAC medium", "SILAC heavy"),
            design_labels=("1", "2", "3"),
        )
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        entry = self.load_output()["run1.raw"]
        self.assertEqual(entry["ffm_labels"], "[][Lys4,Arg6][Lys8,Arg10]")
        self.assertEqual(
            entry["variable_modifications"],
            "Acetyl (Protein N-term),Oxidation (M),"
            "Label:2H(4) (K),Label:13C(6) (R),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
        )
        self.assertEqual(entry["binary_modifications"], [0, 0, 1, 1, 2, 2])

    def test_label_swaps_and_fractionated_design(self):
        var_mods = "Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)"
        self.write_openms([
            {"URI": "ftp://h/fwd_f1.raw", "Filename": "fwd_f1.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
            {"URI": "ftp://h/fwd_f2.raw", "Filename": "fwd_f2.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
            {"URI": "ftp://h/rev_f1.raw", "Filename": "rev_f1.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
        ])
        self.write_design([
            (1, 1, "fwd_f1.mzML", "1", "1"), (1, 1, "fwd_f1.mzML", "2", "2"),
            (1, 2, "fwd_f2.mzML", "1", "1"), (1, 2, "fwd_f2.mzML", "2", "2"),
            (2, 1, "rev_f1.mzML", "1", "3"), (2, 1, "rev_f1.mzML", "2", "4"),
        ])
        self.write_sdrf([
            ("ctrl_1", "fwd_f1.raw", "SILAC light"), ("treat_1", "fwd_f1.raw", "SILAC heavy"),
            ("ctrl_1", "fwd_f2.raw", "SILAC light"), ("treat_1", "fwd_f2.raw", "SILAC heavy"),
            ("treat_2", "rev_f1.raw", "SILAC light"), ("ctrl_2", "rev_f1.raw", "SILAC heavy"),
        ])
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        config = self.load_output()
        self.assertEqual(list(config.keys()), ["fwd_f1.raw", "fwd_f2.raw", "rev_f1.raw"])
        for entry in config.values():
            self.assertEqual(entry["ffm_labels"], "[][Lys8,Arg10]")
            self.assertEqual(entry["binary_modifications"], [0, 1, 1])

    def test_mixed_single_non_contiguous_and_mismatched_channels_fail(self):
        var_mods = "Label:2H(4) (K),Label:13C(6) (R),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)"

        # Mixed duplex + triplex
        self.write_openms([
            {"URI": "r1.raw", "Filename": "r1.raw", "FixedModifications": "", "VariableModifications": var_mods, "Label": "SILAC"},
            {"URI": "r2.raw", "Filename": "r2.raw", "FixedModifications": "", "VariableModifications": var_mods, "Label": "SILAC"},
        ])
        self.write_design([
            (1, 1, "r1.mzML", "1", "1"), (1, 1, "r1.mzML", "3", "2"),
            (2, 1, "r2.mzML", "1", "3"), (2, 1, "r2.mzML", "2", "4"), (2, 1, "r2.mzML", "3", "5"),
        ])
        self.write_sdrf([
            ("S1", "r1.raw", "SILAC light"), ("S2", "r1.raw", "SILAC heavy"),
            ("S3", "r2.raw", "SILAC light"), ("S4", "r2.raw", "SILAC medium"), ("S5", "r2.raw", "SILAC heavy"),
        ])
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.output.exists())

        # Medium/heavy duplex (non-contiguous 2, 3)
        self.write_duplex_fixture(
            variable=var_mods,
            sdrf_labels=("SILAC medium", "SILAC heavy"),
            design_labels=("2", "3"),
        )
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("numbered consecutively from 1", result.stderr)

        # Single-channel SILAC
        self.write_duplex_fixture(
            variable="Oxidation (M)",
            sdrf_labels=("SILAC light",),
            design_labels=("1",),
        )
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("at least two channels", result.stderr)

        # Duplicate channel in SDRF
        self.write_duplex_fixture(sdrf_labels=("SILAC light", "SILAC light"))
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate SILAC channel", result.stderr)

        # SDRF vs experimental design label mismatch
        self.write_duplex_fixture(
            sdrf_labels=("SILAC light", "SILAC heavy"),
            design_labels=("1", "3"),
        )
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("run1: SDRF channels do not match experimental design labels", result.stderr)

    def test_malformed_and_truncated_sdrf_rows_fail_gracefully(self):
        self.write_duplex_fixture()

        # Truncated SDRF row (no IndexError traceback)
        self.sdrf.write_text("source name\tcomment[data file]\tcomment[label]\nS1\trun1.raw\n")
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn("Traceback", result.stderr)
        self.assertIn("Malformed SDRF row 2", result.stderr)

        # Missing required SDRF column
        self.sdrf.write_text("source name\tcomment[data file]\nS1\trun1.raw\n")
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("has no comment[label] column", result.stderr)

        # Blank whitespace-only line inside otherwise valid SDRF is ignored
        self.sdrf.write_text(
            "source name\tcomment[data file]\tcomment[label]\n"
            "S1\trun1.raw\tSILAC light\n"
            "   \t  \n"
            "S2\trun1.raw\tSILAC heavy\n"
        )
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)


class ChemistryValidationTests(ResolverTestCase):
    def run_with_chemistry(self, chemistry_obj, variable="Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)", triplex=False):
        if triplex:
            self.write_duplex_fixture(
                variable=variable,
                sdrf_labels=("SILAC light", "SILAC medium", "SILAC heavy"),
                design_labels=("1", "2", "3"),
            )
        else:
            self.write_duplex_fixture(variable=variable)
        self.chemistry.write_text(json.dumps(chemistry_obj))
        return self.run_cli()

    def test_valid_custom_chemistries(self):
        cases = [
            ({"light": [], "heavy": ["Lys6", "Arg6"]}, "Label:13C(6) (K),Label:13C(6) (R)", "[][Lys6,Arg6]"),
            ({"light": [], "heavy": ["Lys8"]}, "Label:13C(6)15N(2) (K)", "[][Lys8]"),
            ({"light": [], "heavy": ["Arg10"]}, "Label:13C(6)15N(4) (R)", "[][Arg10]"),
        ]
        for chem, variable, expected_ffm in cases:
            with self.subTest(chem=chem):
                result = self.run_with_chemistry(chem, variable=variable)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(self.load_output()["run1.raw"]["ffm_labels"], expected_ffm)

    def test_invalid_chemistry_definitions_fail_cleanly(self):
        cases = [
            ("non-dict JSON", ["light", "heavy"], "Label:13C(6)15N(2) (K)", False, "JSON object"),
            ("null channel value", {"light": [], "heavy": None}, "Label:13C(6)15N(2) (K)", False, "must be a list"),
            ("string channel value", {"light": [], "heavy": "Lys8"}, "Label:13C(6)15N(2) (K)", False, "must be a list"),
            ("non-string label item", {"light": [], "heavy": [["Lys8"]]}, "Label:13C(6)15N(2) (K)", False, "Unsupported SILAC label"),
            ("missing active channel", {"light": []}, "Label:13C(6)15N(2) (K)", False, "not defined in the chemistry file"),
            ("unsupported label", {"light": [], "heavy": ["Pro6"]}, "Label:13C(6)15N(2) (K)", False, "Unsupported SILAC label"),
            ("labeled light channel", {"light": ["Lys4"], "heavy": ["Lys8"]}, "Label:2H(4) (K),Label:13C(6)15N(2) (K)", False, "'light' channel must be unlabeled"),
            ("empty heavy channel", {"light": [], "heavy": []}, "Oxidation (M)", False, "must declare at least one isotope label"),
            ("duplicate label in channel", {"light": [], "heavy": ["Lys8", "Lys8"]}, "Label:13C(6)15N(2) (K)", False, "Duplicate SILAC label"),
            ("multiple labels on same residue", {"light": [], "heavy": ["Lys6", "Lys8"]}, "Label:13C(6) (K),Label:13C(6)15N(2) (K)", False, "Multiple SILAC labels for residue K"),
            (
                "overlapping label across active channels",
                {"light": [], "medium": ["Lys4", "Arg6"], "heavy": ["Lys8", "Arg6"]},
                "Label:2H(4) (K),Label:13C(6) (R),Label:13C(6)15N(2) (K)",
                True,
                "Overlapping SILAC label 'Arg6'",
            ),
            (
                "identical medium and heavy channels",
                {"light": [], "medium": ["Lys8", "Arg10"], "heavy": ["Lys8", "Arg10"]},
                "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
                True,
                "Overlapping SILAC label",
            ),
        ]
        for name, chem, variable, triplex, expected_error in cases:
            with self.subTest(name=name):
                result = self.run_with_chemistry(chem, variable=variable, triplex=triplex)
                self.assertNotEqual(result.returncode, 0)
                self.assertNotIn("Traceback", result.stderr)
                self.assertIn(expected_error, result.stderr)
                self.assertFalse(self.output.exists())


class ModificationsAndFallbackTests(ResolverTestCase):
    def test_declared_labels_are_searched_in_binary_group_only(self):
        self.write_duplex_fixture(
            fixed="Carbamidomethyl (C),Gln->pyro-Glu (N-term Q)",
            variable="Acetyl (Protein N-term),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R),Oxidation (M)",
        )
        result = self.run_cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        entry = self.load_output()["run1.raw"]
        self.assertEqual(entry["fixed_modifications"], "Carbamidomethyl (C),Gln->pyro-Glu (N-term Q)")
        self.assertEqual(
            entry["variable_modifications"],
            "Acetyl (Protein N-term),Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
        )
        self.assertEqual(entry["binary_modifications"], [0, 0, 1, 1])
        self.assertEqual(entry["chemistry_source"], "sdrf_declared")

    def test_empty_fixed_modifications_and_silac_only_variable_mods(self):
        self.write_duplex_fixture(
            fixed="",
            variable="Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
        )
        result = self.run_cli(extra_args=("--fallback-variable-mods", "Oxidation (M)"))
        self.assertEqual(result.returncode, 0, result.stderr)
        entry = self.load_output()["run1.raw"]
        self.assertEqual(entry["fixed_modifications"], "")
        self.assertEqual(entry["variable_modifications"], "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)")
        self.assertEqual(entry["binary_modifications"], [1, 1])

    def test_undeclared_labels_require_opt_in_and_respect_fallback(self):
        # Empty VariableModifications without opt-in fails even with fallback
        self.write_duplex_fixture(fixed="", variable="")
        result = self.run_cli(extra_args=("--fallback-variable-mods", "Oxidation (M)"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("run1: The SDRF declares no SILAC isotope labels", result.stderr)
        self.assertFalse(self.output.exists())

        # Empty VariableModifications with opt-in applies fallback in group 0
        result = self.run_cli(extra_args=("--allow-undeclared-labels", "--fallback-variable-mods", "Oxidation (M)"))
        self.assertEqual(result.returncode, 0, result.stderr)
        entry = self.load_output()["run1.raw"]
        self.assertEqual(
            entry["variable_modifications"],
            "Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)",
        )
        self.assertEqual(entry["binary_modifications"], [0, 1, 1])
        self.assertEqual(entry["chemistry_source"], "chemistry_file_unchecked")

        # Isotope label in fallback is rejected
        result = self.run_cli(
            extra_args=("--allow-undeclared-labels", "--fallback-variable-mods", "Label:13C(6)15N(2) (K)")
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Isotope labels are not supported in the variable modification fallback", result.stderr)

        # Non-empty comma-only VariableModifications preserves quantms trim().isEmpty() semantics
        self.write_duplex_fixture(fixed="", variable=" , ")
        result = self.run_cli(extra_args=("--allow-undeclared-labels", "--fallback-variable-mods", "Oxidation (M)"))
        self.assertEqual(result.returncode, 0, result.stderr)
        entry = self.load_output()["run1.raw"]
        self.assertEqual(entry["variable_modifications"], "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)")
        self.assertEqual(entry["binary_modifications"], [1, 1])

    def test_conflicting_fixed_and_unsupported_isotope_labels_fail(self):
        # Conflicting variable labels
        for variable in ("Label:13C(6) (K),Label:13C(6) (R)", "Label:13C(6)15N(4) (R)"):
            with self.subTest(conflict=variable):
                self.write_duplex_fixture(variable=variable)
                result = self.run_cli()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("run1:", result.stderr)
                self.assertIn("--silac_chemistry", result.stderr)

        # Fixed SILAC label
        self.write_duplex_fixture(fixed="Carbamidomethyl (C),Label:13C(6)15N(4) (R)")
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("MT=variable", result.stderr)

        # Unsupported Label: modifications in fixed and variable
        for name, fixed, variable in (
            ("variable Pro6", "Carbamidomethyl (C)", "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R),Label:13C(5)15N(1) (P)"),
            ("fixed Pro6", "Carbamidomethyl (C),Label:13C(5)15N(1) (P)", "Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)"),
            ("compound label", "Carbamidomethyl (C)", "Oxidation (M),Label:13C(6)15N(2)+Acetyl (K)"),
        ):
            with self.subTest(unsupported=name):
                self.write_duplex_fixture(fixed=fixed, variable=variable)
                result = self.run_cli()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("not supported", result.stderr)
                self.assertIn("['Label:13C(6) (K)', 'Label:13C(6) (R)'", result.stderr)


class DeterminismAndErrorContextTests(ResolverTestCase):
    def test_output_is_byte_identical_sorted_by_filename_with_trailing_newline(self):
        var_mods = "Oxidation (M),Label:13C(6)15N(2) (K),Label:13C(6)15N(4) (R)"

        # Order 1: dir/a_run.raw then b_run.raw (notice filename sort != stem sort)
        self.write_openms([
            {"URI": "ftp://h/z.raw", "Filename": "dir/a_run.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
            {"URI": "ftp://h/a.raw", "Filename": "b_run.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
        ])
        self.write_design([
            (1, 1, "dir/a_run.mzML", "2", "2"), (1, 1, "dir/a_run.mzML", "1", "1"),
            (2, 1, "b_run.mzML", "1", "3"), (2, 1, "b_run.mzML", "2", "4"),
        ])
        self.write_sdrf([
            ("S1", "dir/a_run.raw", "SILAC heavy"), ("S2", "dir/a_run.raw", "SILAC light"),
            ("S3", "b_run.raw", "SILAC light"), ("S4", "b_run.raw", "SILAC heavy"),
        ])
        result1 = self.run_cli()
        self.assertEqual(result1.returncode, 0, result1.stderr)
        raw1 = self.output.read_text()

        # Order 2: reversed row order
        self.write_openms([
            {"URI": "ftp://h/a.raw", "Filename": "b_run.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
            {"URI": "ftp://h/z.raw", "Filename": "dir/a_run.raw", "FixedModifications": "Carbamidomethyl (C)", "VariableModifications": var_mods, "Label": "SILAC"},
        ])
        self.write_design([
            (2, 1, "b_run.mzML", "1", "3"), (2, 1, "b_run.mzML", "2", "4"),
            (1, 1, "dir/a_run.mzML", "1", "1"), (1, 1, "dir/a_run.mzML", "2", "2"),
        ])
        self.write_sdrf([
            ("S3", "b_run.raw", "SILAC light"), ("S4", "b_run.raw", "SILAC heavy"),
            ("S1", "dir/a_run.raw", "SILAC light"), ("S2", "dir/a_run.raw", "SILAC heavy"),
        ])
        result2 = self.run_cli()
        self.assertEqual(result2.returncode, 0, result2.stderr)
        raw2 = self.output.read_text()

        self.assertEqual(raw1, raw2)
        self.assertTrue(raw1.endswith("\n"))
        self.assertEqual(list(json.loads(raw1).keys()), ["b_run.raw", "dir/a_run.raw"])


if __name__ == "__main__":
    unittest.main()
