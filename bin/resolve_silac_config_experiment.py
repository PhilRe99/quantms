#!/usr/bin/env python3

import argparse
import csv
import json
import re
from pathlib import Path

LABEL_MODIFICATIONS = {
    "Lys4": "Label:2H(4) (K)",
    "Arg6": "Label:13C(6) (R)",
    "Lys6": "Label:13C(6) (K)",
    "Lys8": "Label:13C(6)15N(2) (K)",
    "Arg10": "Label:13C(6)15N(4) (R)",
}


SILAC_LABEL_MODIFICATIONS = set(LABEL_MODIFICATIONS.values())

#reject isotope labels other than the supported K/R SILAC labels
def reject_unsupported_labels(modifications, location):
    unknown = [m for m in modifications if "Label:" in m and m not in SILAC_LABEL_MODIFICATIONS]
    if unknown:
        raise ValueError(
            f"Label: {unknown} in {location} modifications not supported. "
            f"Only: {sorted(SILAC_LABEL_MODIFICATIONS)} supported!"
        )

#channel numbers written by sdrf-pipelines into the experimental design
#(OpenMSExperimentalDesign._get_label_from_labels): light/medium/heavy = 1/2/3 as soon as
#any SDRF row is 'SILAC medium', otherwise light/heavy = 1/2
SDRF_SILAC_3PLEX = {"silac light": "1", "silac medium": "2", "silac heavy": "3"}
SDRF_SILAC_2PLEX = {"silac light": "1", "silac heavy": "2"}

def split_modifications(value) -> list[str]:
    return [mod.strip() for mod in (value or "").split(",") if mod.strip()]



#normalizes acquisition filenames across the SDRF and parsed metadata.
def run_stem(filename):

    name = Path(filename.strip()).name
    name = re.sub(r"(?i)\.(tar\.gz|gz|tar|zip)$", "", name)

    return re.sub(r"(?i)\.(raw|mzml)$", "", name)

#indexes acquisitions by filename stem and rejects duplicate identifiers
def index_acquisitions(designs, source) -> dict:

    indexed = {}

    for filename, data in designs.items():

        run_id = run_stem(filename)

        if not run_id:
            raise ValueError(f"Missing acquisition identifier in {source}")

        if run_id in indexed:
            raise ValueError(f"Duplicate acquisition {run_id} in {source}")

        indexed[run_id] = data

    return indexed

#matches acquisitions across the OpenMS configuration, experimental design and SDRF.
#rejects missing or unexpected acquisitions
def match_acquisitions(openms_data, experimental_design, sdrf_channels) -> dict:

    openms_runs = index_acquisitions(openms_data, "OpenMS configuration")
    design_runs = index_acquisitions(experimental_design, "experimental design")
    sdrf_runs = index_acquisitions(sdrf_channels, "SDRF")

    expected = set(openms_runs)

    for source, runs in (
        ("experimental design", design_runs),
        ("SDRF", sdrf_runs)
    ):

        if set(runs) != expected:
            raise ValueError(
                f"Acquisition mismatch in {source}: "
                f"missing={sorted(expected - set(runs))}, "
                f"unexpected={sorted(set(runs) - expected)}"
            )

    return {
        run_id: (
            openms_runs[run_id],
            design_runs[run_id],
            sdrf_runs[run_id]
        )
        for run_id in sorted(expected)
    }

#reads openms.tsv and selects current run to create json
def read_openms_data(openms_data_file) -> dict:

    designs = {}

    with open(openms_data_file, newline="") as f:

        reader = csv.DictReader(f, delimiter="\t")

        for column in ("Filename", "Label"):
            if column not in (reader.fieldnames or []):
                raise ValueError(f"OpenMS configuration {openms_data_file} has no {column} column")

        for row in reader:

            filename = (row["Filename"] or "").strip()
            label = (row["Label"] or "").strip()

            if not filename:
                raise ValueError("Missing acquisition filename in OpenMS configuration")

            if label != "SILAC":
                raise ValueError(f"Unexpected label for {filename}: {label}")

            if filename in designs:
                raise ValueError(f"Duplicate acquisition in OpenMS configuration: {filename}")

            designs[filename] = row

    if not designs:
        raise ValueError("No SILAC acquisitions found in OpenMS configuration")

    return designs

#reads experimental_design.tsv rows grouped by acquisition
def read_experimental_design(experimental_design_file) -> dict:

    with open(experimental_design_file, newline="") as f:
        lines = list(f)

    separator = next(
        (i for i, line in enumerate(lines) if not line.strip()),
        None
    )

    if separator is None:
        raise ValueError("Missing experimental design table separator")

    reader = csv.DictReader(lines[:separator], delimiter="\t")

    for column in ("Spectra_Filepath", "Label"):
        if column not in (reader.fieldnames or []):
            raise ValueError(f"Experimental design {experimental_design_file} has no {column} column")

    designs = {}

    for row in reader:

        filename = (row["Spectra_Filepath"] or "").strip()
        label = (row["Label"] or "").strip()

        if not filename:
            raise ValueError("Missing spectra filename in experimental design")

        if label not in {"1", "2", "3"}:
            raise ValueError(f"Unsupported design label {label!r} for {filename}")

        row["Label"] = label
        run_rows = designs.setdefault(filename, [])

        if any(existing["Label"] == label for existing in run_rows):
            raise ValueError(f"Duplicate design label {label} for {filename}")

        run_rows.append(row)

    if not designs:
        raise ValueError("No acquisitions found in experimental design")

    return designs

#finds needed labels. e.g.: light, heavy = 1,3
def collect_labels(experimental_design_rows) -> list[str]:

    labels = set()

    for row in experimental_design_rows:
        labels.add(row["Label"])

    return sorted(labels, key=int)

#reads the channel names of the current run from the SDRF, e.g.: {"1": "light", "2": "medium"}
#the design numbers alone cannot tell a light/medium from a light/heavy duplex
def read_sdrf_label_channels(sdrf_file) -> dict:

    with open(sdrf_file, newline="") as f:
        rows = [
            (line_number, row)
            for line_number, row in enumerate(csv.reader(f, delimiter="\t"), start=1)
            if any(cell.strip() for cell in row)
        ]

    if not rows:
        raise ValueError(f"Empty SDRF file: {sdrf_file}")

    header = [column.strip().lower() for column in rows[0][1]]

    for column in ("comment[data file]", "comment[label]"):
        if column not in header:
            raise ValueError(f"SDRF {sdrf_file} has no {column} column")

    file_column = header.index("comment[data file]")
    label_column = header.index("comment[label]")
    required_columns = max(file_column, label_column) + 1

    records = []

    for line_number, row in rows[1:]:

        if len(row) < required_columns:
            raise ValueError(
                f"Malformed SDRF row {line_number} in {sdrf_file}: "
                f"expected at least {required_columns} columns, found {len(row)}"
            )

        match = re.search(
            r"(?:^|;)\s*NT=([^;]+)",
            row[label_column],
            flags=re.IGNORECASE
        )

        label = (match.group(1) if match else row[label_column]).strip().lower()
        filename = row[file_column].strip()

        if not filename:
            raise ValueError("Missing acquisition filename in SDRF")

        records.append((filename, label))

    if not records:
        raise ValueError("No acquisitions found in SDRF")

    silac_labels = {label for _, label in records}

    numbering = (
        SDRF_SILAC_3PLEX
        if "silac medium" in silac_labels
        else SDRF_SILAC_2PLEX
    )

    designs = {}

    for filename, label in records:

        if label not in numbering:
            raise ValueError(f"Unsupported SILAC label {label!r} for {filename}")

        channels = designs.setdefault(filename, {})
        channel_number = numbering[label]

        if channel_number in channels:
            raise ValueError(f"Duplicate SILAC channel {label} for {filename}")

        channels[channel_number] = label.removeprefix("silac ")

    expected_channels = next(iter(designs.values()))

    if len(expected_channels) < 2:
        raise ValueError("SILAC requires at least two channels")

    if sorted(expected_channels, key=int) != [str(i) for i in range(1, len(expected_channels) + 1)]:
        raise ValueError("SILAC channels must be numbered consecutively from 1")

    for filename, channels in designs.items():

        if channels != expected_channels:
            raise ValueError(
                f"Inconsistent SILAC channels for {filename}: "
                f"{channels}; expected {expected_channels}"
            )

    return designs

#determines modification from label. e.g: 1,3 = [], ["light", "heavy"]
#then gets channel_chemistry e.g.: medium = ["Lys4", "Arg6"]
#then gets comet readable modifications Lys8 = Label:13C(6)15N(2) (K)
#generates json
def map_labels_to_modifications(labels, label_channels, channel_chemistry) -> dict:
    if not isinstance(channel_chemistry, dict):
        raise ValueError("SILAC chemistry file must be a JSON object mapping channel names to label lists")

    label_modifications = {}
    seen_across_channels = {}

    for label in labels:

        channel_name = label_channels[label]
        if channel_name not in channel_chemistry:
            raise ValueError(f"SILAC channel {channel_name!r} is not defined in the chemistry file")

        modifications = channel_chemistry[channel_name]
        if not isinstance(modifications, list):
            raise ValueError(f"SILAC channel {channel_name!r} chemistry must be a list of isotope labels")

        if channel_name == "light":
            if modifications:
                raise ValueError(f"SILAC 'light' channel must be unlabeled (empty list), got {modifications!r}")
        elif not modifications:
            raise ValueError(f"SILAC channel {channel_name!r} must declare at least one isotope label")

        label_modifications[channel_name] = []
        channel_seen = set()
        channel_residues = {}

        for modification in modifications:

            if not isinstance(modification, str) or modification not in LABEL_MODIFICATIONS:
                raise ValueError(
                    f"Unsupported SILAC label {modification!r} "
                    f"in channel {channel_name!r}. "
                    f"Supported labels: {', '.join(LABEL_MODIFICATIONS)}"
                )

            if modification in channel_seen:
                raise ValueError(f"Duplicate SILAC label {modification!r} in channel {channel_name!r}")
            channel_seen.add(modification)

            openms_mod = LABEL_MODIFICATIONS[modification]
            residue = openms_mod.rsplit("(", 1)[1].rstrip(")")
            if residue in channel_residues:
                raise ValueError(
                    f"Multiple SILAC labels for residue {residue} in channel {channel_name!r}: "
                    f"{channel_residues[residue]!r} and {modification!r}"
                )
            channel_residues[residue] = modification

            if modification in seen_across_channels:
                raise ValueError(
                    f"Overlapping SILAC label {modification!r} across active channels "
                    f"{seen_across_channels[modification]!r} and {channel_name!r}"
                )
            seen_across_channels[modification] = channel_name

            label_modifications[channel_name].append(openms_mod)

    return label_modifications

#SILAC isotope labels the SDRF declares as variable modifications for this run
def declared_silac_labels(openms_design) -> set:
    return {mod for mod in split_modifications(openms_design.get("VariableModifications"))
            if mod in SILAC_LABEL_MODIFICATIONS}

#builds Comet variable and binary modifications
#generic variable mods use group 0
#each labelled SILAC channel gets its own non-zero binary group
#SILAC labels the SDRF lists as variable modifications are searched in their binary group only:
#an additional group 0 copy would also allow partially labelled peptides
#without SDRF-declared labels the chemistry file cannot be checked; that is an error unless allowed explicitly
def build_comet_binary_modifications(openms_design, label_modifications, allow_undeclared=False, fallback_variable_mods="") -> tuple[list[str], list[int]]:

    sdrf_modifications = split_modifications(openms_design.get("VariableModifications"))
    reject_unsupported_labels(sdrf_modifications, "variable")

    variable_modifications_silac = []

    for key in label_modifications.keys():
        variable_modifications_silac.extend(label_modifications[key])

    declared_labels = {mod for mod in sdrf_modifications if mod in SILAC_LABEL_MODIFICATIONS}

    if variable_modifications_silac and not declared_labels and not allow_undeclared:
        raise ValueError(
            f"The SDRF declares no SILAC isotope labels for this run, so the chemistry file "
            f"({sorted(set(variable_modifications_silac))}) cannot be checked. Declare the labels as "
            "modification parameters (MT=variable), or set --silac_allow_undeclared_labels true "
            "if the chemistry is known from another source."
        )
    if declared_labels and declared_labels != set(variable_modifications_silac):
        raise ValueError(
            f"The SDRF declares the SILAC labels {sorted(declared_labels)}, but the chemistry file "
            f"resolves {sorted(set(variable_modifications_silac))} for this run. "
            "Correct the SDRF modification parameters or --silac_chemistry."
        )

    variable_modifications = [mod for mod in sdrf_modifications if mod not in SILAC_LABEL_MODIFICATIONS]

    #uses quantms fallback only after validating declared isotope labels
    if not (openms_design.get("VariableModifications") or "").strip():
        variable_modifications = split_modifications(fallback_variable_mods)
        if any("Label:" in mod for mod in variable_modifications):
            raise ValueError("Isotope labels are not supported in the variable modification fallback")

    binary_group = 0

    binary_modifications = [0] * len(variable_modifications)

    for entry in label_modifications.values():
        if entry == []:
            continue
        binary_group += 1
        for value in entry:
            binary_modifications.append(binary_group)

    variable_modifications = variable_modifications + variable_modifications_silac

    return variable_modifications, binary_modifications

#builds Comet fixed modifications as a list, one entry per modification
def build_fixed_modifications(openms_design) -> list:

    fixed_modifications = split_modifications(openms_design.get("FixedModifications"))
    reject_unsupported_labels(fixed_modifications, "fixed")

    fixed_labels = [mod for mod in fixed_modifications if mod in SILAC_LABEL_MODIFICATIONS]
    if fixed_labels:
        raise ValueError(
            f"The SDRF annotates the SILAC labels {fixed_labels} as fixed modifications, "
            "which would label every channel. Annotate them as variable (MT=variable)."
        )

    return fixed_modifications

#builds labels for FeatureFinderMultiplex in needed format
def build_ffm_labels(labels, label_channels, channel_chemistry) -> str:

    channel_names = [label_channels[label] for label in labels]
    channel_chemistries = [channel_chemistry[name] for name in channel_names]

    ffm_labels = ""

    for chem in channel_chemistries:
        ffm_labels += "[" + ",".join(chem) + "]"

    return ffm_labels

def main(argv=None):

    parser = argparse.ArgumentParser(
        description="Resolve experiment-wide SILAC chemistry"
    )

    parser.add_argument("openms_data")
    parser.add_argument("experimental_design")
    parser.add_argument("sdrf")
    parser.add_argument("silac_config")
    parser.add_argument("chemistry_file")
    parser.add_argument("--fallback-variable-mods", default="")
    parser.add_argument("--allow-undeclared-labels", action="store_true")

    args = parser.parse_args(argv)

    try:
        with open(args.chemistry_file) as f:
            channel_chemistry = json.load(f)

        if not isinstance(channel_chemistry, dict):
            raise ValueError("SILAC chemistry file must be a JSON object mapping channel names to label lists")

        openms_data = read_openms_data(args.openms_data)
        experimental_design = read_experimental_design(args.experimental_design)
        sdrf_channels = read_sdrf_label_channels(args.sdrf)

        acquisitions = match_acquisitions(
            openms_data,
            experimental_design,
            sdrf_channels
        )

        config = {}

        for run_id, (openms_design, design_rows, label_channels) in acquisitions.items():

            try:
                labels = collect_labels(design_rows)

                if set(label_channels) != set(labels):
                    raise ValueError(
                        "SDRF channels do not match experimental design labels"
                    )

                label_modifications = map_labels_to_modifications(
                    labels, label_channels, channel_chemistry
                )

                fixed_modifications = build_fixed_modifications(openms_design)

                variable_modifications, binary_modifications = build_comet_binary_modifications(
                    openms_design,
                    label_modifications,
                    allow_undeclared=args.allow_undeclared_labels,
                    fallback_variable_mods=args.fallback_variable_mods
                )

                ffm_labels = build_ffm_labels(
                    labels, label_channels, channel_chemistry
                )

                filename = (openms_design["Filename"] or "").strip()
                if not filename or filename in config:
                    raise ValueError(f"Invalid or duplicate SDRF filename: {filename!r}")
            except ValueError as exc:
                raise ValueError(f"{run_id}: {exc}") from exc

            config[filename] = {
                "fixed_modifications": ",".join(fixed_modifications),
                "variable_modifications": ",".join(variable_modifications),
                "binary_modifications": binary_modifications,
                "ffm_labels": ffm_labels,
                "chemistry_source": (
                    "sdrf_declared"
                    if declared_silac_labels(openms_design)
                    else "chemistry_file_unchecked"
                )
            }

        config = dict(sorted(config.items()))

        with open(args.silac_config, "w") as f:
            json.dump(config, f, indent=4)
            f.write("\n")

    except (ValueError, KeyError, OSError) as exc:
        parser.error(str(exc))

if __name__ == "__main__":
    main()
