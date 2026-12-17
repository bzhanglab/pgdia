#!/usr/bin/env python3
"""Generate a small deterministic indexed DIA-MS mzML file for the PG-DIA example.

The output is synthetic and is intended only for workflow smoke testing. It is
not intended for benchmarking identification sensitivity or quantitative
accuracy.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import math
import random
import re
import struct
import zlib
from pathlib import Path
from typing import NamedTuple
from xml.etree import ElementTree as ET


NS = "http://psi.hupo.org/ms/mzml"
XSI = "http://www.w3.org/2001/XMLSchema-instance"
ET.register_namespace("", NS)
ET.register_namespace("xsi", XSI)

PROTON = 1.007276466621
WATER = 18.010564684
CARBAMIDOMETHYL = 57.021463735
AMINO_ACID_MASS = {
    "A": 71.037113805,
    "R": 156.101111050,
    "N": 114.042927470,
    "D": 115.026943065,
    "C": 103.009184505,
    "E": 129.042593135,
    "Q": 128.058577540,
    "G": 57.021463735,
    "H": 137.058911875,
    "I": 113.084063975,
    "L": 113.084063975,
    "K": 128.094963015,
    "M": 131.040484645,
    "F": 147.068413945,
    "P": 97.052763875,
    "S": 87.032028435,
    "T": 101.047678505,
    "W": 186.079312980,
    "Y": 163.063328575,
    "V": 99.068413945,
}

DIA_WINDOWS = tuple((float(low), float(low + 100)) for low in range(305, 805, 100))
CYCLE_MIN = 0.05
PEAK_SIGMA_MIN = 0.16


class Target(NamedTuple):
    sequence: str
    charge: int
    apex: float
    height: float
    category: str
    protein_id: str


def qname(tag: str) -> str:
    return f"{{{NS}}}{tag}"


def add_cv(parent: ET.Element, accession: str, name: str, value: object | None = None,
           cv_ref: str = "MS", unit: tuple[str, str, str] | None = None) -> ET.Element:
    attributes = {"cvRef": cv_ref, "accession": accession, "name": name}
    if value is not None:
        attributes["value"] = str(value)
    if unit is not None:
        unit_cv_ref, unit_accession, unit_name = unit
        attributes.update(
            unitCvRef=unit_cv_ref,
            unitAccession=unit_accession,
            unitName=unit_name,
        )
    return ET.SubElement(parent, qname("cvParam"), attributes)


def peptide_mass(sequence: str) -> float:
    return WATER + sum(
        AMINO_ACID_MASS[aa] + (CARBAMIDOMETHYL if aa == "C" else 0.0)
        for aa in sequence
    )


def precursor_mz(sequence: str, charge: int) -> float:
    return (peptide_mass(sequence) + charge * PROTON) / charge


def isotope_mzs(mz: float, charge: int) -> tuple[float, float, float]:
    return mz, mz + 1.003355 / charge, mz + 2.006710 / charge


def build_targets() -> tuple[list[Target], dict[str, str]]:
    # The variant annotator looks up SIM_TX001 in the second FASTA header field.
    proteins = {"SIM_P001|SIM_TX001|SIM_GENE001": "MVLGHENR"}
    variant_id = "var_SIM_VAR_001_chrSim.503.G.A_SIM_TX001_SIM_GENE001_M1/176I_Source=simulated"
    # Actual tryptic products of the M1I variant and the two assembled splice
    # junctions (chrSim:694-819 and 637-819). Never add these to the reference.
    targets = [
        Target("IVLGHENR", 2, 4.50, 8_000_000, "variant", variant_id),
        Target("IVLGHENR", 3, 4.50, 2_400_000, "variant", variant_id),
        Target("LGEYEIYNSNNQK", 2, 8.25, 7_500_000, "isoform", "STRG.1.1.p1"),
        Target("LGEYEIYNSNNQK", 3, 8.25, 3_200_000, "isoform", "STRG.1.1.p1"),
        Target("FQGQVLDSLQIYNSNNQK", 3, 12.75, 8_500_000, "isoform", "STRG.1.2.p1"),
    ]
    reference = Target(
        "LGEYGFQNALIVR", 2, 11.25, 8_000_000, "reference", "ENSPSIM007_ENSTSIM007_ENSGSIM007"
    )
    targets.append(reference)
    # Supply a reproducible background of fully tryptic precursors for mass
    # and retention-time calibration. Keep ten reference proteins in total.
    rng = random.Random(31415)
    used_mz = [
        mass for t in targets for mass in isotope_mzs(precursor_mz(t.sequence, t.charge), t.charge)
    ]
    for index in range(2, 11):
        rid = f"ENSPSIM{index:03d}_ENSTSIM{index:03d}_ENSGSIM{index:03d}"
        header = f"sp|{rid}|SIM_GENE{index:03d}"
        peptides = []
        for _ in range(32):
            for _attempt in range(1000):
                sequence = "".join(rng.choices("ADEFGHILNPQSTVWY", k=rng.randint(8, 12)))
                sequence += rng.choice("KR")
                if not peptides:
                    sequence = "M" + sequence
                if sequence.startswith("P"):
                    continue
                mz = precursor_mz(sequence, 2)
                if not any(lo + 2 < mz < hi - 2 for lo, hi in DIA_WINDOWS):
                    continue
                # Keep adjacent isotope envelopes distinct in the MS1 survey.
                envelope = isotope_mzs(mz, 2)
                if all(abs(ion - other) > 0.015 for ion in envelope for other in used_mz):
                    break
            else:
                raise RuntimeError("Could not place an isolated reference precursor")
            used_mz.extend(envelope)
            peptides.append(sequence)
            hydrophobic = sum(aa in "FILVWY" for aa in sequence)
            rt = min(15.2, max(2.8, 3.8 + 1.30 * hydrophobic + rng.uniform(-1.0, 1.0)))
            targets.append(Target(sequence, 2, rt, rng.randint(250_000, 1_400_000), "reference", rid))
        if rid == reference.protein_id:
            peptides.append(reference.sequence)
        proteins[header] = "".join(peptides)
    return targets, proteins


def fragment_ions(sequence: str, charge: int) -> list[tuple[float, float]]:
    residue_masses = [
        AMINO_ACID_MASS[aa] + (CARBAMIDOMETHYL if aa == "C" else 0.0)
        for aa in sequence
    ]
    ions = []
    for cut in range(1, len(sequence)):
        b_mass = sum(residue_masses[:cut])
        y_mass = sum(residue_masses[cut:]) + WATER
        # Favor the y series of K/R-terminated peptides, with additional
        # doubly charged fragments for triply charged precursors.
        weight = 1.0 / (1.0 + 0.08 * (cut - len(sequence) * 0.45) ** 2)
        ions.append((b_mass + PROTON, 0.22 * weight))
        ions.append((y_mass + PROTON, 0.85 * weight))
        if charge == 3:
            ions.append((y_mass / 2 + PROTON, 0.32 * weight))
            ions.append((b_mass / 2 + PROTON, 0.10 * weight))
    return [(mz, intensity) for mz, intensity in ions if 300 <= mz <= 1500]


def encode(values: list[float]) -> str:
    packed = struct.pack(f"<{len(values)}d", *values)
    return base64.b64encode(zlib.compress(packed)).decode("ascii")


def add_binary_array(parent: ET.Element, values: list[float], array_type: str) -> None:
    encoded = encode(values)
    binary_array = ET.SubElement(
        parent,
        qname("binaryDataArray"),
        {"encodedLength": str(len(encoded))},
    )
    add_cv(binary_array, "MS:1000523", "64-bit float")
    add_cv(binary_array, "MS:1000574", "zlib compression")
    if array_type == "mz":
        add_cv(
            binary_array,
            "MS:1000514",
            "m/z array",
            unit=("MS", "MS:1000040", "m/z"),
        )
    else:
        add_cv(
            binary_array,
            "MS:1000515",
            "intensity array",
            unit=("MS", "MS:1000131", "number of detector counts"),
        )
    ET.SubElement(binary_array, qname("binary")).text = encoded


def add_spectrum(
    spectrum_list: ET.Element,
    index: int,
    scan_number: int,
    rt: float,
    ms_level: int,
    mz_values: list[float],
    intensities: list[float],
    preceding_ms1_id: str | None = None,
    isolation_window: tuple[float, float] | None = None,
) -> None:
    spectrum_id = f"controllerType=0 controllerNumber=1 scan={scan_number}"
    spectrum = ET.SubElement(
        spectrum_list,
        qname("spectrum"),
        {
            "index": str(index),
            "id": spectrum_id,
            "defaultArrayLength": str(len(mz_values)),
        },
    )
    add_cv(spectrum, "MS:1000511", "ms level", ms_level)
    add_cv(spectrum, "MS:1000127", "centroid spectrum")
    add_cv(spectrum, "MS:1000130", "positive scan")
    add_cv(spectrum, "MS:1000285", "total ion current", f"{sum(intensities):.4f}")
    if intensities:
        apex_index = max(range(len(intensities)), key=intensities.__getitem__)
        add_cv(spectrum, "MS:1000504", "base peak m/z", f"{mz_values[apex_index]:.6f}")
        add_cv(spectrum, "MS:1000505", "base peak intensity", f"{intensities[apex_index]:.4f}")
        add_cv(spectrum, "MS:1000528", "lowest observed m/z", f"{min(mz_values):.6f}")
        add_cv(spectrum, "MS:1000527", "highest observed m/z", f"{max(mz_values):.6f}")

    scan_list = ET.SubElement(spectrum, qname("scanList"), {"count": "1"})
    add_cv(scan_list, "MS:1000795", "no combination")
    scan = ET.SubElement(scan_list, qname("scan"), {"instrumentConfigurationRef": "IC1"})
    add_cv(
        scan,
        "MS:1000016",
        "scan start time",
        f"{rt:.4f}",
        unit=("UO", "UO:0000031", "minute"),
    )
    scan_window_list = ET.SubElement(scan, qname("scanWindowList"), {"count": "1"})
    scan_window = ET.SubElement(scan_window_list, qname("scanWindow"))
    lower_limit, upper_limit = (300.0, 1200.0) if ms_level == 1 else (300.0, 1500.0)
    add_cv(scan_window, "MS:1000501", "scan window lower limit", lower_limit,
           unit=("MS", "MS:1000040", "m/z"))
    add_cv(scan_window, "MS:1000500", "scan window upper limit", upper_limit,
           unit=("MS", "MS:1000040", "m/z"))

    if ms_level == 2 and isolation_window is not None and preceding_ms1_id is not None:
        lower, upper = isolation_window
        center = (lower + upper) / 2.0
        precursor_list = ET.SubElement(spectrum, qname("precursorList"), {"count": "1"})
        precursor = ET.SubElement(
            precursor_list,
            qname("precursor"),
            {"spectrumRef": preceding_ms1_id},
        )
        isolation = ET.SubElement(precursor, qname("isolationWindow"))
        add_cv(isolation, "MS:1000827", "isolation window target m/z", center,
               unit=("MS", "MS:1000040", "m/z"))
        add_cv(isolation, "MS:1000828", "isolation window lower offset", center - lower,
               unit=("MS", "MS:1000040", "m/z"))
        add_cv(isolation, "MS:1000829", "isolation window upper offset", upper - center,
               unit=("MS", "MS:1000040", "m/z"))
        selected = ET.SubElement(precursor, qname("selectedIonList"), {"count": "1"})
        ion = ET.SubElement(selected, qname("selectedIon"))
        add_cv(ion, "MS:1000744", "selected ion m/z", center, unit=("MS", "MS:1000040", "m/z"))
        activation = ET.SubElement(precursor, qname("activation"))
        add_cv(activation, "MS:1000422", "beam-type collision-induced dissociation")
        add_cv(activation, "MS:1000045", "collision energy", 30,
               unit=("UO", "UO:0000266", "electronvolt"))

    array_list = ET.SubElement(spectrum, qname("binaryDataArrayList"), {"count": "2"})
    add_binary_array(array_list, mz_values, "mz")
    add_binary_array(array_list, intensities, "intensity")


def make_ms1(rt: float, targets: list[Target], rng: random.Random) -> tuple[list[float], list[float]]:
    peaks: list[tuple[float, float]] = []
    for target in targets:
        charge = target.charge
        mz = precursor_mz(target.sequence, charge)
        intensity = target.height * math.exp(-0.5 * ((rt - target.apex) / PEAK_SIGMA_MIN) ** 2)
        if intensity > 50.0:
            isotope = peptide_mass(target.sequence) * 0.00055
            mz *= 1 + rng.uniform(-0.5e-6, 0.5e-6)
            abundances = (intensity, intensity * isotope, intensity * isotope ** 2 / 2)
            peaks.extend(zip(isotope_mzs(mz, charge), abundances))
    for _ in range(20):
        peaks.append((rng.uniform(300.0, 1200.0), rng.uniform(40.0, 350.0)))
    peaks.sort()
    return [peak[0] for peak in peaks], [peak[1] for peak in peaks]


def make_ms2(rt: float, targets: list[Target], rng: random.Random) -> tuple[list[float], list[float]]:
    peaks: list[tuple[float, float]] = []
    for target in targets:
        profile = math.exp(-0.5 * ((rt - target.apex) / PEAK_SIGMA_MIN) ** 2)
        for fragment_mz, relative in fragment_ions(target.sequence, target.charge):
            intensity = target.height * profile * relative * rng.uniform(0.98, 1.02)
            if intensity > 25.0:
                peaks.append((fragment_mz * (1 + rng.uniform(-1e-6, 1e-6)), intensity))
    for _ in range(24):
        peaks.append((rng.uniform(300.0, 1500.0), rng.uniform(25.0, 220.0)))
    peaks.sort()
    return [peak[0] for peak in peaks], [peak[1] for peak in peaks]


def write_indexed_mzml(output_path: Path, root: ET.Element) -> None:
    # Offsets count bytes from the start of the file, including the wrapper.
    data = bytearray(b'<?xml version="1.0" encoding="UTF-8"?>\n')
    data.extend(f'<indexedmzML xmlns="{NS}">\n'.encode())
    data.extend(ET.tostring(root, encoding="utf-8"))
    data.extend(b"\n")
    index_start = len(data)
    offsets = [
        (match.start(), match.group(1))
        for match in re.finditer(rb'<spectrum [^>]*\bid="([^"]+)"', data)
    ]
    if len(offsets) != len(root.findall(".//" + qname("spectrum"))):
        raise ValueError("Incomplete mzML spectrum index")
    data.extend(b'<indexList count="1">\n  <index name="spectrum">\n')
    for offset, spectrum_id in offsets:
        data.extend(b'    <offset idRef="%s">%d</offset>\n' % (spectrum_id, offset))
    data.extend(b"  </index>\n</indexList>\n")
    data.extend(f"<indexListOffset>{index_start}</indexListOffset>\n<fileChecksum>".encode())
    # The indexed mzML checksum includes the opening fileChecksum tag.
    data.extend(hashlib.sha1(data).hexdigest().encode())
    data.extend(b"</fileChecksum>\n</indexedmzML>\n")
    output_path.write_bytes(data)


def build_mzml(output_path: Path, targets: list[Target]) -> None:
    root = ET.Element(
        qname("mzML"),
        {
            "id": "PGDIA_SIMULATED_DIA",
            "version": "1.1.0",
            f"{{{XSI}}}schemaLocation": (
                "http://psi.hupo.org/ms/mzml "
                "http://psidev.info/files/ms/mzML/xsd/mzML1.1.0.xsd"
            ),
        },
    )
    cv_list = ET.SubElement(root, qname("cvList"), {"count": "2"})
    ET.SubElement(cv_list, qname("cv"), {
        "id": "MS", "fullName": "Proteomics Standards Initiative Mass Spectrometry Ontology",
        "version": "4.1.0", "URI": "https://github.com/HUPO-PSI/psi-ms-CV/raw/master/psi-ms.obo",
    })
    ET.SubElement(cv_list, qname("cv"), {
        "id": "UO", "fullName": "Unit Ontology", "version": "2023-05-25",
        "URI": "http://purl.obolibrary.org/obo/uo.obo",
    })

    file_description = ET.SubElement(root, qname("fileDescription"))
    file_content = ET.SubElement(file_description, qname("fileContent"))
    add_cv(file_content, "MS:1000579", "MS1 spectrum")
    add_cv(file_content, "MS:1000580", "MSn spectrum")
    add_cv(file_content, "MS:1000127", "centroid spectrum")
    add_cv(file_content, "MS:1003215", "data-independent acquisition")

    software_list = ET.SubElement(root, qname("softwareList"), {"count": "1"})
    software = ET.SubElement(software_list, qname("software"), {"id": "PGDIA_SIM", "version": "1.0"})
    add_cv(software, "MS:1000799", "custom unreleased software tool")

    instrument_list = ET.SubElement(root, qname("instrumentConfigurationList"), {"count": "1"})
    instrument = ET.SubElement(instrument_list, qname("instrumentConfiguration"), {"id": "IC1"})
    component_list = ET.SubElement(instrument, qname("componentList"), {"count": "3"})
    source = ET.SubElement(component_list, qname("source"), {"order": "1"})
    add_cv(source, "MS:1000073", "electrospray ionization")
    analyzer = ET.SubElement(component_list, qname("analyzer"), {"order": "2"})
    add_cv(analyzer, "MS:1000484", "orbitrap")
    detector = ET.SubElement(component_list, qname("detector"), {"order": "3"})
    add_cv(detector, "MS:1000624", "inductive detector")

    data_processing_list = ET.SubElement(root, qname("dataProcessingList"), {"count": "1"})
    data_processing = ET.SubElement(data_processing_list, qname("dataProcessing"), {"id": "DP1"})
    method = ET.SubElement(data_processing, qname("processingMethod"), {
        "order": "0", "softwareRef": "PGDIA_SIM",
    })
    add_cv(method, "MS:1000544", "Conversion to mzML")

    run = ET.SubElement(root, qname("run"), {
        "id": "simulated_dia_run", "defaultInstrumentConfigurationRef": "IC1",
    })
    cycle_times = [2.0 + CYCLE_MIN * index for index in range(281)]
    spectrum_count = len(cycle_times) * (1 + len(DIA_WINDOWS))
    spectrum_list = ET.SubElement(run, qname("spectrumList"), {
        "count": str(spectrum_count), "defaultDataProcessingRef": "DP1",
    })

    rng = random.Random(314159)
    spectrum_index = 0
    scan_number = 1
    for rt in cycle_times:
        active = [t for t in targets if abs(rt - t.apex) < 6 * PEAK_SIGMA_MIN]
        mz_values, intensities = make_ms1(rt, active, rng)
        ms1_id = f"controllerType=0 controllerNumber=1 scan={scan_number}"
        add_spectrum(
            spectrum_list, spectrum_index, scan_number, rt, 1, mz_values, intensities,
        )
        spectrum_index += 1
        scan_number += 1
        for offset, window in enumerate(DIA_WINDOWS, 1):
            ms2_rt = rt + offset * CYCLE_MIN / (len(DIA_WINDOWS) + 1)
            selected = [t for t in active if window[0] <= precursor_mz(t.sequence, t.charge) < window[1]]
            mz_values, intensities = make_ms2(ms2_rt, selected, rng)
            add_spectrum(
                spectrum_list,
                spectrum_index,
                scan_number,
                ms2_rt,
                2,
                mz_values,
                intensities,
                preceding_ms1_id=ms1_id,
                isolation_window=window,
            )
            spectrum_index += 1
            scan_number += 1

    ET.indent(root, space="  ")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    write_indexed_mzml(output_path, root)


def write_ground_truth(output_dir: Path, targets: list[Target], proteins: dict[str, str]) -> None:
    with (output_dir / "simulated_dia_ground_truth.tsv").open("w", encoding="utf-8") as handle:
        handle.write("peptide\tcharge\tprecursor_mz\trt_apex_min\tpeak_height\tcategory\tprotein_id\n")
        for sequence, charge, apex, height, category, protein_id in targets:
            handle.write(
                f"{sequence}\t{charge}\t{precursor_mz(sequence, charge):.6f}\t"
                f"{apex:.4f}\t{height:.0f}\t{category}\t{protein_id}\n"
            )

    with (output_dir / "simulated_proteins.fasta").open("w", encoding="utf-8") as handle:
        for header, sequence in proteins.items():
            handle.write(f">{header} synthetic reference protein\n")
            for offset in range(0, len(sequence), 60):
                handle.write(sequence[offset:offset + 60] + "\n")


def parse_args() -> argparse.Namespace:
    default_output = Path(__file__).resolve().parent / "data" / "simulated_dia.mzML"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=default_output,
        help=f"Output mzML path (default: {default_output})",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output_path = args.output.resolve()
    targets, proteins = build_targets()
    for target in targets:
        mz = precursor_mz(target.sequence, target.charge)
        if sum(lo <= mz < hi for lo, hi in DIA_WINDOWS) != 1:
            raise ValueError(f"Precursor outside DIA windows: {target}")
        # Treat isobaric I/L substitutions as indistinguishable.
        matches = [
            header.split("|")[1] for header, sequence in proteins.items()
            if target.sequence.replace("I", "L") in sequence.replace("I", "L")
        ]
        expected = [target.protein_id] if target.category == "reference" else []
        if matches != expected:
            raise ValueError(f"Unexpected reference matches for {target.sequence}: {matches}")
    build_mzml(output_path, targets)
    write_ground_truth(output_path.parent, targets, proteins)
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
