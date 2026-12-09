#!/usr/bin/env python3
"""
CLI script to import an Oxford Nanopore EPI2ME wf-human-variation pipeline output folder into coreBM-Variant_explorer.

Usage:
    python scripts/import_epi2me.py /playground/wf-humanvariation-test/21010298 [case_code] [patient_name] [indication]
"""

import os
import sys

# Ensure repository root is on sys.path
repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if repo_root not in sys.path:
    sys.path.insert(0, repo_root)

from variant_explorer.epi2me_importer import import_epi2me_directory


def main():
    if len(sys.argv) < 2:
        print("Usage: python scripts/import_epi2me.py <path_to_wf_output_dir> [case_code] [patient_name] [indication]")
        sys.exit(1)

    sample_dir = sys.argv[1]
    default_code = os.path.basename(os.path.normpath(sample_dir))
    case_code = sys.argv[2] if len(sys.argv) > 2 else default_code
    patient_name = sys.argv[3] if len(sys.argv) > 3 else f"Patient {case_code}"
    indication = sys.argv[4] if len(sys.argv) > 4 else "Comprehensive Long-Read Whole Genome Sequencing (EPI2ME)"

    print(f"=== Importing EPI2ME Analysis from {sample_dir} ===")
    print(f"Case Code: {case_code}")
    print(f"Patient Name: {patient_name}")
    print(f"Indication: {indication}")

    case_id = import_epi2me_directory(
        sample_dir=sample_dir,
        case_code=case_code,
        patient_name=patient_name,
        indication=indication
    )

    print(f"\n[DONE] Case imported successfully with database ID: {case_id}")


if __name__ == "__main__":
    main()
