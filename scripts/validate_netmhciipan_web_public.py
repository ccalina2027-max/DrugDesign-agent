from __future__ import annotations

import argparse
import copy
import json
import sys
from datetime import UTC, datetime
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from drug_agent_vhh.models import Candidate, TaskContext
from drug_agent_vhh.tools.configured_model import ConfiguredModelTool


PUBLIC_CANDIDATE_ID = "Q5QFB9_DTU_PUBLIC_SAMPLE"
PUBLIC_SEQUENCE = (
    "MRYGFVRKKHRGLFLTTVAALPIWNPISEFVKWYKSHKLSQHCIRICGHLCQKHLDMFLSVIG"
    "QRWPIDVFSSVFDHQVSAIGSDIIWWFLKLFLVSFFFFF"
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Validate the DTU web adapter with DTU's public example."
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Submit one public allele instead of the full global panel.",
    )
    args = parser.parse_args()
    config_path = PROJECT_ROOT / "config" / "default.json"
    with config_path.open("r", encoding="utf-8") as handle:
        config = json.load(handle)
    spec = copy.deepcopy(config["models"]["netmhciipan43"])
    parameters = spec["parameters"]
    parameters["allow_external_sequence_upload"] = True
    parameters["external_upload_candidate_allowlist"] = [
        PUBLIC_CANDIDATE_ID
    ]
    if args.quick:
        parameters["alleles"] = ["DRB1_0301"]
        parameters["allele_panel_name"] = "quick_public_validation_DRB1_0301"
    run_id = (
        "netmhc-web-public-validation-"
        + datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    )
    context = TaskContext(
        target="DTU_public_validation_only",
        ligand="not_applicable",
        intended_mechanism="web_adapter_validation",
        molecular_format="public_protein_sequence",
        config=config,
        run_id=run_id,
    )
    result = ConfiguredModelTool("netmhciipan43", spec).evaluate(
        Candidate(
            candidate_id=PUBLIC_CANDIDATE_ID,
            sequence=PUBLIC_SEQUENCE,
            description=(
                "Public example printed on the DTU NetMHCIIpan-4.3 "
                "output-format page."
            ),
        ),
        context,
    )
    result_path = (
        Path(config["workflow"]["model_artifact_root"])
        / run_id
        / "validation_tool_result.json"
    )
    result_path.parent.mkdir(parents=True, exist_ok=True)
    result_path.write_text(
        json.dumps(result.to_dict(), ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(result.to_dict(), ensure_ascii=False, indent=2))
    if result.status.value not in {"PASS", "WARNING"}:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
