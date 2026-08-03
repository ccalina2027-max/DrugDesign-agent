from __future__ import annotations

import html
import json
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import load_request, write_response


DEFAULT_SUBMIT_URL = "https://services.healthtech.dtu.dk/cgi-bin/webface2.fcgi"
DEFAULT_RESULT_URL = (
    "https://services.healthtech.dtu.dk/cgi-bin/"
    "webface2.cgi?jobid={job_id}&wait=20"
)
DEFAULT_WEB_CONFIG = (
    "/var/www/services/services/NetMHCIIpan-4.3/webface.cf"
)


def _chunk_alleles(
    alleles: list[str], maximum: int = 15
) -> list[list[str]]:
    if maximum < 1:
        raise ValueError("maximum must be at least one.")
    return [
        alleles[offset : offset + maximum]
        for offset in range(0, len(alleles), maximum)
    ]


def _encode_multipart(
    fields: dict[str, str],
    files: dict[str, tuple[str, bytes, str]] | None = None,
) -> tuple[bytes, str]:
    boundary = f"drug-agent-vhh-{uuid.uuid4().hex}"
    parts: list[bytes] = []
    for name, value in fields.items():
        parts.extend(
            [
                f"--{boundary}\r\n".encode(),
                (
                    'Content-Disposition: form-data; '
                    f'name="{name}"\r\n\r\n'
                ).encode(),
                str(value).encode("utf-8"),
                b"\r\n",
            ]
        )
    for name, (filename, content, content_type) in (files or {}).items():
        parts.extend(
            [
                f"--{boundary}\r\n".encode(),
                (
                    'Content-Disposition: form-data; '
                    f'name="{name}"; filename="{filename}"\r\n'
                ).encode(),
                f"Content-Type: {content_type}\r\n\r\n".encode(),
                content,
                b"\r\n",
            ]
        )
    parts.append(f"--{boundary}--\r\n".encode())
    return b"".join(parts), f"multipart/form-data; boundary={boundary}"


def _request_text(
    url: str,
    *,
    fields: dict[str, str] | None = None,
    files: dict[str, tuple[str, bytes, str]] | None = None,
    timeout: int = 60,
    maximum_attempts: int = 5,
) -> tuple[str, str]:
    data = None
    headers = {
        "User-Agent": "DrugDesign-agent-vhh/0.2 NetMHCIIpan-web-adapter"
    }
    if fields is not None:
        data, content_type = _encode_multipart(fields, files)
        headers["Content-Type"] = content_type
    for attempt in range(1, maximum_attempts + 1):
        request = urllib.request.Request(
            url,
            data=data,
            headers=headers,
            method="POST" if fields is not None else "GET",
        )
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return (
                    response.read().decode("utf-8", errors="replace"),
                    response.geturl(),
                )
        except urllib.error.HTTPError as exc:
            retryable = (
                exc.code in {408, 425, 429}
                or 500 <= exc.code < 600
            )
            if not retryable or attempt >= maximum_attempts:
                raise
            time.sleep(min(2 ** (attempt - 1), 15))
        except urllib.error.URLError:
            if attempt >= maximum_attempts:
                raise
            time.sleep(min(2 ** (attempt - 1), 15))
    raise AssertionError("HTTP retry loop ended without a result.")


def _extract_job_id(url: str, page: str) -> str:
    query = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)
    if query.get("jobid"):
        return query["jobid"][0]
    match = re.search(r"(?:JobID:\s*|jobid=)([A-F0-9]{16,})", page)
    if not match:
        raise ValueError("DTU response did not contain a NetMHCIIpan job ID.")
    return match.group(1)


def _extract_pre_output(page: str) -> str | None:
    for match in re.finditer(r"<pre[^>]*>(.*?)</pre>", page, re.I | re.S):
        text = html.unescape(re.sub(r"<[^>]+>", "", match.group(1)))
        text = text.replace("\r\n", "\n").replace("\r", "\n").strip()
        if "# NetMHCIIpan version" in text:
            return text + "\n"
    return None


def _extract_server_error(page: str) -> str | None:
    for match in re.finditer(r"<pre[^>]*>(.*?)</pre>", page, re.I | re.S):
        text = html.unescape(re.sub(r"<[^>]+>", "", match.group(1)))
        text = text.replace("\r\n", "\n").replace("\r", "\n").strip()
        if text and "# NetMHCIIpan version" not in text:
            return text
    return None


def _parse_percent_ranks(output: str) -> list[float]:
    header: list[str] | None = None
    ranks: list[float] = []
    for line in output.splitlines():
        fields = line.split()
        if "%Rank_EL" in fields:
            header = fields
            continue
        if not header:
            continue
        rank_index = header.index("%Rank_EL")
        if (
            not fields
            or not fields[0].isdigit()
            or len(fields) <= rank_index
        ):
            continue
        try:
            ranks.append(float(fields[rank_index]))
        except (ValueError, IndexError):
            continue
    return ranks


def _require_external_upload_authorization(
    candidate_id: str,
    parameters: dict[str, object],
) -> None:
    if not bool(parameters.get("allow_external_sequence_upload", False)):
        raise PermissionError("External sequence upload is disabled by config.")
    allowlist = [
        str(item)
        for item in parameters.get("external_upload_candidate_allowlist", [])
    ]
    if not allowlist:
        raise PermissionError("External upload allowlist is empty.")
    if candidate_id not in allowlist:
        raise PermissionError(
            f"Candidate {candidate_id!r} is not in the external upload allowlist."
        )


def _run_local(
    candidate: dict[str, object],
    parameters: dict[str, object],
    paths: dict[str, object],
    input_path: Path,
    output_path: Path,
) -> tuple[list[str], list[str], dict[str, object]]:
    alleles = [str(item) for item in parameters.get("alleles", [])]
    command = [
        str(Path(str(paths["executable"])).resolve()),
        "-f",
        str(input_path),
        "-a",
        ",".join(alleles),
        "-length",
        str(int(parameters.get("peptide_length", 15))),
    ]
    completed = subprocess.run(
        command, check=False, capture_output=True, text=True
    )
    output_path.write_text(completed.stdout, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(
            f"NetMHCIIpan exited with {completed.returncode}: "
            f"{completed.stderr[-1200:]}"
        )
    return (
        [completed.stdout],
        [str(output_path)],
        {"backend": "local", "command": command},
    )


def _run_dtu_web(
    candidate: dict[str, object],
    parameters: dict[str, object],
    thresholds: dict[str, object],
    paths: dict[str, object],
    artifact_dir: Path,
) -> tuple[list[str], list[str], dict[str, object]]:
    candidate_id = str(candidate["candidate_id"])
    _require_external_upload_authorization(candidate_id, parameters)

    alleles = [str(item) for item in parameters.get("alleles", [])]
    maximum = int(parameters.get("web_max_alleles_per_submission", 15))
    chunks = _chunk_alleles(alleles, maximum)
    submit_url = str(paths.get("web_submit_url", DEFAULT_SUBMIT_URL))
    result_template = str(
        paths.get("web_result_url_template", DEFAULT_RESULT_URL)
    )
    web_config = str(paths.get("web_configfile", DEFAULT_WEB_CONFIG))
    request_timeout = int(parameters.get("web_request_timeout_seconds", 90))
    poll_interval = float(parameters.get("web_poll_interval_seconds", 10))
    job_timeout = float(parameters.get("web_job_timeout_seconds", 1800))
    sequence = str(candidate["sequence"])
    peptide_length = int(parameters.get("peptide_length", 15))
    strong_threshold = float(
        thresholds.get("strong_binder_rank", 1.0)
    )
    weak_threshold = float(thresholds.get("weak_binder_rank", 5.0))

    outputs: list[str] = []
    artifacts: list[str] = []
    submissions: list[dict[str, object]] = []
    log_path = artifact_dir / "netmhcii_web_submissions.json"
    for chunk_index, chunk in enumerate(chunks, start=1):
        fields = {
            "configfile": web_config,
            "inp_radio": "fsa",
            "inp": "0",
            "length": str(peptide_length),
            "allele": ",".join(chunk),
            "thrs": str(strong_threshold),
            "thrw": str(weak_threshold),
        }
        fasta_content = f">{candidate_id}\n{sequence}\n".encode("utf-8")
        page, response_url = _request_text(
            submit_url,
            fields=fields,
            files={
                "SEQSUB": (
                    "netmhcii_input.fasta",
                    fasta_content,
                    "text/plain",
                )
            },
            timeout=request_timeout,
        )
        job_id = _extract_job_id(response_url, page)
        result_url = result_template.format(job_id=job_id)
        submission: dict[str, object] = {
            "chunk_index": chunk_index,
            "job_id": job_id,
            "result_url": result_url,
            "alleles": chunk,
            "allele_count": len(chunk),
            "status": "submitted",
        }
        submissions.append(submission)
        log_path.write_text(
            json.dumps(
                {
                    "backend": "dtu_web",
                    "candidate_id": candidate_id,
                    "candidate_sequence_in_log": False,
                    "submissions": submissions,
                },
                ensure_ascii=False,
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        deadline = time.monotonic() + job_timeout
        output = _extract_pre_output(page)
        while output is None:
            server_error = _extract_server_error(page)
            if server_error is not None:
                raise RuntimeError(
                    f"DTU NetMHCIIpan job {job_id} failed: "
                    f"{server_error[:1200]}"
                )
            if time.monotonic() >= deadline:
                raise TimeoutError(
                    f"DTU NetMHCIIpan job {job_id} exceeded "
                    f"{job_timeout:g} seconds."
                )
            time.sleep(poll_interval)
            page, _ = _request_text(result_url, timeout=request_timeout)
            output = _extract_pre_output(page)

        html_path = artifact_dir / (
            f"netmhcii_web_chunk_{chunk_index:02d}_{job_id}.html"
        )
        text_path = artifact_dir / (
            f"netmhcii_web_chunk_{chunk_index:02d}_{job_id}.txt"
        )
        html_path.write_text(page, encoding="utf-8")
        text_path.write_text(output, encoding="utf-8")
        artifacts.extend([str(html_path), str(text_path)])
        outputs.append(output)
        submission["status"] = "completed"
        submission["html_artifact"] = str(html_path)
        submission["text_artifact"] = str(text_path)
        log_path.write_text(
            json.dumps(
                {
                    "backend": "dtu_web",
                    "candidate_id": candidate_id,
                    "candidate_sequence_in_log": False,
                    "submissions": submissions,
                },
                ensure_ascii=False,
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    artifacts.append(str(log_path))
    return (
        outputs,
        artifacts,
        {
            "backend": "dtu_web",
            "third_party_sequence_upload": True,
            "server_confidentiality_statement": (
                "DTU states that submitted sequences are kept confidential "
                "and deleted after processing."
            ),
            "submissions": submissions,
        },
    )


def main() -> None:
    request, response_path = load_request()
    candidate = request["candidate"]
    model = request["model"]
    parameters = model["parameters"]
    thresholds = model["thresholds"]
    paths = model["paths"]
    artifact_dir = Path(request["artifact_dir"])
    input_path = artifact_dir / "netmhcii_input.fasta"
    output_path = artifact_dir / "netmhcii_output.txt"
    input_path.write_text(
        f">{candidate['candidate_id']}\n{candidate['sequence']}\n",
        encoding="utf-8",
    )
    alleles = [str(item) for item in parameters.get("alleles", [])]
    if not alleles:
        raise ValueError("At least one HLA-II allele must be configured.")

    backend = str(parameters.get("backend", "local"))
    try:
        if backend == "local":
            outputs, artifacts, backend_evidence = _run_local(
                candidate, parameters, paths, input_path, output_path
            )
        elif backend == "dtu_web":
            outputs, artifacts, backend_evidence = _run_dtu_web(
                candidate,
                parameters,
                thresholds,
                paths,
                artifact_dir,
            )
        else:
            raise ValueError(f"Unsupported NetMHCIIpan backend: {backend}")
    except PermissionError as exc:
        write_response(
            response_path,
            {
                "status": "SKIPPED",
                "scores": {},
                "flags": ["external_sequence_upload_not_authorized"],
                "evidence": {
                    "backend": backend,
                    "external_upload_policy": str(exc),
                },
                "artifacts": [str(input_path)],
                "message": (
                    "DTU web evaluation was skipped because external "
                    "sequence upload was not authorized for this candidate."
                ),
            },
        )
        return

    ranks = [
        rank for output in outputs for rank in _parse_percent_ranks(output)
    ]
    if not ranks:
        raise ValueError("No %Rank_EL values parsed from NetMHCIIpan output.")
    strong_threshold = float(thresholds.get("strong_binder_rank", 1.0))
    weak_threshold = float(thresholds.get("weak_binder_rank", 5.0))
    strong_count = sum(rank < strong_threshold for rank in ranks)
    weak_count = sum(
        strong_threshold <= rank < weak_threshold for rank in ranks
    )
    warning_count = int(
        thresholds.get("strong_binder_count_warning", 1)
    )
    status = "PASS" if strong_count < warning_count else "WARNING"
    flags = (
        []
        if status == "PASS"
        else ["predicted_hla_ii_strong_binder_peptides"]
    )
    write_response(
        response_path,
        {
            "status": status,
            "scores": {
                "strong_binder_count": strong_count,
                "weak_binder_count": weak_count,
                "evaluated_peptide_allele_count": len(ranks),
                "minimum_percent_rank_el": min(ranks),
                "strong_binder_fraction": strong_count / len(ranks),
            },
            "flags": flags,
            "evidence": {
                "alleles": alleles,
                "allele_count": len(alleles),
                "allele_panel_name": parameters.get(
                    "allele_panel_name", "unspecified"
                ),
                "allele_panel_status": parameters.get(
                    "allele_panel_status", "unknown"
                ),
                "peptide_length": int(
                    parameters.get("peptide_length", 15)
                ),
                **backend_evidence,
                "risk_only_disclaimer": (
                    "Predicted HLA-II presentation is an immunogenicity risk "
                    "signal, not a clinical immunogenicity conclusion."
                ),
            },
            "artifacts": [str(input_path), *artifacts],
            "message": (
                "NetMHCIIpan-4.3 HLA-II presentation risk was computed "
                f"using the {backend} backend."
            ),
        },
    )


if __name__ == "__main__":
    main()
