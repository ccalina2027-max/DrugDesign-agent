from __future__ import annotations

import io
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError, URLError


RUNNERS = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "drug_agent_vhh"
    / "runners"
)
sys.path.insert(0, str(RUNNERS))

from boltz2_runner import _confidence_flags, _prepare_structure_only_cache
from nanobind_runner import _parse_interval
from netmhciipan43_runner import (
    _chunk_alleles,
    _encode_multipart,
    _extract_job_id,
    _extract_pre_output,
    _extract_server_error,
    _parse_percent_ranks,
    _request_text,
    _require_external_upload_authorization,
)


class NanoBindIntervalTests(unittest.TestCase):
    def test_bounded_interval(self) -> None:
        self.assertEqual(
            _parse_interval("[3.5e-09,4e-09] M"),
            (3.5e-09, 4e-09),
        )

    def test_censored_intervals(self) -> None:
        self.assertEqual(_parse_interval("<1e-10 M"), (0.0, 1e-10))
        self.assertEqual(_parse_interval(">1e-06 M"), (1e-06, None))

    def test_unknown_interval_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "Unrecognised"):
            _parse_interval("about 2 nM")


class BoltzStructureCacheTests(unittest.TestCase):
    def test_structure_assets_are_extracted_without_affinity_weight(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            cache = Path(temporary)
            (cache / "boltz2_conf.ckpt").write_bytes(b"checkpoint")
            with tarfile.open(cache / "mols.tar", "w") as archive:
                content = b"component"
                info = tarfile.TarInfo("mols/example.cif")
                info.size = len(content)
                archive.addfile(info, io.BytesIO(content))

            _prepare_structure_only_cache(cache)

            self.assertEqual(
                (cache / "mols/example.cif").read_bytes(),
                b"component",
            )
            self.assertFalse((cache / "boltz2_aff.ckpt").exists())

    def test_missing_structure_asset_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            cache = Path(temporary)
            (cache / "boltz2_conf.ckpt").write_bytes(b"checkpoint")
            with self.assertRaisesRegex(FileNotFoundError, "mols.tar"):
                _prepare_structure_only_cache(cache)


class BoltzConfidenceTests(unittest.TestCase):
    def test_low_interface_is_warned_even_when_overall_is_high(self) -> None:
        self.assertEqual(
            _confidence_flags(
                {"confidence_score": 0.68, "iptm": 0.48},
                {
                    "complex_confidence_warning": 0.5,
                    "interface_iptm_warning": 0.5,
                },
            ),
            ["low_interface_iptm"],
        )

    def test_missing_interface_metric_is_warned(self) -> None:
        self.assertEqual(
            _confidence_flags({"confidence_score": 0.8}, {}),
            ["interface_iptm_unavailable"],
        )


class NetMHCIIpanWebTests(unittest.TestCase):
    def test_global_panel_is_split_at_web_limit(self) -> None:
        alleles = [f"allele_{index}" for index in range(26)]
        chunks = _chunk_alleles(alleles)
        self.assertEqual([len(chunk) for chunk in chunks], [15, 11])
        self.assertEqual(
            [item for chunk in chunks for item in chunk], alleles
        )

    def test_job_id_is_parsed_from_result_url(self) -> None:
        self.assertEqual(
            _extract_job_id(
                "https://example.test/result?jobid=ABCDEF0123456789",
                "",
            ),
            "ABCDEF0123456789",
        )

    def test_preformatted_server_output_is_extracted(self) -> None:
        page = (
            "<html><pre># NetMHCIIpan version 4.3k\n"
            "value &lt;= SB</pre></html>"
        )
        self.assertEqual(
            _extract_pre_output(page),
            "# NetMHCIIpan version 4.3k\nvalue <= SB\n",
        )

    def test_server_error_is_detected_without_waiting_for_timeout(self) -> None:
        self.assertEqual(
            _extract_server_error(
                "<html><pre>You must specify input file by using -f</pre></html>"
            ),
            "You must specify input file by using -f",
        )

    def test_fasta_is_encoded_as_a_named_file_upload(self) -> None:
        body, content_type = _encode_multipart(
            {"inp": "0"},
            {
                "SEQSUB": (
                    "netmhcii_input.fasta",
                    b">public\nAAAA\n",
                    "text/plain",
                )
            },
        )
        self.assertIn("multipart/form-data; boundary=", content_type)
        self.assertIn(
            b'name="SEQSUB"; filename="netmhcii_input.fasta"', body
        )
        self.assertIn(b">public\nAAAA\n", body)

    def test_external_upload_requires_switch_and_exact_allowlist(self) -> None:
        with self.assertRaisesRegex(PermissionError, "disabled"):
            _require_external_upload_authorization(
                "approved", {"allow_external_sequence_upload": False}
            )
        with self.assertRaisesRegex(PermissionError, "allowlist is empty"):
            _require_external_upload_authorization(
                "approved",
                {
                    "allow_external_sequence_upload": True,
                    "external_upload_candidate_allowlist": [],
                },
            )
        with self.assertRaisesRegex(PermissionError, "not in"):
            _require_external_upload_authorization(
                "not-approved",
                {
                    "allow_external_sequence_upload": True,
                    "external_upload_candidate_allowlist": ["approved"],
                },
            )
        _require_external_upload_authorization(
            "approved",
            {
                "allow_external_sequence_upload": True,
                "external_upload_candidate_allowlist": ["approved"],
            },
        )

    def test_percent_rank_rows_are_parsed(self) -> None:
        output = (
            "Pos MHC Peptide Identity Score_EL %Rank_EL Exp_Bind BindLevel\n"
            "1 DRB1_0301 AAAAAAAAAAAAAAA sample 0.2 0.75 NA\n"
            "2 DRB1_0301 CCCCCCCCCCCCCCC sample 0.1 3.25 NA <=WB\n"
            "Number of strong binders: 0 Number of weak binders: 0\n"
        )
        self.assertEqual(_parse_percent_ranks(output), [0.75, 3.25])

    def test_transient_network_failure_is_retried(self) -> None:
        class FakeResponse:
            def __enter__(self) -> "FakeResponse":
                return self

            def __exit__(self, *args: object) -> None:
                return None

            def read(self) -> bytes:
                return b"result"

            def geturl(self) -> str:
                return "https://example.test/result"

        with (
            patch(
                "netmhciipan43_runner.urllib.request.urlopen",
                side_effect=[URLError("temporary DNS failure"), FakeResponse()],
            ) as mocked,
            patch("netmhciipan43_runner.time.sleep") as sleep,
        ):
            self.assertEqual(
                _request_text("https://example.test"),
                ("result", "https://example.test/result"),
            )
        self.assertEqual(mocked.call_count, 2)
        sleep.assert_called_once_with(1)

    def test_retryable_http_failure_is_retried(self) -> None:
        class FakeResponse:
            def __enter__(self) -> "FakeResponse":
                return self

            def __exit__(self, *args: object) -> None:
                return None

            def read(self) -> bytes:
                return b"result"

            def geturl(self) -> str:
                return "https://example.test/result"

        temporary_error = HTTPError(
            "https://example.test",
            503,
            "Service Unavailable",
            None,
            None,
        )
        with (
            patch(
                "netmhciipan43_runner.urllib.request.urlopen",
                side_effect=[temporary_error, FakeResponse()],
            ) as mocked,
            patch("netmhciipan43_runner.time.sleep") as sleep,
        ):
            self.assertEqual(
                _request_text("https://example.test"),
                ("result", "https://example.test/result"),
            )
        self.assertEqual(mocked.call_count, 2)
        sleep.assert_called_once_with(1)


if __name__ == "__main__":
    unittest.main()
