from __future__ import annotations

import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

from drug_agent_vhh.io import read_fasta
from drug_agent_vhh.prepare_fasta import convert_table_to_fasta


def _write_minimal_xlsx(
    path: Path,
    *,
    sheet_name: str,
    rows: list[list[str]],
) -> None:
    shared_strings: list[str] = []
    indexes: dict[str, int] = {}
    for row in rows:
        for value in row:
            if value not in indexes:
                indexes[value] = len(shared_strings)
                shared_strings.append(value)

    row_xml: list[str] = []
    for row_number, row in enumerate(rows, start=1):
        cells: list[str] = []
        for column_number, value in enumerate(row, start=1):
            column = chr(ord("A") + column_number - 1)
            cells.append(
                f'<c r="{column}{row_number}" t="s">'
                f"<v>{indexes[value]}</v></c>"
            )
        row_xml.append(
            f'<row r="{row_number}">' + "".join(cells) + "</row>"
        )

    workbook = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/'
        'spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/'
        'officeDocument/2006/relationships">'
        f'<sheets><sheet name="{escape(sheet_name)}" sheetId="1" '
        'r:id="rId1"/></sheets></workbook>'
    )
    relationships = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/'
        'package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/'
        '2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        "</Relationships>"
    )
    shared = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<sst xmlns="http://schemas.openxmlformats.org/'
        f'spreadsheetml/2006/main" count="{len(shared_strings)}" '
        f'uniqueCount="{len(shared_strings)}">'
        + "".join(f"<si><t>{escape(value)}</t></si>" for value in shared_strings)
        + "</sst>"
    )
    worksheet = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/'
        'spreadsheetml/2006/main"><sheetData>'
        + "".join(row_xml)
        + "</sheetData></worksheet>"
    )
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("xl/workbook.xml", workbook)
        archive.writestr("xl/_rels/workbook.xml.rels", relationships)
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr("xl/worksheets/sheet1.xml", worksheet)


class PrepareFastaTest(unittest.TestCase):
    def test_csv_is_converted_and_manifest_is_traceable(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "candidates.csv"
            output = root / "candidates.fasta"
            source.write_text(
                "\ufeff抗体名称/编号,重链/VHH序列\n"
                'VHH-1,"ACD EFGHIKLMNPQRSTVWY"\n'
                "VHH-2,CACDEFGHIKLMNPQRSTVWY\n",
                encoding="utf-8",
            )
            result = convert_table_to_fasta(
                input_path=source,
                output_path=output,
                id_column="抗体名称/编号",
                sequence_column="重链/VHH序列",
            )

            candidates = read_fasta(output)
            manifest = json.loads(
                Path(result["manifest_path"]).read_text(encoding="utf-8")
            )
        self.assertEqual(
            [candidate.candidate_id for candidate in candidates],
            ["VHH-1", "VHH-2"],
        )
        self.assertEqual(candidates[0].sequence, "ACDEFGHIKLMNPQRSTVWY")
        self.assertEqual(manifest["counts"]["records_written"], 2)
        self.assertEqual(manifest["records"][0]["source_row"], 2)
        self.assertEqual(len(manifest["source"]["sha256"]), 64)
        self.assertEqual(len(manifest["output"]["sha256"]), 64)

    def test_named_xlsx_sheet_is_converted_without_external_package(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "candidates.xlsx"
            output = root / "candidates.fasta"
            _write_minimal_xlsx(
                source,
                sheet_name="精简原始数据",
                rows=[
                    ["抗体名称/编号", "重链/VHH序列"],
                    ["PVRIG-A11", "CACDEFGHIKLMNPQRSTVWY"],
                ],
            )
            result = convert_table_to_fasta(
                input_path=source,
                output_path=output,
                id_column="抗体名称/编号",
                sequence_column="重链/VHH序列",
                sheet="精简原始数据",
            )
            candidates = read_fasta(output)
        self.assertEqual(result["source"]["sheet"], "精简原始数据")
        self.assertEqual(candidates[0].candidate_id, "PVRIG-A11")

    def test_missing_sheet_or_column_is_reported_clearly(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "candidates.xlsx"
            _write_minimal_xlsx(
                source,
                sheet_name="正确工作表",
                rows=[["ID", "Sequence"], ["VHH-1", "CACD"]],
            )
            with self.assertRaisesRegex(ValueError, "Available worksheets"):
                convert_table_to_fasta(
                    input_path=source,
                    output_path=root / "missing-sheet.fasta",
                    id_column="ID",
                    sequence_column="Sequence",
                    sheet="不存在",
                )
            with self.assertRaisesRegex(ValueError, "Available columns"):
                convert_table_to_fasta(
                    input_path=source,
                    output_path=root / "missing-column.fasta",
                    id_column="抗体名称/编号",
                    sequence_column="Sequence",
                    sheet="正确工作表",
                )

    def test_invalid_rows_fail_by_default_and_can_be_explicitly_skipped(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "candidates.csv"
            strict_output = root / "strict.fasta"
            skipped_output = root / "skipped.fasta"
            source.write_text(
                "ID,Sequence\n"
                "valid,CACDEFGHIKLMNPQRSTVWY\n"
                "invalid,CACDEX\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "row 3"):
                convert_table_to_fasta(
                    input_path=source,
                    output_path=strict_output,
                    id_column="ID",
                    sequence_column="Sequence",
                )
            self.assertFalse(strict_output.exists())

            result = convert_table_to_fasta(
                input_path=source,
                output_path=skipped_output,
                id_column="ID",
                sequence_column="Sequence",
                skip_invalid=True,
            )
        self.assertEqual(result["counts"]["records_written"], 1)
        self.assertEqual(result["counts"]["invalid_rows_skipped"], 1)
        self.assertEqual(result["skipped_rows"][0]["row"], 3)

    def test_existing_output_is_not_overwritten_without_force(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "candidates.csv"
            output = root / "candidates.fasta"
            source.write_text(
                "ID,Sequence\nVHH-1,CACDEFGHIKLMNPQRSTVWY\n",
                encoding="utf-8",
            )
            output.write_text("keep me\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Refusing to overwrite"):
                convert_table_to_fasta(
                    input_path=source,
                    output_path=output,
                    id_column="ID",
                    sequence_column="Sequence",
                )
            self.assertEqual(output.read_text(encoding="utf-8"), "keep me\n")


if __name__ == "__main__":
    unittest.main()
