from __future__ import annotations

import csv
import hashlib
import json
import os
import posixpath
import re
import tempfile
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree

from .io import (
    make_safe_candidate_id,
    normalize_sequence,
    sha256_file,
)


STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
CELL_REFERENCE = re.compile(r"^([A-Za-z]+)")


@dataclass(slots=True)
class PreparedFastaRecord:
    source_row: int
    original_id: str
    candidate_id: str
    sequence: str


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _column_index(reference: str) -> int:
    match = CELL_REFERENCE.match(reference)
    if not match:
        raise ValueError(f"Invalid XLSX cell reference: {reference!r}.")
    index = 0
    for character in match.group(1).upper():
        index = index * 26 + ord(character) - ord("A") + 1
    return index - 1


def _normalise_archive_path(base: str, target: str) -> str:
    if target.startswith("/"):
        path = posixpath.normpath(target.lstrip("/"))
    else:
        path = posixpath.normpath(posixpath.join(base, target))
    if path == ".." or path.startswith("../"):
        raise ValueError(f"Unsafe XLSX relationship target: {target!r}.")
    return path


def _xlsx_sheet_location(
    archive: zipfile.ZipFile,
    requested_sheet: str | None,
) -> tuple[str, str]:
    try:
        workbook_root = ElementTree.fromstring(
            archive.read("xl/workbook.xml")
        )
        relationships_root = ElementTree.fromstring(
            archive.read("xl/_rels/workbook.xml.rels")
        )
    except KeyError as exc:
        raise ValueError("XLSX is missing its workbook metadata.") from exc

    relationships: dict[str, str] = {}
    for node in relationships_root.iter():
        if _local_name(node.tag) != "Relationship":
            continue
        relationship_id = node.attrib.get("Id")
        target = node.attrib.get("Target")
        if relationship_id and target:
            relationships[relationship_id] = _normalise_archive_path(
                "xl", target
            )

    sheets: list[tuple[str, str]] = []
    for node in workbook_root.iter():
        if _local_name(node.tag) != "sheet":
            continue
        name = node.attrib.get("name")
        relationship_id = next(
            (
                value
                for key, value in node.attrib.items()
                if _local_name(key) == "id"
            ),
            None,
        )
        if name and relationship_id and relationship_id in relationships:
            sheets.append((name, relationships[relationship_id]))
    if not sheets:
        raise ValueError("XLSX does not contain a readable worksheet.")

    if requested_sheet is None:
        return sheets[0]
    for name, location in sheets:
        if name == requested_sheet:
            return name, location
    available = ", ".join(repr(name) for name, _ in sheets)
    raise ValueError(
        f"Worksheet {requested_sheet!r} was not found. "
        f"Available worksheets: {available}."
    )


def _xlsx_shared_strings(archive: zipfile.ZipFile) -> list[str]:
    try:
        root = ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))
    except KeyError:
        return []
    strings: list[str] = []
    for node in root:
        if _local_name(node.tag) != "si":
            continue
        strings.append(
            "".join(
                descendant.text or ""
                for descendant in node.iter()
                if _local_name(descendant.tag) == "t"
            )
        )
    return strings


def _xlsx_cell_text(
    cell: ElementTree.Element,
    shared_strings: list[str],
) -> str:
    cell_type = cell.attrib.get("t", "")
    if cell_type == "inlineStr":
        return "".join(
            node.text or ""
            for node in cell.iter()
            if _local_name(node.tag) == "t"
        )
    value_node = next(
        (
            node
            for node in cell
            if _local_name(node.tag) == "v"
        ),
        None,
    )
    if value_node is None or value_node.text is None:
        return ""
    value = value_node.text
    if cell_type == "s":
        try:
            return shared_strings[int(value)]
        except (IndexError, ValueError) as exc:
            raise ValueError(
                f"Invalid XLSX shared-string index: {value!r}."
            ) from exc
    if cell_type == "b":
        return "TRUE" if value == "1" else "FALSE"
    return value


def _read_xlsx_rows(
    path: Path,
    sheet: str | None,
) -> tuple[str, list[tuple[int, dict[int, str]]]]:
    try:
        with zipfile.ZipFile(path) as archive:
            actual_sheet, sheet_location = _xlsx_sheet_location(
                archive, sheet
            )
            shared_strings = _xlsx_shared_strings(archive)
            try:
                sheet_handle = archive.open(sheet_location)
            except KeyError as exc:
                raise ValueError(
                    f"XLSX worksheet data is missing: {sheet_location}."
                ) from exc
            rows: list[tuple[int, dict[int, str]]] = []
            with sheet_handle:
                previous_row = 0
                for _, element in ElementTree.iterparse(
                    sheet_handle, events=("end",)
                ):
                    if _local_name(element.tag) != "row":
                        continue
                    row_number = int(
                        element.attrib.get("r", previous_row + 1)
                    )
                    previous_row = row_number
                    values: dict[int, str] = {}
                    fallback_column = 0
                    for cell in element:
                        if _local_name(cell.tag) != "c":
                            continue
                        reference = cell.attrib.get("r")
                        column = (
                            _column_index(reference)
                            if reference
                            else fallback_column
                        )
                        fallback_column = column + 1
                        values[column] = _xlsx_cell_text(
                            cell, shared_strings
                        )
                    rows.append((row_number, values))
                    element.clear()
    except zipfile.BadZipFile as exc:
        raise ValueError(f"{path} is not a valid XLSX file.") from exc
    return actual_sheet, rows


def _read_csv_rows(
    path: Path,
    *,
    encoding: str,
    delimiter: str | None,
) -> list[tuple[int, dict[int, str]]]:
    with path.open("r", encoding=encoding, newline="") as handle:
        sample = handle.read(8192)
        handle.seek(0)
        if delimiter is None:
            try:
                dialect = csv.Sniffer().sniff(
                    sample, delimiters=",;\t|"
                )
            except csv.Error:
                dialect = csv.excel
            reader = csv.reader(handle, dialect)
        else:
            if len(delimiter) != 1:
                raise ValueError("CSV delimiter must be one character.")
            reader = csv.reader(handle, delimiter=delimiter)
        return [
            (
                row_number,
                {index: value for index, value in enumerate(row)},
            )
            for row_number, row in enumerate(reader, start=1)
        ]


def _resolve_columns(
    header_values: dict[int, str],
    *,
    id_column: str,
    sequence_column: str,
) -> tuple[int, int]:
    if not id_column.strip() or not sequence_column.strip():
        raise ValueError("ID and sequence column names cannot be empty.")
    if id_column.strip() == sequence_column.strip():
        raise ValueError("ID and sequence columns must be different.")

    columns: dict[str, int] = {}
    duplicate_columns: set[str] = set()
    for index, raw_name in header_values.items():
        name = raw_name.strip()
        if not name:
            continue
        if name in columns:
            duplicate_columns.add(name)
        else:
            columns[name] = index
    if duplicate_columns:
        duplicates = ", ".join(sorted(duplicate_columns))
        raise ValueError(
            f"Header contains duplicate column names: {duplicates}."
        )

    missing = [
        name
        for name in (id_column.strip(), sequence_column.strip())
        if name not in columns
    ]
    if missing:
        available = ", ".join(repr(name) for name in columns)
        raise ValueError(
            "Required column(s) not found: "
            + ", ".join(repr(name) for name in missing)
            + f". Available columns: {available}."
        )
    return columns[id_column.strip()], columns[sequence_column.strip()]


def _format_row_errors(
    errors: list[dict[str, object]],
    *,
    maximum: int = 20,
) -> str:
    lines = [
        f"row {item['row']}: {item['message']}"
        for item in errors[:maximum]
    ]
    if len(errors) > maximum:
        lines.append(f"... and {len(errors) - maximum} more invalid rows")
    return "\n".join(lines)


def _prepare_records(
    rows: list[tuple[int, dict[int, str]]],
    *,
    header_row: int,
    id_column: str,
    sequence_column: str,
    skip_invalid: bool,
) -> tuple[
    list[PreparedFastaRecord],
    int,
    list[dict[str, object]],
]:
    header_values = next(
        (values for number, values in rows if number == header_row),
        None,
    )
    if header_values is None:
        raise ValueError(f"Header row {header_row} was not found.")
    id_index, sequence_index = _resolve_columns(
        header_values,
        id_column=id_column,
        sequence_column=sequence_column,
    )

    records: list[PreparedFastaRecord] = []
    errors: list[dict[str, object]] = []
    blank_rows = 0
    seen_ids: dict[str, int] = {}
    for row_number, values in rows:
        if row_number <= header_row:
            continue
        original_id = values.get(id_index, "").strip()
        raw_sequence = values.get(sequence_index, "").strip()
        if not original_id and not raw_sequence:
            blank_rows += 1
            continue

        row_messages: list[str] = []
        if not original_id:
            row_messages.append("ID is empty")
        if not raw_sequence:
            row_messages.append("sequence is empty")
        sequence = normalize_sequence(raw_sequence)
        invalid_symbols = sorted(set(sequence) - STANDARD_AMINO_ACIDS)
        if invalid_symbols:
            row_messages.append(
                "sequence contains unsupported amino-acid symbols: "
                + ",".join(invalid_symbols)
            )

        candidate_id = ""
        if original_id:
            try:
                candidate_id = make_safe_candidate_id(original_id)
            except ValueError as exc:
                row_messages.append(str(exc))
        if candidate_id and candidate_id in seen_ids:
            row_messages.append(
                f"candidate ID collides with row "
                f"{seen_ids[candidate_id]} after safe normalization"
            )
        if row_messages:
            errors.append(
                {
                    "row": row_number,
                    "message": "; ".join(row_messages),
                }
            )
            continue

        seen_ids[candidate_id] = row_number
        records.append(
            PreparedFastaRecord(
                source_row=row_number,
                original_id=original_id,
                candidate_id=candidate_id,
                sequence=sequence,
            )
        )

    if errors and not skip_invalid:
        raise ValueError(
            f"Found {len(errors)} invalid data row(s). "
            "No FASTA was written. Fix the source table or rerun with "
            "--skip-invalid after reviewing the errors:\n"
            + _format_row_errors(errors)
        )
    if not records:
        raise ValueError("No valid candidate records were found.")
    return records, blank_rows, errors


def _fasta_text(
    records: list[PreparedFastaRecord],
    *,
    line_width: int = 80,
) -> str:
    lines: list[str] = []
    for record in records:
        original_id = json.dumps(
            record.original_id, ensure_ascii=False
        )
        lines.append(
            f">{record.candidate_id} source_row={record.source_row} "
            f"original_id={original_id}"
        )
        lines.extend(
            record.sequence[offset : offset + line_width]
            for offset in range(0, len(record.sequence), line_width)
        )
    return "\n".join(lines) + "\n"


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            "w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
            temporary_path = Path(handle.name)
        os.replace(temporary_path, path)
        temporary_path = None
    finally:
        if temporary_path is not None and temporary_path.exists():
            temporary_path.unlink()


def convert_table_to_fasta(
    *,
    input_path: str | Path,
    output_path: str | Path,
    id_column: str,
    sequence_column: str,
    sheet: str | None = None,
    header_row: int = 1,
    csv_encoding: str = "utf-8-sig",
    delimiter: str | None = None,
    skip_invalid: bool = False,
    force: bool = False,
    manifest_path: str | Path | None = None,
) -> dict[str, object]:
    source = Path(input_path).resolve()
    output = Path(output_path).resolve()
    manifest = (
        Path(manifest_path).resolve()
        if manifest_path is not None
        else Path(str(output) + ".manifest.json")
    )
    if not source.is_file():
        raise ValueError(f"Input table was not found: {source}.")
    if source == output or source == manifest:
        raise ValueError("Input and output paths must be different.")
    if header_row < 1:
        raise ValueError("Header row must be at least 1.")
    if not force:
        existing = [path for path in (output, manifest) if path.exists()]
        if existing:
            raise ValueError(
                "Refusing to overwrite existing output: "
                + ", ".join(str(path) for path in existing)
                + ". Use --force only after confirming replacement."
            )

    suffix = source.suffix.lower()
    actual_sheet: str | None = None
    if suffix == ".xlsx":
        actual_sheet, rows = _read_xlsx_rows(source, sheet)
        input_format = "xlsx"
    elif suffix == ".csv":
        if sheet is not None:
            raise ValueError("--sheet can only be used with XLSX input.")
        rows = _read_csv_rows(
            source,
            encoding=csv_encoding,
            delimiter=delimiter,
        )
        input_format = "csv"
    else:
        raise ValueError(
            "Unsupported input format. Use a .xlsx or .csv file."
        )

    records, blank_rows, row_errors = _prepare_records(
        rows,
        header_row=header_row,
        id_column=id_column,
        sequence_column=sequence_column,
        skip_invalid=skip_invalid,
    )
    _atomic_write_text(output, _fasta_text(records))
    output_sha256 = sha256_file(output)

    payload: dict[str, object] = {
        "schema_version": "1.0",
        "created_at_utc": datetime.now(timezone.utc)
        .isoformat()
        .replace("+00:00", "Z"),
        "source": {
            "path": str(source),
            "sha256": sha256_file(source),
            "format": input_format,
            "sheet": actual_sheet,
            "header_row": header_row,
            "id_column": id_column,
            "sequence_column": sequence_column,
            "csv_encoding": csv_encoding if input_format == "csv" else None,
            "delimiter": delimiter if input_format == "csv" else None,
        },
        "output": {
            "path": str(output),
            "sha256": output_sha256,
            "record_count": len(records),
        },
        "counts": {
            "records_written": len(records),
            "blank_rows_ignored": blank_rows,
            "invalid_rows_skipped": (
                len(row_errors) if skip_invalid else 0
            ),
        },
        "records": [
            {
                "source_row": record.source_row,
                "original_id": record.original_id,
                "candidate_id": record.candidate_id,
                "sequence_length": len(record.sequence),
                "sequence_sha256": hashlib.sha256(
                    record.sequence.encode("utf-8")
                ).hexdigest(),
            }
            for record in records
        ],
        "skipped_rows": row_errors if skip_invalid else [],
    }
    _atomic_write_text(
        manifest,
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
    )
    payload["manifest_path"] = str(manifest)
    return payload
