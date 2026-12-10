"""Primer-bounded amplicon extraction for non-antibody display libraries."""

from __future__ import annotations

import gzip
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqIO.QualityIO import FastqGeneralIterator

from pipeline.sample_sheet import validate_sample_sheet


DNA_RE = re.compile(r"^[ACGTN]+$")


def _normalize_dna(value: str, *, label: str) -> str:
    sequence = re.sub(r"\s+", "", str(value or "")).upper()
    if not sequence or not DNA_RE.fullmatch(sequence):
        raise ValueError(f"{label} must contain only A/C/G/T/N bases")
    return sequence


def extract_between_primers(
    sequence: str,
    upstream_primer: str,
    downstream_primer: str,
) -> tuple[str, str] | None:
    """Return the shortest insert and its strand when both primers are found."""
    sequence = _normalize_dna(sequence, label="read sequence")
    upstream = _normalize_dna(upstream_primer, label="upstream primer")
    downstream = _normalize_dna(downstream_primer, label="downstream primer")

    candidates: list[tuple[int, int, str, str]] = []
    reverse = str(Seq(sequence).reverse_complement())
    for strand_order, (strand, oriented) in enumerate(
        (("forward", sequence), ("reverse", reverse))
    ):
        upstream_start = oriented.find(upstream)
        while upstream_start >= 0:
            insert_start = upstream_start + len(upstream)
            downstream_start = oriented.find(downstream, insert_start)
            while downstream_start >= 0:
                insert = oriented[insert_start:downstream_start]
                candidates.append((len(insert), strand_order, insert, strand))
                downstream_start = oriented.find(downstream, downstream_start + 1)
            upstream_start = oriented.find(upstream, upstream_start + 1)

    if not candidates:
        return None
    _, _, insert, strand = min(candidates, key=lambda item: (item[0], item[1]))
    return insert, strand


def summarize_inserts(
    insert_counts: Counter[str],
    *,
    total_merged_reads: int,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Build nucleotide-variant and amino-acid frequency tables."""
    bounded_reads = int(sum(insert_counts.values()))
    nt_rows = []
    aa_counter: Counter[str] = Counter()
    aa_nt_variants: dict[str, set[str]] = {}
    in_frame_reads = 0
    stop_free_reads = 0

    for insert_nt, count in insert_counts.items():
        in_frame = bool(insert_nt) and len(insert_nt) % 3 == 0
        sequence_aa = str(Seq(insert_nt).translate()) if in_frame else ""
        has_stop = "*" in sequence_aa if sequence_aa else False
        if in_frame:
            in_frame_reads += count
            aa_counter[sequence_aa] += count
            aa_nt_variants.setdefault(sequence_aa, set()).add(insert_nt)
            if not has_stop:
                stop_free_reads += count
        nt_rows.append(
            {
                "sequence_nt": insert_nt,
                "sequence_aa": sequence_aa,
                "count": int(count),
                "frequency_bounded": count / bounded_reads if bounded_reads else 0.0,
                "frequency_all_merged": count / total_merged_reads if total_merged_reads else 0.0,
                "insert_nt_length": len(insert_nt),
                "insert_aa_length": len(sequence_aa),
                "in_frame": in_frame,
                "has_stop": has_stop,
            }
        )

    nt_table = pd.DataFrame(
        nt_rows,
        columns=[
            "sequence_nt",
            "sequence_aa",
            "count",
            "frequency_bounded",
            "frequency_all_merged",
            "insert_nt_length",
            "insert_aa_length",
            "in_frame",
            "has_stop",
        ],
    )
    if not nt_table.empty:
        nt_table.sort_values(["count", "sequence_nt"], ascending=[False, True], inplace=True)
        nt_table.reset_index(drop=True, inplace=True)

    aa_rows = [
        {
            "sequence_aa": sequence_aa,
            "count": int(count),
            "frequency": count / in_frame_reads if in_frame_reads else 0.0,
            "frequency_all_merged": count / total_merged_reads if total_merged_reads else 0.0,
            "unique_nt_variants": len(aa_nt_variants[sequence_aa]),
            "insert_aa_length": len(sequence_aa),
            "has_stop": "*" in sequence_aa,
        }
        for sequence_aa, count in aa_counter.items()
    ]
    aa_table = pd.DataFrame(
        aa_rows,
        columns=[
            "sequence_aa",
            "count",
            "frequency",
            "frequency_all_merged",
            "unique_nt_variants",
            "insert_aa_length",
            "has_stop",
        ],
    )
    if not aa_table.empty:
        aa_table.sort_values(["count", "sequence_aa"], ascending=[False, True], inplace=True)
        aa_table.reset_index(drop=True, inplace=True)
        aa_table.insert(0, "rank", range(1, len(aa_table) + 1))

    qc = {
        "merged_reads_scanned": int(total_merged_reads),
        "primer_bounded_reads": bounded_reads,
        "primer_bounded_pct": 100 * bounded_reads / total_merged_reads if total_merged_reads else 0.0,
        "in_frame_reads": int(in_frame_reads),
        "in_frame_pct_of_bounded": 100 * in_frame_reads / bounded_reads if bounded_reads else 0.0,
        "stop_free_reads": int(stop_free_reads),
        "stop_free_pct_of_in_frame": 100 * stop_free_reads / in_frame_reads if in_frame_reads else 0.0,
        "unique_nt_inserts": len(insert_counts),
        "unique_aa_inserts": len(aa_counter),
    }
    return nt_table, aa_table, qc


def extract_from_merged_fastq(
    fastq_path: Path,
    *,
    upstream_primer: str,
    downstream_primer: str,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    insert_counts: Counter[str] = Counter()
    strand_counts: Counter[str] = Counter()
    total_reads = 0

    with gzip.open(fastq_path, "rt") as handle:
        for _title, sequence, _quality in FastqGeneralIterator(handle):
            total_reads += 1
            match = extract_between_primers(sequence, upstream_primer, downstream_primer)
            if match is None:
                continue
            insert, strand = match
            insert_counts[insert] += 1
            strand_counts[strand] += 1

    nt_table, aa_table, qc = summarize_inserts(
        insert_counts,
        total_merged_reads=total_reads,
    )
    qc["forward_primer_bounded_reads"] = int(strand_counts["forward"])
    qc["reverse_primer_bounded_reads"] = int(strand_counts["reverse"])
    return nt_table, aa_table, qc


def _merge_fastq_pair(
    name: str,
    read1: Path,
    read2: Path,
    *,
    cfg: dict,
    merged_dir: Path,
) -> tuple[Path, dict]:
    merged_dir.mkdir(parents=True, exist_ok=True)
    merged_fastq = merged_dir / f"{name}_merged.fastq.gz"
    json_path = merged_dir / f"{name}_fastp.json"
    fastp_cfg = cfg["fastp"]
    command = [
        str(cfg["general"]["fastp_path"]),
        "--in1", str(read1),
        "--in2", str(read2),
        "--merge",
        "--merged_out", str(merged_fastq),
        "--json", str(json_path),
        "--qualified_quality_phred", str(fastp_cfg["qualified_quality_phred"]),
        "--unqualified_percent_limit", str(fastp_cfg["unqualified_percent_limit"]),
        "--length_required", str(fastp_cfg["length_required"]),
        "--n_base_limit", str(fastp_cfg["n_base_limit"]),
        "--overlap_len_require", str(fastp_cfg["overlap_len_require"]),
        "--overlap_diff_limit", str(fastp_cfg["overlap_diff_limit"]),
        "--thread", str(fastp_cfg["thread"]),
    ]
    for flag, option in [
        ("correction", "--correction"),
        ("disable_adapter_trimming", "--disable_adapter_trimming"),
        ("disable_trim_poly_g", "--disable_trim_poly_g"),
    ]:
        if fastp_cfg.get(flag):
            command.append(option)

    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"fastp failed for {name}: {result.stderr.strip()}")
    with json_path.open() as handle:
        fastp_json = json.load(handle)
    return merged_fastq, {
        "input_read_pairs": int(fastp_json["read1_before_filtering"]["total_reads"]),
        "fastp_merged_reads": int(fastp_json["merged_and_filtered"]["total_reads"]),
    }


def _safe_filename(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")


def run_amplicon_workflow(
    cfg: dict,
    sample_sheet: Path,
    fastq_folder: Path,
    *,
    workflow_name: str,
    output_folder: str | None = None,
    block: str | None = None,
) -> Path:
    workflows = cfg.get("amplicon_workflows", {})
    if workflow_name not in workflows:
        known = ", ".join(sorted(workflows)) or "<none>"
        raise ValueError(f"Unknown amplicon workflow '{workflow_name}'. Known workflows: {known}")
    workflow = workflows[workflow_name]
    upstream = _normalize_dna(workflow.get("upstream_primer"), label="upstream primer")
    downstream = _normalize_dna(workflow.get("downstream_primer"), label="downstream primer")
    selected_block = str(block or workflow.get("block") or "").strip()
    if not selected_block:
        raise ValueError("Amplicon workflow requires a block name in config or --block")

    fastq_folder = Path(fastq_folder)
    sheet = validate_sample_sheet(
        Path(sample_sheet),
        fastq_folder,
        allowed_libraries=tuple(cfg.get("libraries", {}).keys()),
        current_library="mixed",
        library_aliases=cfg.get("library_aliases"),
        require_fastq=True,
    )
    selected = sheet[sheet["block"].astype(str).str.casefold() == selected_block.casefold()].copy()
    if selected.empty:
        available = ", ".join(sorted(sheet["block"].dropna().astype(str).unique()))
        raise ValueError(f"No samples matched block '{selected_block}'. Available blocks: {available}")

    output_name = output_folder or workflow.get("output_folder") or f"results_{workflow_name}"
    output_dir = fastq_folder.parent / output_name
    per_sample_dir = output_dir / "per_sample"
    merged_dir = output_dir / "merged"
    per_sample_dir.mkdir(parents=True, exist_ok=True)

    combined_aa = []
    qc_rows = []
    for row in selected.itertuples(index=False):
        sample_name = str(row.Sample_Name)
        safe_name = _safe_filename(sample_name)
        merged_fastq, merge_qc = _merge_fastq_pair(
            safe_name,
            Path(row.read1),
            Path(row.read2),
            cfg=cfg,
            merged_dir=merged_dir,
        )
        nt_table, aa_table, extraction_qc = extract_from_merged_fastq(
            merged_fastq,
            upstream_primer=upstream,
            downstream_primer=downstream,
        )

        metadata = {
            "sample": sample_name,
            "TubeBarcode": str(row.TubeBarcode),
            "antigen": str(row.antigen),
            "block": str(row.block),
            "round": str(row.round),
            "arm": str(row.arm),
            "condition": str(row.condition),
            "workflow": workflow_name,
        }
        for key, value in reversed(list(metadata.items())):
            nt_table.insert(0, key, value)
            aa_table.insert(0, key, value)
        nt_table.to_csv(per_sample_dir / f"{safe_name}_nt_variants.csv", index=False)
        aa_table.to_csv(per_sample_dir / f"{safe_name}_aa_frequencies.csv", index=False)
        combined_aa.append(aa_table)
        qc_rows.append({**metadata, **merge_qc, **extraction_qc})

    combined = pd.concat(combined_aa, ignore_index=True) if combined_aa else pd.DataFrame()
    combined.to_csv(output_dir / "amino_acid_frequencies_long.csv", index=False)
    if not combined.empty:
        matrix = combined.pivot_table(
            index="sequence_aa",
            columns="sample",
            values=["count", "frequency"],
            aggfunc="sum",
            fill_value=0,
        ).reset_index()
        matrix.columns = [
            " ".join(str(part) for part in column if str(part)).strip()
            if isinstance(column, tuple)
            else str(column)
            for column in matrix.columns
        ]
        frequency_columns = [column for column in matrix.columns if column.startswith("frequency ")]
        matrix["max_frequency"] = matrix[frequency_columns].max(axis=1)
        matrix.sort_values("max_frequency", ascending=False, inplace=True)
        matrix.to_csv(output_dir / "amino_acid_frequency_matrix.csv", index=False)

    qc_table = pd.DataFrame(qc_rows)
    qc_table.to_csv(output_dir / "amplicon_qc.csv", index=False)
    manifest = {
        "workflow": workflow_name,
        "block": selected_block,
        "upstream_primer": upstream,
        "downstream_primer": downstream,
        "samples": len(selected),
        "output_dir": str(output_dir),
    }
    with (output_dir / "run_manifest.json").open("w") as handle:
        json.dump(manifest, handle, indent=2)
    return output_dir
