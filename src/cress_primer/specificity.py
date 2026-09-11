from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from cress_primer.io.fasta import parse_fasta
from cress_primer.io.tables import write_csv
from cress_primer.iupac import IUPAC_DNA_EXPANSIONS, reverse_complement
from cress_primer.models.sequence import Topology

# Mismatch in the last N nt of a primer disproportionately blocks polymerase
# extension rather than just reducing binding affinity -- same threshold the
# design pipeline's own candidate evaluation uses.
THREE_PRIME_WINDOW = 3

DEFAULT_MAX_MISMATCHES = 4


@dataclass(frozen=True)
class PrimerPairInput:
    pair_id: str
    forward_sequence: str
    reverse_sequence: str


def load_primer_pairs(path: Path) -> list[PrimerPairInput]:
    """Reads pair_id/forward_sequence/reverse_sequence columns from a CSV --
    the same columns a design run's own primers.csv already has, so that
    file can be fed straight back in to check specificity against a
    different or expanded sequence set.
    """
    required = {"pair_id", "forward_sequence", "reverse_sequence"}
    with Path(path).open(newline="") as f:
        reader = csv.DictReader(f)
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"primer pairs file is missing column(s): {', '.join(sorted(missing))}")
        return [
            PrimerPairInput(
                pair_id=row["pair_id"],
                forward_sequence=row["forward_sequence"].strip().upper(),
                reverse_sequence=row["reverse_sequence"].strip().upper(),
            )
            for row in reader
        ]


def load_target_sequences(path: Path) -> dict[str, str]:
    records = parse_fasta(path)
    if not records:
        raise ValueError(f"no FASTA records found in {path}")

    sequences: dict[str, str] = {}
    for record in records:
        if not record.raw_id or not record.sequence:
            continue
        seq_id = record.raw_id
        suffix = 1
        while seq_id in sequences:
            suffix += 1
            seq_id = f"{record.raw_id}_{suffix}"
        sequences[seq_id] = record.sequence.upper()

    if not sequences:
        raise ValueError(f"no usable sequences found in {path}")
    return sequences


def _base_matches(primer_base: str, template_base: str) -> bool:
    return template_base in IUPAC_DNA_EXPANSIONS.get(primer_base, "")


def _mismatches(primer: str, template: str) -> list[tuple[int, str, str]]:
    return [(i, p, t) for i, (p, t) in enumerate(zip(primer, template)) if not _base_matches(p, t)]


def find_binding_sites(
    primer: str, sequence: str, strand: str, topology: Topology, max_mismatches: int
) -> list[dict[str, Any]]:
    """Slides `primer` against every window of `sequence` it could
    conceivably bind and reports every position within max_mismatches, best
    (fewest mismatches) first. A brute-force scan (no seed/index) -- fine at
    the primer lengths and sequence counts a specificity check is for; it
    isn't meant to run at design-pipeline scale.

    strand="forward" compares the primer directly to the window;
    strand="reverse" compares it to the window's reverse complement,
    matching how the design pipeline itself interprets a reverse-strand
    primer.
    """
    length = len(primer)
    seq_len = len(sequence)
    if length == 0 or seq_len == 0 or length > seq_len:
        return []

    positions = range(seq_len) if topology == Topology.CIRCULAR else range(seq_len - length + 1)

    sites: list[dict[str, Any]] = []
    for start in positions:
        end = start + length
        if end <= seq_len:
            window = sequence[start:end]
            wraps = False
        else:
            window = sequence[start:] + sequence[: end - seq_len]
            wraps = True
        template = reverse_complement(window) if strand == "reverse" else window
        mismatches = _mismatches(primer, template)
        if len(mismatches) > max_mismatches:
            continue
        three_prime_mismatch = any(pos >= length - THREE_PRIME_WINDOW for pos, _, _ in mismatches)
        sites.append(
            {
                "position": start,
                "wraps_origin": wraps,
                "mismatch_count": len(mismatches),
                "three_prime_mismatch": three_prime_mismatch,
                "mismatches": mismatches,
            }
        )

    sites.sort(key=lambda s: (s["mismatch_count"], s["position"]))
    return sites


def _valid_products(
    forward_sites: list[dict[str, Any]],
    reverse_sites: list[dict[str, Any]],
    forward_length: int,
    reverse_length: int,
    seq_len: int,
    topology: Topology,
) -> list[dict[str, Any]]:
    """Pairs non-wrapping forward/reverse binding sites into candidate
    products, using the same inward-facing-orientation and origin-wrap rule
    as the design pipeline's own pairing stage. A primer whose own binding
    site straddles the origin is excluded from pairing here, same scope
    limitation the pairing stage documents for itself.
    """
    products: list[dict[str, Any]] = []
    for f in forward_sites:
        if f["wraps_origin"]:
            continue
        f_start, f_end = f["position"], f["position"] + forward_length
        for r in reverse_sites:
            if r["wraps_origin"]:
                continue
            r_start, r_end = r["position"], r["position"] + reverse_length

            if f_end <= r_start:
                wraps = False
                product_length = r_end - f_start
            elif topology == Topology.CIRCULAR and r_end <= f_start:
                wraps = True
                product_length = (seq_len - f_start) + r_end
            else:
                continue

            products.append(
                {
                    "forward_position": f_start,
                    "reverse_position": r_start,
                    "product_length": product_length,
                    "wraps_origin": wraps,
                    "total_mismatches": f["mismatch_count"] + r["mismatch_count"],
                }
            )

    products.sort(key=lambda p: (p["total_mismatches"], p["product_length"]))
    return products


def check_pair_against_sequence(
    pair: PrimerPairInput,
    sequence_id: str,
    sequence: str,
    topology: Topology,
    max_mismatches: int,
) -> dict[str, Any]:
    forward_sites = find_binding_sites(pair.forward_sequence, sequence, "forward", topology, max_mismatches)
    reverse_sites = find_binding_sites(pair.reverse_sequence, sequence, "reverse", topology, max_mismatches)
    products = _valid_products(
        forward_sites,
        reverse_sites,
        len(pair.forward_sequence),
        len(pair.reverse_sequence),
        len(sequence),
        topology,
    )
    return {
        "sequence_id": sequence_id,
        "forward_binds": bool(forward_sites),
        "reverse_binds": bool(reverse_sites),
        "forward_site_count": len(forward_sites),
        "reverse_site_count": len(reverse_sites),
        "forward_sites": forward_sites,
        "reverse_sites": reverse_sites,
        "products": products,
        "best_product": products[0] if products else None,
        # More than one binding site for either primer, or more than one
        # viable product, both mean this pair isn't guaranteed to give a
        # single clean band on this sequence.
        "off_target_risk": len(forward_sites) > 1 or len(reverse_sites) > 1 or len(products) > 1,
    }


def run_specificity_check(
    pairs: list[PrimerPairInput],
    sequences: dict[str, str],
    topology: Topology,
    max_mismatches: int,
    outdir: Path,
    on_progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    if not pairs:
        raise ValueError("no primer pairs to check")
    if not sequences:
        raise ValueError("no target sequences to check against")

    progress = on_progress or (lambda message: None)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    pair_reports: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []

    for pair in pairs:
        progress(f"[{pair.pair_id}] checking against {len(sequences)} sequence(s)...")
        per_sequence = [
            check_pair_against_sequence(pair, seq_id, seq, topology, max_mismatches)
            for seq_id, seq in sequences.items()
        ]
        sequences_with_unique_product = sum(
            1 for r in per_sequence if r["best_product"] is not None and not r["off_target_risk"]
        )
        sequences_with_off_target = sum(1 for r in per_sequence if r["off_target_risk"])
        sequences_with_no_binding = sum(
            1 for r in per_sequence if not r["forward_binds"] and not r["reverse_binds"]
        )

        pair_reports.append(
            {
                "pair_id": pair.pair_id,
                "forward_sequence": pair.forward_sequence,
                "reverse_sequence": pair.reverse_sequence,
                "sequences_checked": len(per_sequence),
                "sequences_with_unique_product": sequences_with_unique_product,
                "sequences_with_off_target_risk": sequences_with_off_target,
                "sequences_with_no_binding": sequences_with_no_binding,
                "sequences": per_sequence,
            }
        )
        progress(
            f"[{pair.pair_id}] {sequences_with_unique_product}/{len(per_sequence)} unique product, "
            f"{sequences_with_off_target} off-target risk, {sequences_with_no_binding} no binding"
        )

        for r in per_sequence:
            best = r["best_product"]
            summary_rows.append(
                {
                    "pair_id": pair.pair_id,
                    "sequence_id": r["sequence_id"],
                    "forward_binds": r["forward_binds"],
                    "forward_site_count": r["forward_site_count"],
                    "reverse_binds": r["reverse_binds"],
                    "reverse_site_count": r["reverse_site_count"],
                    "product_length": best["product_length"] if best else "",
                    "wraps_origin": best["wraps_origin"] if best else "",
                    "off_target_risk": r["off_target_risk"],
                }
            )

    report = {
        "topology": topology.value,
        "max_mismatches": max_mismatches,
        "sequence_count": len(sequences),
        "pair_count": len(pairs),
        "pairs": pair_reports,
    }
    report_path = outdir / "specificity_report.json"
    report_path.write_text(json.dumps(report, indent=2))

    summary_path = outdir / "specificity_summary.csv"
    write_csv(
        summary_rows,
        summary_path,
        fieldnames=[
            "pair_id",
            "sequence_id",
            "forward_binds",
            "forward_site_count",
            "reverse_binds",
            "reverse_site_count",
            "product_length",
            "wraps_origin",
            "off_target_risk",
        ],
    )

    return {"report_path": report_path, "summary_path": summary_path, "report": report}
