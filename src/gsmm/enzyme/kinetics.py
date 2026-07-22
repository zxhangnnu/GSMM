"""Traceable selection of turnover numbers from the GECKO BRENDA snapshot."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from pathlib import Path
import re
from statistics import median
from typing import Iterable, Sequence

import numpy as np


_NORMALISE = re.compile(r"[^a-z0-9]+")


def normalise_name(value: str) -> str:
    """Normalise metabolite names for conservative exact-name comparisons."""

    return _NORMALISE.sub("", value.casefold())


@dataclass(frozen=True)
class BrendaRecord:
    """One row from GECKO's BRENDA-derived ``max_KCAT.txt`` snapshot."""

    ec_number: str
    substrate: str
    organism: str
    value_s: float
    raw_flag: str

    @property
    def is_eukaryote(self) -> bool:
        return "//eukaryotes" in self.organism.casefold()


@dataclass(frozen=True)
class KcatSelection:
    """Selected turnover number and uncertainty interval for one direction."""

    value_s: float
    lower_s: float
    upper_s: float
    source_category: str
    ec_number: str
    candidate_count: int
    matched_substrates: tuple[str, ...]
    selection_rule: str


def _log_summary(values: Sequence[float]) -> tuple[float, float, float]:
    clean = np.asarray([x for x in values if x > 0 and isfinite(x)], dtype=float)
    if clean.size == 0:
        raise ValueError("kcat candidate set contains no positive finite values")
    logs = np.log10(clean)
    return (
        float(10 ** median(logs.tolist())),
        float(10 ** np.quantile(logs, 0.10)),
        float(10 ** np.quantile(logs, 0.90)),
    )


class BrendaDatabase:
    """In-memory index of the versioned BRENDA snapshot shipped by GECKO."""

    def __init__(self, records: Iterable[BrendaRecord]):
        self.records = tuple(records)
        by_ec: dict[str, list[BrendaRecord]] = {}
        by_class: dict[str, list[BrendaRecord]] = {}
        for record in self.records:
            by_ec.setdefault(record.ec_number, []).append(record)
            top_class = record.ec_number.split(".", 1)[0]
            by_class.setdefault(top_class, []).append(record)
        self.by_ec = {key: tuple(value) for key, value in by_ec.items()}
        self.by_class = {key: tuple(value) for key, value in by_class.items()}

    @classmethod
    def from_gecko_file(cls, path: str | Path) -> "BrendaDatabase":
        records: list[BrendaRecord] = []
        with Path(path).open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    raise ValueError(f"Malformed BRENDA row {line_number}: {line!r}")
                try:
                    value = float(fields[3])
                except ValueError as exc:
                    raise ValueError(
                        f"Invalid kcat on BRENDA row {line_number}: {fields[3]!r}"
                    ) from exc
                if value <= 0 or not isfinite(value):
                    continue
                ec_number = fields[0].removeprefix("EC")
                records.append(
                    BrendaRecord(
                        ec_number=ec_number,
                        substrate=fields[1],
                        organism=fields[2],
                        value_s=value,
                        raw_flag=fields[4] if len(fields) > 4 else "",
                    )
                )
        return cls(records)

    def select(
        self,
        ec_numbers: Sequence[str],
        substrate_names: Sequence[str],
        *,
        default_value_s: float,
        default_lower_s: float,
        default_upper_s: float,
        default_category: str,
    ) -> KcatSelection:
        """Select by exact substrate, then eukaryotic exact EC, then exact EC.

        Candidate distributions are summarised on the log10 scale. Lower-grade
        candidates never replace a higher-grade match.
        """

        names = {normalise_name(name) for name in substrate_names if name}
        exact: list[BrendaRecord] = []
        for ec_number in dict.fromkeys(ec_numbers):
            exact.extend(self.by_ec.get(ec_number, ()))

        substrate_matches = [
            record
            for record in exact
            if normalise_name(record.substrate) in names
            and normalise_name(record.substrate)
        ]
        if substrate_matches:
            eukaryotic = [record for record in substrate_matches if record.is_eukaryote]
            chosen = eukaryotic or substrate_matches
            value, lower, upper = _log_summary([record.value_s for record in chosen])
            return KcatSelection(
                value,
                lower,
                upper,
                "brenda_exact_ec_substrate_eukaryote"
                if eukaryotic
                else "brenda_exact_ec_substrate_global",
                ";".join(dict.fromkeys(ec_numbers)),
                len(chosen),
                tuple(sorted({record.substrate for record in chosen})),
                "log10_median_with_10th_90th_percentiles",
            )

        eukaryotic = [record for record in exact if record.is_eukaryote]
        if eukaryotic:
            value, lower, upper = _log_summary(
                [record.value_s for record in eukaryotic]
            )
            return KcatSelection(
                value,
                lower,
                upper,
                "brenda_exact_ec_eukaryote",
                ";".join(dict.fromkeys(ec_numbers)),
                len(eukaryotic),
                (),
                "log10_median_with_10th_90th_percentiles",
            )

        if exact:
            value, lower, upper = _log_summary([record.value_s for record in exact])
            return KcatSelection(
                value,
                lower,
                upper,
                "brenda_exact_ec_global",
                ";".join(dict.fromkeys(ec_numbers)),
                len(exact),
                (),
                "log10_median_with_10th_90th_percentiles",
            )

        partial: list[BrendaRecord] = []
        partial_keys = [ec for ec in ec_numbers if "-" in ec]
        for partial_ec in partial_keys:
            prefix = partial_ec.split("-", 1)[0]
            partial.extend(
                record
                for record in self.records
                if record.ec_number.startswith(prefix)
            )
        if partial:
            value, lower, upper = _log_summary([record.value_s for record in partial])
            return KcatSelection(
                value,
                lower,
                upper,
                "brenda_partial_ec_global",
                ";".join(dict.fromkeys(ec_numbers)),
                len(partial),
                (),
                "log10_median_with_10th_90th_percentiles",
            )

        return KcatSelection(
            default_value_s,
            default_lower_s,
            default_upper_s,
            default_category,
            ";".join(dict.fromkeys(ec_numbers)),
            0,
            (),
            "explicit_provisional_default_interval",
        )
