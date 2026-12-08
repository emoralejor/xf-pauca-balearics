"""Reading and classifying the official Balearic survey records.

The input is the surveillance extraction (one row per plant sample) with, at
minimum: UTM X, UTM Y, host species, sample code, sampling date and the
laboratory results (qPCR screening result and subspecies / ST typing).

Column names in the official file are not stable between extractions, so they
are resolved case- and accent-insensitively from the aliases below. Override
them from the command line with --col X=name if an extraction differs.
"""
from __future__ import annotations

import re
import unicodedata
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import config as cfg

# --------------------------------------------------------------------------
# Column resolution
# --------------------------------------------------------------------------
COLUMN_ALIASES = {
    "x": ["x", "utm x", "coord x", "x utm", "utmx", "este", "easting"],
    "y": ["y", "utm y", "coord y", "y utm", "utmy", "norte", "northing"],
    "code": ["codi", "codigo", "code", "sample code", "codi mostra",
             "codigo muestra", "num mostra", "referencia"],
    "date": ["data", "fecha", "date", "data mostreig", "fecha muestreo"],
    "host": ["especie", "especie vegetal", "host", "hoste", "planta"],
    "municipality": ["municipi", "municipio", "municipality", "tm"],
    "island": ["illa", "isla", "island"],
    "result": ["resultat", "resultado", "result", "resultat final",
               "resultado final", "final result", "pcr", "qpcr"],
    "subspecies": ["subspecie", "subespecie", "subsp", "subspecies",
                   "tipificacio", "tipificacion", "typing", "st"],
}


def _norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", str(s))
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = re.sub(r"[^a-z0-9 ]+", " ", s.lower())
    return re.sub(r"\s+", " ", s).strip()


def resolve_columns(df: pd.DataFrame, overrides: dict | None = None) -> dict:
    """Map logical names -> actual column names of the extraction."""
    overrides = overrides or {}
    norm_cols = {_norm(c): c for c in df.columns}
    out = {}
    for key, aliases in COLUMN_ALIASES.items():
        if key in overrides:
            out[key] = overrides[key]
            continue
        hit = None
        for alias in aliases:
            if alias in norm_cols:
                hit = norm_cols[alias]
                break
        if hit is None:  # fall back to a prefix match
            for ncol, col in norm_cols.items():
                if any(ncol.startswith(a) for a in aliases):
                    hit = col
                    break
        if hit is not None:
            out[key] = hit
    missing = {"x", "y", "result"} - set(out)
    if missing:
        raise KeyError(
            f"Could not resolve column(s) {sorted(missing)} in {list(df.columns)}. "
            "Pass them explicitly with --col."
        )
    return out


# --------------------------------------------------------------------------
# Classification
# --------------------------------------------------------------------------
POSITIVE_TOKENS = ("positiu", "positivo", "positive", "pos", "detect")
NEGATIVE_TOKENS = ("negatiu", "negativo", "negative", "neg", "no detect")


def _is_positive(v) -> bool | None:
    s = _norm(v)
    if not s or s in {"nan", "na", "nd"}:
        return None
    if any(t in s for t in NEGATIVE_TOKENS):
        return False
    if any(t in s for t in POSITIVE_TOKENS):
        return True
    return None


def _taxon(v) -> set[str]:
    """Subspecies mentioned in a typing field."""
    s = _norm(v)
    found = set()
    for sub in ("pauca", "multiplex", "fastidiosa", "sandyi", "morus"):
        if sub in s:
            found.add(sub)
    return found


def year_from_code(code: str) -> float:
    """Survey year taken from the sequential sample code, e.g. 'XYL 0070/24'.

    Recorded sampling dates are unusable for 170 of the 241 ST53 positives
    (they share the placeholder 30 September 2024), so the year is read from
    the code instead.
    """
    s = str(code)
    m = re.search(r"/\s*(\d{2})(?!\d)", s)
    if m:
        yy = int(m.group(1))
        return 2000 + yy if yy < 80 else 1900 + yy
    m = re.search(r"(19|20)\d{2}", s)
    return float(m.group(0)) if m else np.nan


@dataclass
class SurveyData:
    """Tidy survey table with one row per sample."""
    df: pd.DataFrame            # columns: x, y, year, host, island, pauca, negative
    columns: dict

    @property
    def positives(self) -> pd.DataFrame:
        return self.df[self.df["pauca"]]

    @property
    def negatives(self) -> pd.DataFrame:
        return self.df[self.df["negative"]]

    def island(self, name: str) -> "SurveyData":
        key = _norm(name)
        sub = self.df[self.df["island"].map(_norm) == key]
        return SurveyData(sub.reset_index(drop=True), self.columns)

    def xy(self, which="all") -> np.ndarray:
        d = {"all": self.df, "pos": self.positives, "neg": self.negatives}[which]
        return d[["x", "y"]].to_numpy(float)


def load_survey(path: str | None = None,
                sheet: int | str = 0,
                overrides: dict | None = None,
                ibiza_positives_are_st80: bool = True) -> SurveyData:
    """Load the extraction and apply the classification rules of Section 2.1.

    Mallorca
      pauca-positive : typing reports pauca (alone or with multiplex) AND the
                       final result is positive.
      excluded       : pauca + multiplex with a negative final result (n = 2).
      negative       : negative final result, or positive to another subspecies.
      excluded       : untyped positives.

    Ibiza
      every positive is treated as subsp. pauca ST80 (all 153 typed isolates
      from the island were pauca; none belonged to another subspecies).
    """
    path = path or cfg.SURVEY_FILE
    raw = pd.read_excel(path, sheet_name=sheet)
    cols = resolve_columns(raw, overrides)

    df = pd.DataFrame({
        "x": pd.to_numeric(raw[cols["x"]], errors="coerce"),
        "y": pd.to_numeric(raw[cols["y"]], errors="coerce"),
    })
    df["code"] = raw[cols["code"]] if "code" in cols else ""
    df["host"] = raw[cols["host"]] if "host" in cols else ""
    df["island"] = raw[cols["island"]] if "island" in cols else ""
    df["municipality"] = raw[cols["municipality"]] if "municipality" in cols else ""
    df["year"] = df["code"].map(year_from_code)
    if df["year"].isna().all() and "date" in cols:
        df["year"] = pd.to_datetime(raw[cols["date"]], errors="coerce").dt.year

    res = raw[cols["result"]].map(_is_positive)
    typing = raw[cols["subspecies"]].map(_taxon) if "subspecies" in cols \
        else pd.Series([set()] * len(raw))

    is_pos = res.fillna(False).astype(bool)
    has_pauca = typing.map(lambda t: "pauca" in t)
    has_other = typing.map(lambda t: bool(t - {"pauca"}))
    untyped = typing.map(lambda t: len(t) == 0)

    island_norm = df["island"].map(_norm)
    is_ibiza = island_norm.str.contains("eivissa|ibiza", regex=True, na=False)

    pauca = (is_pos & has_pauca)
    if ibiza_positives_are_st80:
        pauca = pauca | (is_pos & is_ibiza)

    negative = (res == False) | (is_pos & has_other & ~has_pauca)
    # pauca+multiplex with a negative final result belongs to neither class
    excluded = (~is_pos & has_pauca) | (is_pos & untyped & ~is_ibiza)

    df["pauca"] = pauca.to_numpy()
    df["negative"] = (negative & ~pauca & ~excluded).to_numpy()
    df["excluded"] = excluded.to_numpy()

    df = df.dropna(subset=["x", "y"]).reset_index(drop=True)
    return SurveyData(df, cols)
