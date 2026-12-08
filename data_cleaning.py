"""
Day 8 — Cleaning a messy species-observation CSV
=================================================

Most of real data science is data wrangling (Wes McKinney, "Python for
Data Analysis") — and field biology data is famously messy: the same
species written four different ways, dates in three formats, counts
typed as words, duplicate rows from a double upload.

This script does both halves of the job:
  1. It CREATES a messy species-observation CSV (sample data, labelled
     as such), with the exact problems a real field notebook would have.
  2. It CLEANS that CSV with pandas and saves the tidy version,
     reporting how many rows each problem cost.

Run:
    python data_cleaning.py

Outputs:
    species_observations_raw.csv    (the messy input, as generated)
    species_observations_clean.csv  (the cleaned result)
"""

import re

import pandas as pd

RAW_FILE = "species_observations_raw.csv"
CLEAN_FILE = "species_observations_clean.csv"

# ---------------------------------------------------------------------------
# 1. Generate the messy data (sample data — made up for this exercise)
# ---------------------------------------------------------------------------

# The same 4 species, written the way tired field observers actually write
# them: scientific names, common names, abbreviations, typos of case/space.
MESSY_ROWS = [
    # date,        species,                count, location,      observer
    ("2026-03-01", "Passer domesticus",     12,    "Riverside",   "A. Roy"),
    ("01/03/2026", "passer domesticus",     8,     "riverside",   "a. roy"),   # duplicate of row 1, sloppy case
    ("2026-03-01", "House Sparrow",         12,    "Riverside",   "A. Roy"),   # same sighting, common name
    ("Mar 2 2026", "P. domesticus",         5,     "  Riverside", "A. Roy"),   # abbreviation + stray space
    ("2026-03-02", "Turdus merula",         3,     "Oak Wood",    "B. Das"),
    ("2026-03-02", "turdus merula",         None,  "Oak Wood",    "B. Das"),   # missing count
    ("03/03/2026", "Blackbird",             "four", "Oak Wood",   "B. Das"),   # count as a word
    ("2026-03-03", "Parus major",           7,     "Garden",      "C. Sen"),
    ("2026-03-03", "Great Tit",             7,     "Garden",      "C. Sen"),   # duplicate, common name
    ("2026-03-04", "Erithacus rubecula",    -2,    "Garden",      "C. Sen"),   # impossible count
    ("2026-03-04", "Robin",                 4,     "Garden",      "C. Sen"),
    ("2026-03-05", "Parus major",           "9 birds", "Meadow",  "D. Ali"),   # count with text
    ("2026-03-05", "Passer domesticus",     15,    None,          "D. Ali"),   # missing location
    ("2026-03-06", "Turdus merula",         6,     "Oak Wood",    "B. Das"),
    ("2026-03-06", "TURDUS MERULA",         6,     "oak wood",    "b. das"),   # duplicate, all caps
    ("2026-03-07", "Erithacus rubecula",    2,     "Meadow",      "D. Ali"),
    ("2026-03-07", "Parus major",           11,    "Meadow",      "D. Ali"),
    ("2026-03-08", "Passer domesticus",     20,    "Riverside",   "A. Roy"),
    ("08/03/2026", "House sparrow",         20,    "Riverside",   "A. Roy"),   # duplicate of row above
    ("2026-03-08", "Turdus merula",         1,     "Oak Wood",    "B. Das"),
]

SPECIES_MAP = {
    "passer domesticus": "Passer domesticus",
    "house sparrow": "Passer domesticus",
    "p. domesticus": "Passer domesticus",
    "turdus merula": "Turdus merula",
    "blackbird": "Turdus merula",
    "parus major": "Parus major",
    "great tit": "Parus major",
    "erithacus rubecula": "Erithacus rubecula",
    "robin": "Erithacus rubecula",
}


def generate_raw_csv() -> pd.DataFrame:
    df = pd.DataFrame(
        MESSY_ROWS,
        columns=["date", "species", "count", "location", "observer"],
    )
    df.to_csv(RAW_FILE, index=False)
    return df


# ---------------------------------------------------------------------------
# 2. Clean it
# ---------------------------------------------------------------------------

def clean_species(name: str) -> str:
    """Map any spelling of a species to its canonical scientific name."""
    key = name.strip().lower()
    return SPECIES_MAP.get(key, name.strip().title())


def clean_count(value) -> int | None:
    """Pull a number out of '9 birds' / 'four' / -2 / None.

    Returns None when no usable count exists (word counts we cannot parse
    are dropped, not guessed — guessing is how bad data survives).
    """
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    if isinstance(value, (int, float)):
        return int(value) if value >= 0 else None
    text = str(value).strip()
    match = re.search(r"\d+", text)
    return int(match.group()) if match else None


def clean(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    report = {"rows_in": len(df)}

    df = df.copy()

    # Species: one canonical name per bird.
    df["species"] = df["species"].astype(str).apply(clean_species)

    # Dates: three formats in, one format out. Unparseable dates are dropped.
    # format="mixed" matters: without it, pandas infers ONE format for the
    # whole column and silently turns the other formats into NaT.
    # dayfirst=True matters too: "01/03/2026" is 1 March here, not 3 January
    # — without it, pandas reads it month-first and the date is silently wrong.
    df["date"] = pd.to_datetime(df["date"], format="mixed", dayfirst=True,
                                errors="coerce")
    dropped_bad_dates = int(df["date"].isna().sum())
    df = df.dropna(subset=["date"])

    # Counts: extract numbers, drop missing / negative / word-only counts.
    df["count"] = df["count"].apply(clean_count)
    dropped_bad_counts = int(df["count"].isna().sum())
    df = df.dropna(subset=["count"])
    df["count"] = df["count"].astype(int)

    # Text fields: strip whitespace, normalise case.
    df["location"] = df["location"].fillna("Unknown")
    df["location"] = df["location"].astype(str).str.strip().str.title()
    df["observer"] = df["observer"].astype(str).str.strip().str.title()

    # Duplicates: same date + species + location counted twice is one sighting.
    before_dupes = len(df)
    df = df.drop_duplicates(subset=["date", "species", "location"], keep="first")
    dropped_dupes = before_dupes - len(df)

    df = df.sort_values(["date", "species"]).reset_index(drop=True)
    df["date"] = df["date"].dt.strftime("%Y-%m-%d")

    report.update(
        dropped_bad_dates=dropped_bad_dates,
        dropped_bad_counts=dropped_bad_counts,
        dropped_duplicates=dropped_dupes,
        rows_out=len(df),
    )
    return df, report


def main() -> None:
    raw = generate_raw_csv()
    print(f"Raw file written: {RAW_FILE} ({len(raw)} rows)")

    clean_df, report = clean(raw)
    clean_df.to_csv(CLEAN_FILE, index=False)

    print("\n--- Cleaning report ---")
    print(f"Rows in:                 {report['rows_in']}")
    print(f"Dropped (bad date):      {report['dropped_bad_dates']}")
    print(f"Dropped (bad count):     {report['dropped_bad_counts']}")
    print(f"Dropped (duplicates):    {report['dropped_duplicates']}")
    print(f"Rows out:                {report['rows_out']}")
    print(f"Rows kept:               {report['rows_out'] / report['rows_in']:.0%}")

    print("\n--- Clean data: total birds per species ---")
    print(clean_df.groupby("species")["count"].sum().to_string())
    print(f"\nClean file written: {CLEAN_FILE}")


if __name__ == "__main__":
    main()
