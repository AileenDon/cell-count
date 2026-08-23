from __future__ import annotations
import sqlite3
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_count.db"

POPULATIONS = [
    "b_cell",
    "cd8_t_cell",
    "cd4_t_cell",
    "nk_cell",
    "monocyte",
]

REQUIRED_COLUMNS = {
    "project",
    "subject",
    "condition",
    "age",
    "sex",
    "treatment",
    "response",
    "sample",
    "sample_type",
    "time_from_treatment_start",
    *POPULATIONS,
}


SCHEMA = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS samples (
    sample_id TEXT PRIMARY KEY,
    project TEXT NOT NULL,
    subject_id TEXT NOT NULL,
    condition TEXT NOT NULL,

    age INTEGER,

    sex TEXT,
    treatment TEXT,
    response TEXT,
    sample_type TEXT,

    time_from_treatment_start REAL
);

CREATE TABLE IF NOT EXISTS populations (
    population_id INTEGER PRIMARY KEY,

    population_name TEXT NOT NULL UNIQUE
);

CREATE TABLE IF NOT EXISTS cell_counts (
    sample_id TEXT NOT NULL,
    population_id INTEGER NOT NULL,
    cell_count INTEGER NOT NULL CHECK (cell_count >= 0),

    PRIMARY KEY (sample_id, population_id),

    FOREIGN KEY (sample_id)
        REFERENCES samples(sample_id)
        ON DELETE CASCADE,

    FOREIGN KEY (population_id)
        REFERENCES populations(population_id)
);

CREATE INDEX IF NOT EXISTS idx_samples_analysis
ON samples(
    condition,
    treatment,
    sample_type,
    response,
    time_from_treatment_start
);

CREATE INDEX IF NOT EXISTS idx_samples_subject
ON samples(subject_id);
"""


def validate_input(df: pd.DataFrame) -> None:
    missing = REQUIRED_COLUMNS.difference(df.columns)

    if missing:
        raise ValueError(
            f"cell-count.csv is missing required columns: {sorted(missing)}"
        )

    if df["sample"].isna().any():
        raise ValueError("The sample column contains missing values.")

    if df["sample"].duplicated().any():
        duplicates = df.loc[df["sample"].duplicated(), "sample"].tolist()
        raise ValueError(f"Duplicate sample IDs found: {duplicates[:10]}")

    for population in POPULATIONS:
        df[population] = pd.to_numeric(
            df[population],
            errors="raise",
        )

    if df[POPULATIONS].isna().any().any():
        raise ValueError("Cell-count columns contain missing values.")

    if (df[POPULATIONS] < 0).any().any():
        raise ValueError("Cell counts must be non-negative.")


def initialize_database(conn: sqlite3.Connection) -> None:
    conn.executescript(SCHEMA)

    conn.execute("DELETE FROM cell_counts")
    conn.execute("DELETE FROM populations")
    conn.execute("DELETE FROM samples")


def load_data() -> None:

    if not CSV_PATH.exists():
        raise FileNotFoundError(
            f"Expected input file at {CSV_PATH}. "
            "Place cell-count.csv in the repository root."
        )

    df = pd.read_csv(CSV_PATH)
    validate_input(df)

    with sqlite3.connect(DB_PATH) as conn:
        initialize_database(conn)
        conn.executemany(
            """
            INSERT INTO populations(population_name)
            VALUES (?)
            """,
            [(population,) for population in POPULATIONS],
        )

        sample_rows = []

        for _, row in df.iterrows():

            sample_rows.append(
                (
                    str(row["sample"]),
                    str(row["project"]),
                    str(row["subject"]),
                    str(row["condition"]),
                    int(row["age"]) if pd.notna(row["age"]) else None,
                    str(row["sex"]) if pd.notna(row["sex"]) else None,
                    str(row["treatment"]) if pd.notna(row["treatment"]) else None,
                    str(row["response"]) if pd.notna(row["response"]) else None,
                    str(row["sample_type"]) if pd.notna(row["sample_type"]) else None,
                    (
                        float(row["time_from_treatment_start"])
                        if pd.notna(row["time_from_treatment_start"])
                        else None
                    ),
                )
            )

        conn.executemany(
            """
            INSERT INTO samples(
                sample_id,
                project,
                subject_id,
                condition,
                age,
                sex,
                treatment,
                response,
                sample_type,
                time_from_treatment_start
            )
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            sample_rows,
        )

        population_ids = dict(conn.execute("""
                SELECT
                    population_name,
                    population_id
                FROM populations
                """).fetchall())

        count_rows = []

        for _, row in df.iterrows():
            sample_id = str(row["sample"])

            for population in POPULATIONS:
                count_rows.append(
                    (
                        sample_id,
                        population_ids[population],
                        int(row[population]),
                    )
                )

        conn.executemany(
            """
            INSERT INTO cell_counts(
                sample_id,
                population_id,
                cell_count
            )
            VALUES (?, ?, ?)
            """,
            count_rows,
        )

        conn.commit()

    print(f"Loaded {len(df):,} samples " f"into {DB_PATH.name}")

    print(f"Loaded {len(count_rows):,} " "sample/population cell-count rows")


if __name__ == "__main__":
    load_data()
