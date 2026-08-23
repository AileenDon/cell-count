from __future__ import annotations
import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent
DB_PATH = ROOT / "cell_count.db"

POPULATION_ORDER = [
    "b_cell",
    "cd8_t_cell",
    "cd4_t_cell",
    "nk_cell",
    "monocyte",
]


def get_summary_table(conn: sqlite3.Connection) -> pd.DataFrame:
    query = """
    WITH counts AS (
        SELECT
            s.sample_id AS sample,
            s.project,
            s.subject_id AS subject,
            s.condition,
            s.age,
            s.sex,
            s.treatment,
            s.response,
            s.sample_type,
            s.time_from_treatment_start,

            p.population_name
                AS population,

            cc.cell_count
                AS count,

            SUM(
                cc.cell_count
            ) OVER (
                PARTITION BY s.sample_id
            ) AS total_count

        FROM samples s

        JOIN cell_counts cc
            ON cc.sample_id =
               s.sample_id

        JOIN populations p
            ON p.population_id =
               cc.population_id
    )

    SELECT
        sample,
        project,
        subject,
        condition,
        age,
        sex,
        treatment,
        response,
        sample_type,
        time_from_treatment_start,
        total_count,
        population,
        count,

        CASE
            WHEN total_count = 0
            THEN NULL

            ELSE
                100.0
                * count
                / total_count
        END AS percentage

    FROM counts
    ORDER BY
        sample,
        population;
    """

    return pd.read_sql_query(
        query,
        conn,
    )


# part 2
def get_part2_table(conn: sqlite3.Connection) -> pd.DataFrame:
    summary = get_summary_table(conn)
    return summary[
        [
            "sample",
            "total_count",
            "population",
            "count",
            "percentage",
        ]
    ]


# part 3
def get_melanoma_miraclib_pbmc_summary(
    conn: sqlite3.Connection,
) -> pd.DataFrame:
    """
    condition = melanoma
    treatment = miraclib
    sample_type = PBMC
    response = yes/no
    """

    df = get_summary_table(conn)

    condition = df["condition"].astype("string").str.strip().str.casefold()
    treatment = df["treatment"].astype("string").str.strip().str.casefold()
    sample_type = df["sample_type"].astype("string").str.strip().str.casefold()
    response = df["response"].astype("string").str.strip().str.casefold()

    mask = (
        condition.eq("melanoma")
        & treatment.eq("miraclib")
        & sample_type.eq("pbmc")
        & response.isin(
            [
                "yes",
                "no",
            ]
        )
    )

    out = df.loc[mask].copy()
    normalized_response = out["response"].astype("string").str.strip().str.casefold()

    out["response_group"] = normalized_response.map(
        {
            "yes": "Responder",
            "no": "Non-responder",
        }
    )

    return out


def benjamini_hochberg(p_values: list[float]) -> np.ndarray:

    p = np.asarray(
        p_values,
        dtype=float,
    )

    q = np.full_like(
        p,
        np.nan,
        dtype=float,
    )

    valid = np.isfinite(p)

    if not valid.any():
        return q

    valid_p = p[valid]
    order = np.argsort(valid_p)
    ranked_p = valid_p[order]
    m = len(ranked_p)

    adjusted = (
        ranked_p
        * m
        / np.arange(
            1,
            m + 1,
        )
    )

    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]

    adjusted = np.clip(
        adjusted,
        0,
        1,
    )

    restored = np.empty_like(adjusted)

    restored[order] = adjusted

    q[valid] = restored

    return q


def response_statistics(
    conn: sqlite3.Connection,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
]:
    sample_level = get_melanoma_miraclib_pbmc_summary(conn)

    if sample_level.empty:

        empty_subject_level = pd.DataFrame(
            columns=[
                "subject",
                "response_group",
                "population",
                "mean_percentage",
            ]
        )

        return (
            empty_subject_level,
            pd.DataFrame(),
        )

    subject_level = (
        sample_level.groupby(
            [
                "subject",
                "response_group",
                "population",
            ],
            as_index=False,
            observed=True,
        )["percentage"]
        .mean()
        .rename(columns={"percentage": "mean_percentage"})
    )

    records = []

    for population in POPULATION_ORDER:
        pop = subject_level.loc[subject_level["population"] == population]

        responders = pop.loc[
            pop["response_group"] == "Responder",
            "mean_percentage",
        ].dropna()

        nonresponders = pop.loc[
            pop["response_group"] == "Non-responder",
            "mean_percentage",
        ].dropna()

        if len(responders) > 0 and len(nonresponders) > 0:

            test = mannwhitneyu(
                responders,
                nonresponders,
                alternative="two-sided",
                method="auto",
            )

            u_stat = float(test.statistic)
            p_value = float(test.pvalue)
            rank_biserial = 2 * u_stat / (len(responders) * len(nonresponders)) - 1

        else:
            u_stat = np.nan
            p_value = np.nan
            rank_biserial = np.nan

        responder_median = responders.median() if len(responders) else np.nan
        nonresponder_median = nonresponders.median() if len(nonresponders) else np.nan

        if np.isfinite(responder_median) and np.isfinite(nonresponder_median):
            median_difference = responder_median - nonresponder_median

        else:
            median_difference = np.nan

        records.append(
            {
                "population": population,
                "n_responder_subjects": len(responders),
                "n_nonresponder_subjects": len(nonresponders),
                "responder_median_pct": responder_median,
                "nonresponder_median_pct": nonresponder_median,
                "median_difference_pct_points": median_difference,
                "mann_whitney_u": u_stat,
                "p_value": p_value,
                "rank_biserial_correlation": rank_biserial,
            }
        )

    stats = pd.DataFrame(records)

    if not stats.empty:

        stats["q_value_bh"] = benjamini_hochberg(stats["p_value"].tolist())

        stats["significant_fdr_0_05"] = stats["q_value_bh"] < 0.05

        stats["population"] = pd.Categorical(
            stats["population"],
            categories=POPULATION_ORDER,
            ordered=True,
        )

        stats = stats.sort_values("population").reset_index(drop=True)

        stats["population"] = stats["population"].astype(str)

    return (
        subject_level,
        stats,
    )


# part 4
def baseline_melanoma_miraclib_pbmc(
    conn: sqlite3.Connection,
) -> pd.DataFrame:
    query = """
    SELECT
        sample_id AS sample,
        project,
        subject_id AS subject,
        condition,
        age,
        sex,
        treatment,
        response,
        sample_type,
        time_from_treatment_start

    FROM samples

    WHERE
        LOWER(
            TRIM(condition)
        ) = 'melanoma'

        AND LOWER(
            TRIM(treatment)
        ) = 'miraclib'

        AND LOWER(
            TRIM(sample_type)
        ) = 'pbmc'

        AND
            time_from_treatment_start = 0

    ORDER BY
        project,
        subject_id,
        sample_id;
    """

    return pd.read_sql_query(
        query,
        conn,
    )


def baseline_breakdowns(
    conn: sqlite3.Connection,
) -> dict[
    str,
    pd.DataFrame,
]:

    baseline = baseline_melanoma_miraclib_pbmc(conn)

    if baseline.empty:
        return {
            "baseline_samples": baseline,
            "by_project": pd.DataFrame(
                columns=[
                    "project",
                    "sample_count",
                ]
            ),
            "by_response": pd.DataFrame(
                columns=[
                    "response",
                    "subject_count",
                ]
            ),
            "by_sex": pd.DataFrame(
                columns=[
                    "sex",
                    "subject_count",
                ]
            ),
        }

    by_project = (
        baseline.groupby(
            "project",
            dropna=False,
        )
        .size()
        .rename("sample_count")
        .reset_index()
        .sort_values(
            [
                "sample_count",
                "project",
            ],
            ascending=[
                False,
                True,
            ],
        )
        .reset_index(drop=True)
    )

    subject_metadata = baseline[
        [
            "subject",
            "response",
            "sex",
        ]
    ].drop_duplicates(subset="subject")

    response_normalized = (
        subject_metadata["response"]
        .astype("string")
        .str.strip()
        .str.casefold()
        .map(
            {
                "yes": "Responder",
                "no": "Non-responder",
            }
        )
    )

    response_display = response_normalized.fillna(
        subject_metadata["response"].astype("string")
    )

    by_response = (
        subject_metadata.assign(response=response_display)
        .groupby(
            "response",
            dropna=False,
        )["subject"]
        .nunique()
        .rename("subject_count")
        .reset_index()
    )

    by_sex = (
        subject_metadata.groupby(
            "sex",
            dropna=False,
        )["subject"]
        .nunique()
        .rename("subject_count")
        .reset_index()
    )

    return {
        "baseline_samples": baseline,
        "by_project": by_project,
        "by_response": by_response,
        "by_sex": by_sex,
    }
