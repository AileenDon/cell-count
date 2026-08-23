from __future__ import annotations
import sqlite3
from pathlib import Path
import plotly.express as px
import streamlit as st

from analysis import (
    DB_PATH,
    POPULATION_ORDER,
    baseline_breakdowns,
    get_melanoma_miraclib_pbmc_summary,
    get_part2_table,
    response_statistics,
)
from load_data import load_data

st.set_page_config(
    page_title="Immune Cell Trial Analysis",
    layout="wide",
)


@st.cache_resource
def get_connection() -> sqlite3.Connection:

    if not Path(DB_PATH).exists():
        try:
            load_data()
        except Exception as exc:
            st.error(f"Could not initialize cell_count.db: {exc}")
            st.stop()

    return sqlite3.connect(
        DB_PATH,
        check_same_thread=False,
    )


conn = get_connection()

st.title("Immune Cell Population Analysis")
st.caption("Clinical trial analysis for cell-count.csv")

part2_tab, part3_tab, part4_tab = st.tabs(
    [
        "Part 2 · Data overview",
        "Part 3 · Response analysis",
        "Part 4 · Baseline subset",
    ]
)

with part2_tab:
    st.subheader("Relative frequency of each cell population")
    summary = get_part2_table(conn)

    st.dataframe(
        summary,
        use_container_width=True,
        hide_index=True,
        column_config={
            "percentage": st.column_config.NumberColumn(
                "percentage",
                format="%.2f%%",
            )
        },
    )

    st.download_button(
        "Download summary CSV",
        summary.to_csv(index=False).encode("utf-8"),
        file_name=("cell_population_relative_frequencies.csv"),
        mime="text/csv",
    )

with part3_tab:

    st.subheader("Miraclib response analysis in melanoma PBMC samples")

    st.write(
        "This analysis compares immune-cell relative "
        "frequencies between responders and non-responders "
        "among melanoma patients treated with miraclib. "
        "Only PBMC samples are included. For subjects with "
        "multiple samples, relative frequencies are averaged "
        "within each subject before group comparison."
    )

    filtered = get_melanoma_miraclib_pbmc_summary(conn)

    if filtered.empty:
        st.warning(
            "No melanoma + miraclib + PBMC samples " "with yes/no response were found."
        )
    else:
        subject_level, stats = response_statistics(conn)

        fig = px.box(
            subject_level,
            x="population",
            y="mean_percentage",
            color="response_group",
            points="all",
            category_orders={
                "population": POPULATION_ORDER,
                "response_group": [
                    "Non-responder",
                    "Responder",
                ],
            },
            labels={
                "population": "Immune cell population",
                "mean_percentage": "Mean relative frequency (%)",
                "response_group": "Response",
            },
            title=("Immune-cell relative frequencies: " "responders vs non-responders"),
        )

        st.plotly_chart(
            fig,
            use_container_width=True,
        )

        st.markdown("#### Statistical results")

        st.caption(
            "A two-sided Mann–Whitney U test is performed "
            "for each immune-cell population. "
            "Benjamini–Hochberg FDR correction is applied "
            "across the five comparisons."
        )

        display_stats = stats.copy()

        numeric_cols = [
            "responder_median_pct",
            "nonresponder_median_pct",
            "median_difference_pct_points",
            "mann_whitney_u",
            "p_value",
            "q_value_bh",
            "rank_biserial_correlation",
        ]

        for col in numeric_cols:
            if col in display_stats.columns:
                display_stats[col] = display_stats[col].round(4)

        if "significant_fdr_0_05" in display_stats.columns:

            display_stats["significant_fdr_0_05"] = display_stats[
                "significant_fdr_0_05"
            ].map(
                {
                    True: "Yes",
                    False: "No",
                }
            )

        display_stats = display_stats.rename(
            columns={
                "population": "Population",
                "n_responder_subjects": "Responder subjects",
                "n_nonresponder_subjects": "Non-responder subjects",
                "responder_median_pct": "Responder median (%)",
                "nonresponder_median_pct": "Non-responder median (%)",
                "median_difference_pct_points": "Median difference (pp)",
                "mann_whitney_u": "Mann–Whitney U",
                "p_value": "p-value",
                "rank_biserial_correlation": "Rank-biserial correlation",
                "q_value_bh": "FDR q-value",
                "significant_fdr_0_05": "Significant (q < 0.05)",
            }
        )

        st.dataframe(
            display_stats,
            use_container_width=True,
            hide_index=True,
        )

        significant = stats.loc[stats["significant_fdr_0_05"]]

        if significant.empty:
            st.info(
                "No immune-cell population shows a "
                "statistically significant difference "
                "between responders and non-responders "
                "after FDR correction (q < 0.05)."
            )

        else:
            names = ", ".join(significant["population"].tolist())
            st.success("Significant after FDR correction " f"(q < 0.05): {names}")


with part4_tab:

    st.subheader("Baseline melanoma PBMC samples treated with miraclib")

    st.write(
        "This subset includes melanoma PBMC samples "
        "from patients treated with miraclib where "
        "time_from_treatment_start = 0."
    )

    results = baseline_breakdowns(conn)
    baseline = results["baseline_samples"]

    if baseline.empty:
        st.warning("No baseline melanoma + miraclib + PBMC " "samples were found.")

    else:
        st.markdown("#### Baseline samples")

        st.dataframe(
            baseline,
            use_container_width=True,
            hide_index=True,
        )

        st.markdown("#### Required baseline breakdowns")

        left, middle, right = st.columns(3)

        with left:
            st.markdown("##### Samples by project")
            st.dataframe(
                results["by_project"],
                use_container_width=True,
                hide_index=True,
            )

        with middle:
            st.markdown("##### Subjects by response")
            st.dataframe(
                results["by_response"],
                use_container_width=True,
                hide_index=True,
            )

        with right:
            st.markdown("##### Subjects by sex")
            st.dataframe(
                results["by_sex"],
                use_container_width=True,
                hide_index=True,
            )
