from __future__ import annotations
import sqlite3
from pathlib import Path
import plotly.express as px
from analysis import (
    DB_PATH,
    POPULATION_ORDER,
    baseline_breakdowns,
    get_part2_table,
    response_statistics,
)

ROOT = Path(__file__).resolve().parent
OUTPUT_DIR = ROOT / "outputs"


def main() -> None:

    if not Path(DB_PATH).exists():
        raise FileNotFoundError(
            "cell_count.db was not found. Run `python load_data.py` first."
        )

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    with sqlite3.connect(DB_PATH) as conn:
        # Part 2: Relative frequency table
        part2 = get_part2_table(conn)
        part2_path = OUTPUT_DIR / "part2_relative_frequencies.csv"
        part2.to_csv(part2_path, index=False)

        print(
            f"Part 2: wrote {len(part2):,} rows to " f"{part2_path.relative_to(ROOT)}"
        )

        # Part 3: Response analysis
        subject_level, stats = response_statistics(conn)

        subject_level_path = OUTPUT_DIR / "part3_subject_level.csv"
        stats_path = OUTPUT_DIR / "part3_statistics.csv"

        subject_level.to_csv(subject_level_path, index=False)
        stats.to_csv(stats_path, index=False)

        print(
            f"Part 3: wrote {len(subject_level):,} subject/population rows to "
            f"{subject_level_path.relative_to(ROOT)}"
        )
        print(
            f"Part 3: wrote {len(stats):,} statistical-result rows to "
            f"{stats_path.relative_to(ROOT)}"
        )

        # Part 3 required boxplot
        if subject_level.empty:
            print(
                "Part 3: no eligible melanoma + miraclib + PBMC response data "
                "were found; boxplot was not generated."
            )
        else:
            fig = px.box(
                subject_level,
                x="population",
                y="mean_percentage",
                color="response_group",
                points="all",
                category_orders={
                    "population": POPULATION_ORDER,
                    "response_group": ["Non-responder", "Responder"],
                },
                labels={
                    "population": "Immune cell population",
                    "mean_percentage": "Mean relative frequency (%)",
                    "response_group": "Response",
                },
                title=(
                    "Immune-cell relative frequencies: " "responders vs non-responders"
                ),
            )

            boxplot_path = OUTPUT_DIR / "part3_boxplot.html"
            fig.write_html(
                boxplot_path,
                include_plotlyjs="cdn",
                full_html=True,
            )

            print(
                "Part 3: wrote interactive boxplot to "
                f"{boxplot_path.relative_to(ROOT)}"
            )

        # Part 4: Baseline subset analysis
        baseline_results = baseline_breakdowns(conn)

        part4_outputs = {
            "part4_baseline_samples.csv": baseline_results["baseline_samples"],
            "part4_samples_by_project.csv": baseline_results["by_project"],
            "part4_subjects_by_response.csv": baseline_results["by_response"],
            "part4_subjects_by_sex.csv": baseline_results["by_sex"],
        }

        for filename, dataframe in part4_outputs.items():
            output_path = OUTPUT_DIR / filename
            dataframe.to_csv(output_path, index=False)

            print(
                f"Part 4: wrote {len(dataframe):,} rows to "
                f"{output_path.relative_to(ROOT)}"
            )

    print()
    print("Pipeline completed successfully.")
    print(f"Outputs are available in: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
