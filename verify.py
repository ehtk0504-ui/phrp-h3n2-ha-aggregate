"""Verify the included aggregate benchmark summaries without external inputs."""

from csv import DictReader
from hashlib import sha256
from math import isclose, isfinite
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parent


def check(condition, description):
    if not condition:
        raise ValueError(description)


def read_table(name):
    with (ROOT / "data" / f"{name}.csv").open(encoding="utf-8", newline="") as file:
        return list(DictReader(file))


def verify_hashes():
    manifest = ROOT / "MANIFEST.sha256"
    seen = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        relative = PurePosixPath(name)
        check(not relative.is_absolute() and ".." not in relative.parts and name not in seen,
              f"Invalid manifest path: {name}")
        path = (ROOT / name).resolve()
        check(ROOT in path.parents and path.is_file(), f"Missing package file: {name}")
        check(sha256(path.read_bytes()).hexdigest() == digest, f"Checksum mismatch: {name}")
        seen.add(name)
    check(bool(seen), "Empty manifest")
    return len(seen)


def check_interval(row, estimate, lower, upper):
    value, low, high = (float(row[column]) for column in (estimate, lower, upper))
    check(all(map(isfinite, (value, low, high))) and low <= value <= high,
          f"Invalid point estimate or interval: {row}")


def check_unit_values(rows, columns):
    for row in rows:
        for column in columns:
            value = float(row[column])
            check(isfinite(value) and -1 <= value <= 1, f"Outside correlation scale: {row}")


def verify_summaries():
    quadrants = read_table("figure1_quadrants")
    check([int(row["n_positions"]) for row in quadrants] == [183, 100, 100, 183],
          "Figure 1 category counts")
    historical = {row["metric"]: float(row["value"]) for row in read_table("historical_summary")}
    events = historical["Transitions analyzed"]
    check(historical["Historical change greater than control"] +
          historical["Historical change below control"] == events == 97, "Figure 2 transition counts")

    movement = read_table("figure2_movement")
    check(len(movement) == 10 and all(int(row["n_entries"]) == 20 * int(row["n_positions"]) == 9560
                                    for row in movement), "Figure 2 movement counts")
    traces = read_table("figure2_trajectory_medians")
    check([int(row["n_events"]) for row in traces] == [19, 48, 75, 75, 75], "Figure 2 offset counts")

    assays = read_table("figure3a_4b_assays")
    check([int(row["n"]) for row in assays] == [9234, 5472, 5635, 10754, 10754], "Table S2 counts")
    check([round(float(row["base_rho"]), 3) for row in assays] == [.469, .143, .080, .483, .314],
          "Table S2 model correlations")
    check([float(row["mean_replicate_pearson_r"]) for row in assays] == [.955, .740, .307, .727, .485],
          "Revised Figure 3a replicate correlations")
    for row in assays:
        check_interval(row, "base_rho", "base_ci_lower", "base_ci_upper")
        check_interval(row, "h3_rho", "h3_ci_lower", "h3_ci_upper")
    check_unit_values(assays, ("base_rho", "h3_rho", "mean_replicate_pearson_r"))

    backgrounds = read_table("figure3b_backgrounds")
    check([int(row["differences_from_hk68"]) for row in backgrounds] == [0, 40, 53, 61, 73, 78] and
          all(int(row["n_haplotypes"]) == 576 for row in backgrounds), "Table S1 counts")
    for row in backgrounds:
        check_interval(row, "base_rho", "ci_lower", "ci_upper")

    haplotypes = read_table("figure3c_haplotypes")
    check([int(row["median_n_per_background"]) for row in haplotypes] == [12, 58, 144, 193, 132, 36],
          "Revised Figure 3c sample sizes")
    paired = [float(row["median_paired_difference_rho"]) for row in haplotypes[1:]]
    check((round(min(paired), 3), round(max(paired), 3)) == (.068, .171),
          "Figure 3c median paired differences")
    epistasis = read_table("figure3d_4d_epistasis")
    eligible = {row["background"] for row in backgrounds if row["included_in_pairwise_epistasis"] == "True"}
    check({row["background"] for row in epistasis} == eligible and len(epistasis) == 4 and
          all(int(row["n"]) == 58 for row in epistasis), "Figures 3d and 4d cohorts")
    check_unit_values(epistasis, ("base_rho", "h3_rho_figure4d"))

    gaps = read_table("figure4a_historical_gap")
    estimates = {(row["model"], row["controls"]): float(row["mean_nats"]) for row in gaps}
    check(len(gaps) == 4 and {key: round(value, 3) for key, value in estimates.items()} == {
        ("Base 650M", "All controls"): .649,
        ("Base 650M", "Codon-accessible controls"): .562,
        ("H3-specialized 650M", "All controls"): 1.230,
        ("H3-specialized 650M", "Codon-accessible controls"): .916,
    }, "Revised Figure 4a means")
    for row in gaps:
        check_interval(row, "mean_nats", "ci_lower", "ci_upper")
        check(int(row["n"]) == events, "Same cohort for both Figure 4a control groups")
    contrast, = read_table("figure4a_paired_model_contrast")
    check_interval(contrast, "specialized_minus_base_nats", "ci_lower", "ci_upper")
    check((int(contrast["bootstrap_resamples"]), int(contrast["bootstrap_seed"])) == (4000, 1),
          "Figure 4a paired all-controls bootstrap metadata")
    expected_gap = estimates["H3-specialized 650M", "All controls"] - estimates["Base 650M", "All controls"]
    check(contrast["controls"] == "All controls" and int(contrast["n"]) == events and
          isclose(float(contrast["specialized_minus_base_nats"]), expected_gap, abs_tol=1e-6),
          "Figure 4a paired model contrast")

    strata = read_table("figure4c_cell_entry")
    stratum_counts = [int(row["n"]) for row in strata]
    check(stratum_counts == [6808, 2248, 120, 58] and
          sum(stratum_counts) == int(assays[0]["n"]) ==
          sum(int(row["n"]) for row in read_table("cell_entry_subgroups")), "Cell-entry subgroup counts")
    check_unit_values(strata, ("base_rho", "h3_rho"))


if __name__ == "__main__":
    count = verify_hashes()
    verify_summaries()
    print(f"Verified {count} file checksums and aggregate consistency checks.")
