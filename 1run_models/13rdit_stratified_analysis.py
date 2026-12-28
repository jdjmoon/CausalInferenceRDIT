"""Run separate RDiT models in each of the two groups of eight baseline variables."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from rdrobust import rdrobust


REPO_ROOT = Path(__file__).resolve().parents[1]
DRUGS = ("A10BA", "A02BC", "C10AA")
COVARIATES = ("age", "gender", "center", "PC1", "PC2", "bmi", "waist_hip_ratio")
RUNNING_VARIABLE = "tmp_tte"
BWSELECT = "mserd"
KERNEL = "uniform"

# Each mask is applied independently to the full input for a drug.
STRATA = {
    "age": (("<=55", lambda s: s.le(55)), (">55", lambda s: s.gt(55))),
    "gender": (("0", lambda s: s.eq(0)), ("1", lambda s: s.eq(1))),
    "bmi": (("<30", lambda s: s.lt(30)), (">=30", lambda s: s.ge(30))),
    "tdi": (("<0", lambda s: s.lt(0)), (">=0", lambda s: s.ge(0))),
    "current_smk": (("0", lambda s: s.eq(0)), ("1", lambda s: s.eq(1))),
    "baseline_T2D": (("0", lambda s: s.eq(0)), ("1", lambda s: s.eq(1))),
    "htn": (("0", lambda s: s.eq(0)), ("1", lambda s: s.eq(1))),
    "baseline_hyperlipidemia": (("0", lambda s: s.eq(0)), ("1", lambda s: s.eq(1))),
}

RESULT_COLUMNS = [
    "Coeff", "Std. Err.", "t-stat.", "P>|t|", "CI Lower", "CI Upper",
    "kernel", "Omics", "types", "covariates", "n", "n1", "n2", "bandwidth",
    "stratifier", "subgroup", "status", "error",
]

def run_drug(input_path, output_path):
    data = pd.read_csv(input_path, low_memory=False)
    data = data.drop(columns="Unnamed: 0", errors="ignore")
    required = {"event_dt", RUNNING_VARIABLE, *COVARIATES, *STRATA}
    missing = sorted(required.difference(data.columns))
    if missing:
        raise ValueError(f"{input_path}: missing columns: {', '.join(missing)}")

    # Use the original biomarker column block, excluding known metadata.
    outcomes = [
        column for column in data.columns[1:data.columns.get_loc("event_dt")]
        if column not in required and column != "eid"
    ]
    if not outcomes:
        raise ValueError(f"{input_path}: no biomarker columns found before event_dt")

    results = []
    for stratifier, groups in STRATA.items():
        values = pd.to_numeric(data[stratifier], errors="raise")
        for subgroup, mask in groups:
            subset = data.loc[mask(values) & np.isfinite(values)]
            print(f"{input_path.stem} | {stratifier} {subgroup} | n={len(subset)}", flush=True)

            for outcome in outcomes:
                metadata = {
                    "Omics": outcome, "kernel": KERNEL, "bandwidth": BWSELECT,
                    "stratifier": stratifier, "subgroup": subgroup,
                }
                try:
                    model = subset[[outcome, RUNNING_VARIABLE, *COVARIATES]].astype(float)
                    model = model.loc[np.isfinite(model).all(axis=1)]
                    # Gender is constant in gender strata. Age and BMI can still vary.
                    adjustment = [
                        column for column in COVARIATES if model[column].nunique() > 1
                    ]
                    x = model[RUNNING_VARIABLE]
                    n_left = int(x.lt(0).sum())
                    n_right = int(x.ge(0).sum())
                    metadata.update(
                        covariates="+".join(adjustment),
                        n=n_left + n_right, n1=n_left, n2=n_right,
                    )
                    if min(x[x < 0].nunique(), x[x >= 0].nunique()) < 3:
                        raise ValueError(
                            "Need at least three distinct running-variable values on each side of zero"
                        )

                    estimate = rdrobust(
                        y=model[outcome],
                        x=x,
                        covs=model[adjustment] if adjustment else None,
                        bwselect=BWSELECT,
                        kernel=KERNEL,
                    )
                    result = pd.concat(
                        [estimate.coef, estimate.se, estimate.t, estimate.pv, estimate.ci],
                        axis=1,
                    ).rename_axis("types").reset_index()
                    result = result.assign(
                        **metadata, status="ok", error="",
                    )
                    result["kernel"] = estimate.kernel
                    result[["n", "n1", "n2"]] = [sum(estimate.N), *estimate.N]
                    results.append(result)
                except (ValueError, TypeError, np.linalg.LinAlgError, ArithmeticError, IndexError) as error:
                    failure = {**metadata, "status": "failed", "error": str(error)}
                    results.append(pd.DataFrame([failure]))

    result = pd.concat(results, ignore_index=True).reindex(columns=RESULT_COLUMNS)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, index=False)
    failures = int(result["status"].eq("failed").sum())
    total = sum(map(len, STRATA.values())) * len(outcomes)
    print(f"{output_path} | successful fits={total - failures}/{total}", flush=True)
    return total - failures

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=REPO_ROOT / "data/processed_data/DATA_B")
    parser.add_argument("--output-dir", type=Path, default=REPO_ROOT / "result/RDiT_Result")
    parser.add_argument("--drugs", nargs="+", default=DRUGS)
    args = parser.parse_args()

    successful_fits = 0
    for drug in args.drugs:
        name = f"{drug}_3y"
        successful_fits += run_drug(
            args.data_dir / f"{name}.csv",
            args.output_dir / f"{name}_stratified_w_covariate_B.csv",
        )
    if successful_fits == 0:
        raise SystemExit("No models were fitted successfully. See the error column in the output CSVs.")


if __name__ == "__main__":
    main()
