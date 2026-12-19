"""Repeat the large-PM-error recovery experiment on the installed model set."""

import argparse
from time import monotonic

from banyan_sigma import calibrate_pm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--groups", nargs="+", default=["TWA", "BPMG", "PLE"])
    parser.add_argument("--stars", type=int, default=4096, help="draws per group per split")
    parser.add_argument("--samples", type=int, default=256, help="integration draws per component")
    parser.add_argument("--seed", type=int, default=3412)
    args = parser.parse_args()

    start = monotonic()
    cases = [
        (30, 20, -0.35, {}),
        (30, 20, -0.35, {"erv": 1.0}),
        (30, 20, -0.35, {"edist": 2.0}),
        (30, 20, -0.35, {"erv": 1.0, "eplx": 0.25}),
        (150, 100, 0.6, {}),
        (150, 100, 0.6, {"erv": 1.0, "edist": 2.0}),
        (1, 1, 0, {}),
        (1, 1, 0, {"erv": 1.0, "edist": 2.0}),
    ]
    for i, (ea, ed, rho, extra) in enumerate(cases, 1):
        print(f"\n[{i}/{len(cases)}] PM errors ({ea}, {ed}) mas/yr, rho={rho}, {extra}", flush=True)
        result = calibrate_pm(
            args.groups,
            epmra=ea,
            epmdec=ed,
            pm_corr=rho,
            **extra,
            samples=args.samples,
            seed=args.seed,
            n_calibration=args.stars,
            n_validation=args.stars,
            scope="global",
        )
        print(result.report.to_string(float_format=lambda value: f"{value:.5f}"))
        print(
            f"YA_PROB >= 0.90 recovered {result.heldout_tpr:.2%} of "
            f"{result.report.n_validation.sum():,} held-out members. "
            f"FIELD false positives {result.ya_field_fpr:.3%} of "
            f"{result.report.n_field.iat[0]:,}. Elapsed {monotonic() - start:.1f} s",
            flush=True,
        )


if __name__ == "__main__":
    main()
