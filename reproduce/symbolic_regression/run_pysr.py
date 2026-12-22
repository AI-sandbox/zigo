"""Symbolic regression with PySR on sample.npz: 4,000 simulated profiles, 1,000 per view and sex.

The expression is the logit of P(male) as a function of x0, x1, x2 (hom-ref, het, hom-alt), fitted with the
logistic loss. Writes front.csv in the working folder; pysr_front.csv is the front of the paper. The search is not
deterministic (it runs in parallel).
Usage: python symbolic_regression/run_pysr.py
"""
import os
from pathlib import Path

import numpy as np
from pysr import PySRRegressor

OUT = Path(os.environ["ZIGO_WORK"]) / "symbolic_regression"


def main():
    d = np.load(Path(__file__).with_name("sample.npz"))
    X, male = d["X"], d["male"].astype(np.float64)
    OUT.mkdir(parents=True, exist_ok=True)
    model = PySRRegressor(
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["log", "exp", "square", "sqrt"],
        elementwise_loss="loss(prediction, target) = log(1 + exp(-(2 * target - 1) * prediction))",
        maxsize=20,
        niterations=200,
        populations=48,
        procs=32,
        random_state=2003,
        deterministic=False,
        output_directory=str(OUT / "runs"),
        progress=False,
        verbosity=0,
    )
    model.fit(X, male, variable_names=["x0", "x1", "x2"])
    front = model.equations_
    front[["complexity", "loss", "equation"]].to_csv(OUT / "front.csv", index=False)
    print(front[["complexity", "loss", "equation"]].to_string(index=False))


if __name__ == "__main__":
    main()
