"""The PyMC models of test-convert-pymc.R.

Run with a Python that has PyMC to write cases.json: for each model its
description (as the exporter gives it), the converted text, and PyMC's log
density at two points:

    python models.py cases.json
"""
import json
import os
import sys

import numpy as np
import pymc as pm
import pytensor.tensor as pt

SCHOOLS_Y = np.array([28.0, 8.0, -3.0, 7.0, -1.0, 1.0, 18.0, 12.0])
SCHOOLS_S = np.array([15.0, 10.0, 16.0, 11.0, 9.0, 11.0, 10.0, 18.0])


def schools():
    with pm.Model(coords={"school": range(8)}) as model:
        mu = pm.Normal("mu", 0, sigma=5)
        tau = pm.HalfCauchy("tau", 5)
        eta = pm.Normal("eta", 0, 1, dims="school")
        theta = pm.Deterministic("theta", mu + tau * eta, dims="school")
        pm.Deterministic("spread", theta.max() - theta.min())      # read by nothing: left out
        pm.Normal("y", theta, SCHOOLS_S, observed=SCHOOLS_Y)
    return model


def schools_centred():
    with pm.Model() as model:
        sigma = pm.Data("sigma", SCHOOLS_S)
        mu = pm.Normal("μ", 0, tau=0.04)
        tau = pm.HalfNormal("group sd", 5)
        theta = pm.Normal("theta", mu, tau, shape=8)
        pm.Normal("y", theta, sigma, observed=pm.Data("y_data", SCHOOLS_Y))
    return model


def regression():
    rng = np.random.default_rng(1)
    X, x, y = rng.normal(size=(7, 3)).round(2), rng.normal(size=7).round(2), rng.normal(size=7).round(2)
    with pm.Model() as model:
        x = pm.Data("x", x)
        alpha = pm.StudentT("alpha", 4, mu=0, sigma=10)
        beta = pm.Laplace("beta", 0, [1.0, 2.0, 3.0], shape=3)
        slope = pm.Normal("slope", 0, 2)
        lam = pm.Exponential("lam", 1 / 3)
        sigma = pm.Exponential("sigma", lam)
        mean = alpha + 2 * pm.math.dot(X, beta) - slope * (x - x.mean()) / x.std() + slope**2 / (1 + pm.math.exp(-alpha))
        pm.StudentT("y", nu=5, mu=mean, sigma=pm.math.sqrt(sigma), observed=y)
    return model


def counts():
    group = np.array([0, 1, 2, 2, 1, 0, 2])
    X = np.array([[1, 0.5], [1, -1], [1, 2], [1, 0.1], [1, 0.3], [1, -0.7], [1, 1.1]])
    exposure = np.array([1.0, 2.0, 1.5, 1.0, 3.0, 1.0, 2.0])
    with pm.Model() as model:
        g = pm.Data("group", group)
        a0 = pm.Normal("a0", 0, 1)
        sa = pm.HalfStudentT("sa", 3, 1)
        a = pm.Normal("a", a0, sa, shape=3)
        s = pm.Gamma("s", mu=2, sigma=1, shape=3)
        b = pm.Normal("b", 0, s[:2])
        phi = pm.Gamma("phi", 2, 0.1)
        eta = pm.Deterministic("eta", a[g] + X @ b)
        pm.Bernoulli("z", logit_p=eta, observed=[1, 0, 1, 1, 0, 0, 1])
        pm.Poisson("n", mu=exposure * pt.exp(eta), observed=[1, 0, 9, 2, 3, 0, 4])
        pm.NegativeBinomial("m", mu=pt.exp(a[g]), alpha=phi, observed=[1, 0, 3, 2, 1, 0, 6])
        pm.NegativeBinomial("k", n=phi, p=0.3, observed=[4, 2])
        pm.Binomial("r", n=[5, 6, 7], p=pm.math.invlogit(a), observed=[2, 6, 3])
        pm.Geometric("wait", p=pm.math.sigmoid(a0), observed=[1, 4, 2])
    return model


def distributions():
    with pm.Model() as model:
        ig = pm.InverseGamma("ig", 3, 2)
        be = pm.Beta("be", mu=0.3, nu=ig)
        ln = pm.LogNormal("ln", be, tau=4.0)
        ca = pm.Cauchy("ca", ln, 2)
        lo = pm.Logistic("lo", ca, ln)
        vm = pm.VonMises("vm", 0.5, 2)
        cs = pm.ChiSquared("cs", 3)
        wb = pm.Weibull("wb", 1.5, cs)
        un = pm.Uniform("un", -1, 2)
        tn = pm.TruncatedNormal("tn", un, wb, lower=0)
        tr = pm.Truncated("tr", pm.Normal.dist(0, 1), lower=-1, upper=1)
        hn = pm.HalfNormal("hn", tau=0.25)
        ga = pm.Gamma("ga", 2, 1 / hn)
        pm.Normal("y", lo + vm + tr, tn + ga, observed=1.5)
    return model


def indexing():
    rng = np.random.default_rng(2)
    with pm.Model() as model:
        a = pm.Normal("a", 0, 1, shape=6)
        i = pm.Normal("i", 0, 1)      # the name of a loop's index
        B = pt.outer(a[:3], a[3:]) + rng.normal(size=(3, 3)).round(2)
        g, h = np.array([0, 2, 1, 1]), np.array([2, 0, 2, 1])
        pm.Normal("y1", a[1:] - a[:-1], 1, observed=rng.normal(size=5).round(2))
        pm.Normal("y2", a[::-1] * a[-1], 1, observed=rng.normal(size=6).round(2))
        pm.Normal("y3", B[g, h] / -i, 1, observed=rng.normal(size=4).round(2))
        pm.Normal("y4", B[1] + B[:, 2] + B.T[0], 1, observed=rng.normal(size=3).round(2))
        pm.Normal("y5", pt.stack([a[0], i, a.sum(), pt.dot(a, a)]), 1, observed=rng.normal(size=4).round(2))
        pm.Normal("y6", pt.concatenate([a[:2], [0.0], -(-a[2:4])]), 1, observed=rng.normal(size=5).round(2))
        pm.Normal("y7", a[np.array([True, False, True, False, False, True])] - (i - a[0]), 1, observed=rng.normal(size=3).round(2))
        pm.Normal("y8", B.sum(axis=0) + B.mean(axis=1) - B.sum(), 1, observed=rng.normal(size=3).round(2))
        pm.Normal("y9", pt.dot(rng.normal(size=(2, 3)).round(2), a[:3] ** 2) * i, 1, observed=rng.normal(size=2).round(2))
        pm.Normal("y10", a.reshape((2, 3))[1] - (-2.0) ** 2 * i, 1, observed=rng.normal(size=3).round(2))
        pm.Normal("y11", a[g[:, None] + np.array([0, 1])][:, 1] + a[np.arange(1, 5)], 1, observed=rng.normal(size=4).round(2))
        pm.Normal("y12", pt.dot(rng.normal(size=(2, 2)).round(2), pt.dot(rng.normal(size=(2, 6)).round(2), a)), 1, observed=[0.5, -0.5])
    return model


def series():
    y = np.array([0.3, 0.5, -0.2, 0.1, 0.9])
    with pm.Model() as model:
        rho = pm.Uniform("rho", -1, 1)
        nu = pm.HalfNormal("nu", 1)
        first = pm.Normal("first", 0, 1, observed=y[0])
        level = [first]
        for t in range(1, 5):      # a Python loop: unrolled when the model is built
            level.append(rho * level[-1] + nu)
        pm.Normal("y", pt.stack(level[1:]), 0.5, observed=y[1:])
        x = pm.Normal("x", 0, 1, observed=y)
        pm.Normal("next", rho * x[:-1], nu, observed=y[1:])
    return model


def discrete():
    with pm.Model() as model:
        rate = pm.Gamma("rate", 2, 1)
        n = pm.Poisson("n", rate)
        pm.Binomial("y", n=n + 3, p=0.4, observed=2)
    return model


def arithmetic():
    with pm.Model() as model:
        a = pm.Normal("a", 0, 1)
        with pm.Model(name="part"):
            s = pm.HalfNormal("s", 1)
        b = pm.Normal("b", 0, 1, shape=(1,))      # a vector of one element, repeated below
        pm.Normal("y", -(-a) - (-1.5 * a) * -2 / -(a - 1) + (-a) ** 2 + 2 ** (-a) + a / (3 * a) / (a / 2), s, observed=1.0)
        pm.Normal("z", pt.maximum(a, 0) + pt.minimum(a, 0.5) * abs(a) - pt.log1p(a**2) + pt.expm1(b) + pt.gammaln(s),
                  1, shape=3, observed=[0.5, 1.0, 2.0])
        pm.Normal("w", pt.sin(a) * pt.cos(b) + pt.tanh(np.array([1.0, 2.0, 3.0]) * a), 1, observed=np.array([1.0, np.nan, 0.5]))
    return model


MODELS = [schools, schools_centred, regression, counts, distributions, indexing, series, discrete, arithmetic]


def points(model, seed=3):
    """Two points, in the variables' own values, and PyMC's log density there."""
    rng = np.random.default_rng(seed)
    density = model.compile_logp(jacobian=False)
    natural = model.compile_fn(model.unobserved_value_vars, on_unused_input="ignore")
    names = [v.name for v in model.unobserved_value_vars]
    free = [rv.name for rv in model.free_RVs]
    out = []
    for _ in range(2):
        start = {k: (v + rng.normal(size=np.shape(v), scale=0.4) if np.asarray(v).dtype.kind == "f" else v)
                 for k, v in model.initial_point().items()}
        start = {k: np.asarray(v) for k, v in start.items()}
        values = dict(zip(names, natural(start)))
        out.append({"parameters": {k: np.asarray(values[k]).tolist() for k in free}, "log_density": float(density(start))})
    return out


if __name__ == "__main__":
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../inst/python"))
    import ilike_pymc

    cases = {}
    for build in MODELS:
        model = build()
        description = json.loads(json.dumps(ilike_pymc.export_pymc_model(model)))
        text, notes = ilike_pymc.translate(json.loads(json.dumps(description)))
        file_names = ilike_pymc.translate_names(description)
        at = [{"parameters": {file_names[k]: v for k, v in p["parameters"].items()}, "log_density": p["log_density"]}
              for p in points(model)]
        cases[build.__name__] = {"text": text, "notes": notes, "points": at, "description": description}
    with open(sys.argv[1], "w", encoding="utf-8") as f:
        f.write("{\n" + ",\n".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in cases.items()) + "\n}\n")
