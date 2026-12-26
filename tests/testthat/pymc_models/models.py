"""The PyMC models of test-convert-pymc.R.

Run with a Python that has PyMC to write cases.json: for each model its
description (as the exporter gives it), the converted text, and PyMC's log
density at two points:

    python models.py cases.json
"""
import json
import math
import os
import re
import sys

import numpy as np
import pymc as pm
import pytensor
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


def matrices():
    rng = np.random.default_rng(4)
    group = np.array([0, 1, 2, 2, 1])
    X = rng.normal(size=(5, 2)).round(2)
    S = np.array([[1.0, 0.5], [0.5, 2.0]])
    with pm.Model() as model:
        S0 = pm.Data("S0", S)
        m = pm.MvNormal("m", 0, S0, shape=2)
        s = pm.HalfNormal("s", 1, shape=2)
        b = pm.MvNormal("b", m, chol=np.linalg.cholesky(S) * s[:, None], shape=(3, 2))      # one row for each group
        A = pm.Normal("A", m, s, shape=(3, 2))
        B = pm.Normal("B", 0, np.array([[1.0, 2.0], [3.0, 4.0]]), shape=(2, 2))
        eta = pm.Deterministic("eta", A[group] * X + b[group])
        nu = pm.Gamma("nu", 2, 0.1)
        pm.Normal("y1", eta.sum(axis=1), 1, observed=rng.normal(size=5).round(2))
        pm.Normal("y2", eta, s[0], observed=rng.normal(size=(5, 2)).round(2))
        pm.MvNormal("y3", b[group], S * s[1] ** 2, observed=rng.normal(size=(5, 2)).round(2))
        pm.MvNormal("y4", pt.dot(X, m) + 1, pt.eye(5) * s[0] ** 2 + pt.dot(X, X.T), observed=rng.normal(size=5).round(2))
        pm.MvStudentT("y5", nu, mu=pt.dot(X, B[0]) - pt.dot(X, B)[:, 1], scale=np.eye(5), observed=rng.normal(size=5).round(2))
        pm.MvNormal("y6", pt.dot(X, B), tau=pt.diag(s), observed=rng.normal(size=(5, 2)).round(2))
        pm.MvNormal("y7", pt.linalg.solve(pt.diag(s) + S, m), pt.dot(B, B.T) + S, observed=[0.5, -0.5])
        pm.MvNormal("y8", pt.dot(m, B) - m / 2, pt.linalg.inv(S0 * s[0]) + pt.diag(s) ** 2, observed=[0.1, 0.2])
        pm.MvNormal("y9", eta[0], pt.stack([pt.stack([s[0], 0.0]), pt.stack([0.0, s[1]])]), observed=[0.3, 0.1])
        pm.Normal("y10", pt.diag(pt.dot(B, B)) + pt.dot(B, B.T)[1] + B.T[0], 1, observed=[0.3, 0.1])
        pm.MvNormal("y11", pt.dot(X, B.T).T[1], np.eye(5), observed=rng.normal(size=5).round(2))
        pm.MvNormal("y12", eta[:, 0], np.eye(5) + 0.5, observed=rng.normal(size=5).round(2))
    return model


def categories():
    with pm.Model() as model:
        w = pm.Dirichlet("w", np.ones(3))
        P = pm.Dirichlet("P", np.array([[1.0, 2.0, 3.0], [3.0, 2.0, 1.0], [1.0, 1.0, 1.0]]))
        mu = pm.Normal("mu", 0, [1.0, 2.0, 3.0], shape=3)
        z = pm.Categorical("z", w, shape=5)
        on = pm.Bernoulli("on", 0.3)
        effect = pm.Normal("effect", 0, 1, shape=2)
        pm.Normal("y", mu[z] + effect[on] + 0.1 * z, 1, observed=[0.1, 0.4, -0.3, 2.0, 1.0])
        x = np.array([0, 2, 1, 1, 0])
        pm.Categorical("first", w, observed=x[0])
        pm.Categorical("x", P[x[:-1]], observed=x[1:])
        pm.Categorical("u", P[z], observed=[0, 1, 2, 2, 0])
        pm.Categorical("choice", logit_p=np.array([[1.0], [2.0]]) * mu, observed=[2, 0])
        pm.Multinomial("n", 6, w, observed=[1, 2, 3])
        pm.Multinomial("n2", np.array([4, 5]), pm.math.softmax(mu), observed=[[1, 0, 3], [2, 2, 1]])
        pm.Dirichlet("share", 2 * w + 1, observed=[[0.2, 0.3, 0.5], [0.1, 0.1, 0.8]])
    return model


def potentials():
    with pm.Model() as model:
        a = pm.Normal("a", 0, 1, shape=4)
        s = pm.HalfNormal("s", 1)
        A = pm.Normal("A", 0, 1, shape=(2, 3))
        difference = pm.Deterministic("difference", a[1:] - a[:-1])      # read only by a potential
        pm.Potential("smooth", -0.5 * s * difference**2)
        pm.Potential("centre", -10 * pt.sum(a) ** 2)
        pm.Potential("square", -(A**2) * s)
        pm.Normal("y", a, 1, observed=[0.5, 1.0, 2.0, 1.0])
    return model


def covariances():
    rng = np.random.default_rng(5)
    group = np.array([0, 1, 2, 2, 1, 0])
    with pm.Model() as model:
        b = pm.HalfNormal("b", 1)
        chol, corr, stds = pm.LKJCholeskyCov("chol", n=3, eta=1.5, sd_dist=pm.Exponential.dist(b))
        effects = pm.MvNormal("effects", 0, chol=chol, shape=(3, 3))
        pm.Normal("y1", effects[group, 1] + effects[group, 2] * corr[0, 1], stds[2], observed=rng.normal(size=6).round(2))
        pm.MvStudentT("y2", 5, mu=stds, scale=corr, observed=[0.5, -0.5, 1.0])
        # the form that is not centred, with PyMC's own names left out
        other, _, _ = pm.LKJCholeskyCov("other", n=3, eta=1, sd_dist=pm.Uniform.dist(0, 5, shape=3), store_in_trace=False)
        z = pm.Normal("z", 0, 1, shape=(3, 2))
        u = pm.Deterministic("u", pt.dot(other, z).T)
        pm.Normal("y3", u[np.array([0, 1, 1]), 2], 1, observed=[0.1, 0.2, 0.3])
        pm.Normal("y4", u, 1, observed=rng.normal(size=(2, 3)).round(2))
    return model


def switches():
    year = np.arange(1851, 1863)
    disasters = np.array([4, 5, 4, 0, 1, 4, 3, 4, 0, 6, 3, 1])
    with pm.Model() as model:
        point = pm.DiscreteUniform("point", lower=year.min(), upper=year.max())
        early, late = pm.Exponential("early", 1), pm.Exponential("late", 1)
        rate = pm.Deterministic("rate", pm.math.switch(point >= year, early, late))
        pm.Poisson("disasters", rate, observed=disasters)
        a, b = pm.Normal("a"), pm.Normal("b")
        z, n = pm.Bernoulli("z", 0.4), pm.DiscreteUniform("n", 0, 3)
        level = pm.Normal("level", 0, 1, shape=4)
        pm.Normal("y", pt.stack([
            pm.math.switch(z, a, b), pm.math.switch(n, a, 0.0), pm.math.switch((a > b) & (b < 1), 1.0, 2.0),
            pm.math.switch(pt.or_(a <= b, pt.eq(n, 2)), a, b), pm.math.switch(pt.neq(n, 1), 1.0, a), (a > 0) * b,
            pm.math.switch(a > 0, pt.log(a) / late, 1 / (1 + early)), level[n]]), 1, observed=np.arange(8.0) / 4)
        pm.Normal("x", pm.math.switch(np.array([True, False, True]), a, b), 1, observed=[0.0, 1.0, 2.0])
        pm.Potential("limit", pm.math.switch(a > -20, 0.0, -np.inf))      # a constraint
    return model


def mixtures():
    """Every distribution of one variable that a component may have, and the forms of the weights."""
    real, positive, counts = np.array([0.4, -1.2, 2.5]), np.array([0.7, 1.9, 0.2]), np.array([0, 3, 1])
    with pm.Model() as model:
        w = pm.Dirichlet("w", np.ones(3))
        p = pm.Beta("p", 2, 2)
        m = pm.Normal("m", 0, 2, shape=3)
        s = pm.HalfNormal("s", 1, shape=2)
        pm.NormalMixture("batch", w=w, mu=m, sigma=0.5, observed=real)
        pm.Mixture("real line", w=[0.3, 0.2, 0.1, 0.1, 0.3], observed=real, comp_dists=[
            pm.Normal.dist(m[0], s[0]), pm.StudentT.dist(4, mu=m[1], sigma=s[1]), pm.Cauchy.dist(m[2], 2),
            pm.Laplace.dist(m[0], s[1]), pm.Logistic.dist(-1, s[0])])
        pm.Mixture("above zero", w=pt.ones(8) / 8, observed=positive, comp_dists=[
            pm.LogNormal.dist(m[0], s[0]), pm.Exponential.dist(s[1]), pm.Gamma.dist(s[0], 2), pm.InverseGamma.dist(3, s[1]),
            pm.Weibull.dist(s[0], s[1]), pm.HalfNormal.dist(s[0]), pm.HalfCauchy.dist(s[1]), pm.HalfStudentT.dist(3, s[0])])
        pm.Mixture("bounded", w=pt.stack([p, 1 - p]), observed=np.array([0.3, 0.9, 0.5]),
                   comp_dists=[pm.Beta.dist(s[0], s[1]), pm.Uniform.dist(-s[0], 0.6)])
        pm.Mixture("signs", w=pt.stack([p, 1 - p]), observed=real, comp_dists=[pm.Exponential.dist(2), pm.Normal.dist(0, 1)])
        pm.Mixture("n", w=[0.2, 0.2, 0.3, 0.3], observed=counts, comp_dists=[
            pm.Poisson.dist(s[0]), pm.Binomial.dist(4, p), pm.NegativeBinomial.dist(mu=s[1], alpha=2), pm.Geometric.dist(p)])
        pm.Mixture("k", w=[0.1, 0.2, 0.7], observed=counts,      # (at 3 the first two have probability 0)
                   comp_dists=[pm.DiracDelta.dist(0), pm.DiracDelta.dist(1), pm.Poisson.dist(s[1])])
        pm.Mixture("yes", w=[0.5, 0.5], observed=np.array([1, 0]), comp_dists=pm.Bernoulli.dist(pt.stack([p, p**2]), shape=(2, 2)))
        pm.NormalMixture("pair", w=pt.stack([p, 1 - p]), mu=pt.stack([m[0], m[1]]), sigma=pt.stack([s[0], s[1]]), observed=real)
        pm.Mixture("waits", w=[0.3, 0.7], comp_dists=pm.Gamma.dist(2, s, shape=(3, 2)), observed=positive)
        # vectors: a row of the data has one component
        rows = np.array([[0.2, 1.1], [1.9, -0.4], [0.7, 0.3]])
        centre = pm.Normal("centre", 0, 1, shape=(2, 2))
        pm.Mixture("points", w=pt.stack([p, 1 - p]), observed=rows,
                   comp_dists=pm.MvNormal.dist(mu=centre, cov=pt.stack([pt.stack([s[0], 0.1]), pt.stack([0.1, s[1]])])))
        shares = np.array([[0.2, 0.3, 0.5], [0.6, 0.3, 0.1]])
        pm.Mixture("shares", w=[0.4, 0.6], comp_dists=pm.Dirichlet.dist(a=np.array([[1.0, 2, 3], [4, 2, 1]]) * s[0]), observed=shares)
        # weights and components of their own for each observation, and a matrix
        weights = pt.stack([pt.ones(3) * p, 1 - np.array([0.1, 0.5, 0.9]) * p - pt.ones(3) * p * np.array([0.9, 0.5, 0.1])], axis=-1)
        pm.Mixture("each", w=weights, comp_dists=pm.Normal.dist(m[:, None] * np.array([1.0, 2.0]), 1, shape=(3, 2)), observed=real)
        pm.NormalMixture("table", w=w, mu=m, sigma=1, observed=np.array([[0.1, 1.0], [2.0, -1.0]]))
        # a mixture as the distribution of parameters
        slab = pm.NormalMixture("slab", w=[0.8, 0.2], mu=0, sigma=np.array([0.1, 3.0]), shape=2)
        pm.Normal("y", slab, 1, observed=real[:2])
    return model


def zero_inflated():
    y = np.array([0, 2, 0, 1, 5])
    with pm.Model() as model:
        psi = pm.Beta("psi", 1, 1)
        mu = pm.Gamma("mu", 2, 1)
        pm.ZeroInflatedPoisson("a", psi=psi, mu=mu * np.arange(1, 6), observed=y)
        pm.ZeroInflatedBinomial("b", psi=psi, n=6, p=0.3, observed=y)
        pm.ZeroInflatedNegativeBinomial("c", psi=0.6, mu=mu, alpha=2, observed=y)
    return model


def patterns():
    """Values read through a pattern in data: a repeated vector, and matrices put in another shape."""
    rng = np.random.default_rng(5)
    x = np.round(rng.normal(size=(12, 1)), 2)
    row, column = np.array([0, 1, 2, 2, 1, 0, 1]), np.array([3, 0, 1, 2, 2, 1, 3])
    with pm.Model() as model:
        a = pm.Normal("a", 0, 1, shape=4)
        b = pm.Normal("b", 0, 1, shape=1)
        m = pm.Normal("m", 0, 1, shape=(3, 4))
        tiled = pm.Deterministic("tiled", pt.tile(a[None, :], (3, 1)))
        pm.Normal("y1", tiled[row, column], 1, observed=np.round(rng.normal(size=7), 2))
        pm.Normal("y2", (x * b).flatten(), 1, observed=np.round(rng.normal(size=12), 2))
        pm.Normal("y3", m.flatten(), 2, observed=np.round(rng.normal(size=12), 2))
        pm.Normal("y4", m.flatten().reshape((6, 2)), 3, observed=np.round(rng.normal(size=(6, 2)), 2))
        pm.Normal("y5", m.flatten()[2:9], 1.5, observed=np.round(rng.normal(size=7), 2))
    return model


def factors():
    """Cholesky factors of matrices that depend on parameters."""
    rng = np.random.default_rng(6)
    x = np.arange(11.0)
    square = np.round(-0.5 * (x[:, None] - x[None, :]) ** 2, 3)
    with pm.Model() as model:
        length = pm.Gamma("length", 25, 4)
        scale = pm.HalfNormal("scale", 2)
        z = pm.Normal("z", 0, 1, shape=11)
        cov = scale ** 2 * pt.exp(square / length ** 2) + pt.eye(11) * 1e-6
        L = pt.linalg.cholesky(cov)
        f = pm.Deterministic("f", L @ z)
        pm.Poisson("k", pt.exp(f), observed=rng.poisson(3, size=11))
        noise = pm.HalfNormal("noise", 1)
        total = pt.linalg.cholesky(cov + pt.diag(pt.full(11, noise)))
        pm.MvNormal("y", np.zeros(11), chol=total, observed=np.round(rng.normal(size=11), 2))
        # (small, with the factor itself read, and its transpose)
        s = pm.HalfNormal("s", 1, shape=3)
        r = pm.Uniform("r", 0, 0.9)
        small = pt.linalg.cholesky(pt.diag(s) @ (r + (1 - r) * pt.eye(3)) @ pt.diag(s))
        w = pm.Normal("w", 0, 1, shape=3)
        pm.Normal("v", small.T @ w, 1, observed=np.round(rng.normal(size=3), 2))
        pm.MvNormal("u", np.zeros(3), chol=small, observed=np.round(rng.normal(size=(4, 3)), 2))
        pm.Potential("volume", -pt.log(pt.diag(small)).sum())
    return model


def truncated():
    """Distributions cut at limits (pm.Truncated)."""
    rng = np.random.default_rng(7)
    with pm.Model() as model:
        s = pm.HalfNormal("s", 1)
        pm.Truncated("half_t", pm.StudentT.dist(nu=3, mu=0, sigma=36), lower=0)
        pm.Truncated("half_cauchy", pm.Cauchy.dist(0, s), lower=0, shape=2)
        pm.Truncated("half_laplace", pm.Laplace.dist(0, 2), lower=0)
        pm.Truncated("t_above", pm.StudentT.dist(nu=3, mu=1, sigma=2), lower=0.5)
        pm.Truncated("gamma_below", pm.Gamma.dist(2, 1), upper=5)
        pm.Truncated("between", pm.Logistic.dist(np.array([0.0, 1.0, 2.0]), 1), lower=-1, upper=np.array([2.0, 3.0, 4.0]))
        pm.Truncated("counts", pm.Poisson.dist(2.5), lower=1, observed=rng.poisson(3, size=9) + 1)
        pm.Truncated("values", pm.StudentT.dist(nu=4, mu=0, sigma=1), lower=-1, upper=2, observed=np.round(rng.uniform(-1, 2, size=5), 2))
    return model


def log_densities():
    """Densities of distributions with random parameters in a term (pm.logp), whose checks of the parameters are kept."""
    rng = np.random.default_rng(8)
    y = np.round(rng.normal(size=6), 2)
    with pm.Model() as model:
        p = pm.Uniform("p", 0, 1)
        s = pm.HalfNormal("s", 1)
        free = pm.Normal("free", 2, 0.5)
        several = pm.Normal("several", 3, 0.5, shape=6)
        x = pm.Normal("x", 0, 1)
        pm.Potential("normal", pm.logp(pm.Normal.dist(x, s), y))
        pm.Potential("checked", pm.logp(pm.Normal.dist(x, free), y))
        pm.Potential("each", pm.logp(pm.Normal.dist(0, several), y))
        pm.Potential("student", pm.logp(pm.StudentT.dist(nu=4, mu=x, sigma=s), y).sum())
        pm.Potential("binomial", pm.logp(pm.Binomial.dist(5, p), np.array([0, 2, 5])))
        pm.Potential("logit", pm.logp(pm.Binomial.dist(5, pm.math.invlogit(x)), np.array([0, 2, 5])))
        pm.Potential("mixed", pm.math.logaddexp(pt.log(p) + pm.logp(pm.Exponential.dist(1 / s), abs(y)), pt.log(1 - p)))
    return model


def scans():
    """Series built by pytensor.scan."""
    rng = np.random.default_rng(9)
    y = np.round(rng.normal(size=20), 2)
    x = np.round(rng.normal(size=20), 2)
    with pm.Model() as model:
        a = pm.Uniform("a", 0, 0.9)
        b = pm.Normal("b", 0, 0.5)
        s = pm.HalfNormal("s", 1)

        # (a variance from the one before it, whose first value is a parameter)
        variance = pytensor.scan(lambda v, last, a: 0.1 + a * last + 0.1 * v ** 2, sequences=[pt.as_tensor(y[:-1])], outputs_info=[s ** 2],
                                 non_sequences=[a])[0]
        pm.Normal("y1", 0, pt.sqrt(pt.concatenate([(s ** 2)[None], variance])), observed=y)

        # (two steps back, and an expression that no step reads)
        (level, scale), _ = pytensor.scan(lambda e, l1, l2, b: (b * l1 - 0.2 * l2 + e, pt.exp(0.1 * l1)), sequences=[pt.as_tensor(x)],
                                          outputs_info=[dict(initial=pt.stack([b, s]), taps=[-1, -2]), None], non_sequences=[b])
        pm.Normal("y2", level, scale, observed=y)

        # (a vector, the step's number, and a series of data alone)
        def step(k, e, state, total, a, b):
            total = 0.5 * total + e
            return pt.stack([state[1], a * state[0] + b * total / (k + 1)]), total

        (pair, _), _ = pytensor.scan(step, sequences=[pt.as_tensor(np.arange(20)), pt.as_tensor(x)], outputs_info=[pt.stack([b, 1.0]), pt.as_tensor(0.0)],
                                     non_sequences=[a, b])
        pm.Normal("y3", pair[:, 1], 1, observed=y)
        pm.Normal("y4", pair[-1, 0], 1, observed=y[:2])
    return model


def ordered():
    order, start = pm.distributions.transforms.Ordered, np.arange(1.0, 4.0)
    with pm.Model() as model:
        tau = pm.HalfNormal("tau", 1)
        same = pm.Normal("same", 0, tau, shape=3, transform=order(), initval=start)
        each = pm.Normal("each", np.array([0.0, 1.0, 5.0]), tau, shape=3, transform=order(), initval=start)
        cut = pm.Normal("cut", 1, 2, shape=3, transform=order(positive=True), initval=start)
        rate = pm.Gamma("rate", 2, 1, shape=3, transform=order(), initval=start)
        own = pm.Exponential("own", np.array([1.0, 0.5, 0.2]), shape=3, transform=order(), initval=start)
        share = pm.Beta("share", 2, 3, shape=2, transform=order(), initval=[0.2, 0.6])
        pm.Normal("y", same + each * cut, rate + own * share[1], observed=np.array([0.3, 2.0, 1.0]))
    return model


def softmaxes():
    rng = np.random.default_rng(5)
    x, g = rng.normal(size=6).round(2), np.array([0, 2, 1, 1, 0, 2])
    with pm.Model() as model:
        a = pm.Normal("a", 0, 1, shape=3)
        b = pm.Normal("b", 0, 1, shape=3)
        w = pm.Normal("w", 0, 1, shape=(3, 2))
        pm.Categorical("g", logit_p=a + x[:, None] * b, observed=g)
        pm.Categorical("h", p=pm.math.softmax(a - b), observed=[1, 2])
        pm.Categorical("m", logit_p=a + pm.math.dot(np.outer(x[:3], [1, 2]), w.T), observed=[2, 0, 1])
        pm.Potential("log_m", pt.log(pm.math.softmax(pm.math.dot(np.outer(x[:3], [1, 2]), w.T), axis=1))[1, 2])
        pm.Potential("logs", pt.log(pm.math.softmax(w, axis=0)).sum() + pt.special.log_softmax(a)[1])
        pm.Normal("z", 3 * pm.math.softmax(w, axis=None)[2, 1], 1, observed=0.4)
    return model


MODELS = [schools, schools_centred, regression, counts, distributions, indexing, series, discrete, arithmetic, matrices,
          categories, potentials, covariances, switches,
          mixtures, zero_inflated, ordered, patterns, factors,
          truncated, log_densities, scans, softmaxes]


def covariance_coordinates(packed):
    """The correlations and standard deviations of a packed Cholesky factor, and the log of the
    determinant of the factor's derivatives in them (which a density is multiplied by)."""
    n = int(np.sqrt(2 * len(packed)))
    below, tril = np.tril_indices(n, -1), np.tril_indices(n)
    factor = np.zeros((n, n))
    factor[tril] = packed
    stds = np.sqrt((factor**2).sum(axis=1))
    corr = (factor / stds[:, None]) @ (factor / stds[:, None]).T
    np.fill_diagonal(corr, 1.0)

    def pack(x):      # Cholesky's algorithm, on complex numbers for exact derivatives
        c, out = np.eye(n, dtype=complex), np.zeros((n, n), dtype=complex)
        c[below] = x[n:]
        for i in range(n):
            for j in range(i + 1):
                rest = c[i, j] - (out[i, :j] * out[j, :j]).sum()
                out[i, j] = np.sqrt(rest) if i == j else rest / out[j, j]
        return (x[:n, None] * out)[tril]

    at = np.concatenate([stds, corr[below]]).astype(complex)
    derivatives = np.array([pack(at + 1e-30j * step).imag / 1e-30 for step in np.eye(len(at))])
    return corr, stds, np.linalg.slogdet(derivatives)[1]


def points(model, text, seed=3):
    """Two points, in the variables' own values, and PyMC's log density there."""
    rng = np.random.default_rng(seed)
    density = model.compile_logp(jacobian=False)
    natural = model.compile_fn(model.unobserved_value_vars, on_unused_input="ignore")
    names = [v.name for v in model.unobserved_value_vars]
    free = [rv.name for rv in model.free_RVs]
    # (the converted file counts categories from 1, and a discrete uniform's values)
    shift = {rv.name: 1 if type(rv.owner.op).__name__ == "CategoricalRV" else
             1 - int(np.min(rv.owner.op.dist_params(rv.owner)[0].eval())) if type(rv.owner.op).__name__ == "DiscreteUniformRV" else 0
             for rv in model.free_RVs}
    factors = [rv.name for rv in model.free_RVs if type(rv.owner.op).__name__ == "_LKJCholeskyCovRV"]
    out = []
    for _ in range(2):
        start = {k: (v + rng.normal(size=np.shape(v), scale=0.4) if np.asarray(v).dtype.kind == "f" else v)
                 for k, v in model.initial_point().items()}
        # (PyMC starts a distribution centred on its limit at the limit, -inf after the transform)
        start = {k: np.where(np.isfinite(v), v, 0.3 * (len(out) + 1)) if np.asarray(v).dtype.kind == "f" else np.asarray(v) for k, v in start.items()}
        values = dict(zip(names, natural(start)))
        parameters = {k: np.asarray(values[k]) + shift[k] for k in free}
        log_density = float(density(start))
        for k in factors:
            parameters[f"{k}_corr"], parameters[f"{k}_stds"], jacobian = covariance_coordinates(parameters.pop(k))
            log_density += jacobian
        # (ilike's ordered() is a normalised distribution: PyMC's density on the ordered vectors times K!)
        log_density += sum(math.lgamma(int(k) + 1) for k in re.findall(r"^// .*: ordered\(\) .* is (\d+)! times", text, re.M))
        out.append({"parameters": {k: v.tolist() for k, v in parameters.items()}, "log_density": log_density})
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
        at = [{"parameters": {file_names.get(k, k): v for k, v in p["parameters"].items()}, "log_density": p["log_density"]}
              for p in points(model, text)]
        cases[build.__name__] = {"text": text, "notes": notes, "points": at, "description": description}
    with open(sys.argv[1], "w", encoding="utf-8") as f:
        f.write("{\n" + ",\n".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in cases.items()) + "\n}\n")
