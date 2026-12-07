"""Shared numerical estimators for offline prognosis."""

from __future__ import annotations

import json
import subprocess
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

TIME = "survival_time"
EVENT = "event"
TARGET = "target_per_sd"
Z95 = 1.959963984540054
OUTCOMES = {"sample_id", TIME, EVENT, "id", "patient_id", "subject_id", "status", "os", "os_time", "os_event", "pfs_time", "pfs_event"}


def finite_numeric(values):
    return pd.to_numeric(values, errors="coerce").replace([np.inf, -np.inf], np.nan)


def align_clinical(clinical: pd.DataFrame) -> pd.DataFrame:
    frame = clinical.copy()
    if "sample_id" in frame:
        frame = frame.set_index("sample_id", drop=False)
    frame = frame.loc[frame.index.notna()]
    frame.index = frame.index.astype(str)
    # Ambiguous records cannot be paired safely.
    return frame.loc[~frame.index.duplicated(keep=False)]


def survival_frame(clinical: pd.DataFrame, expression: pd.Series) -> pd.DataFrame:
    matched = align_clinical(clinical)
    expression = expression.copy()
    expression.index = expression.index.astype(str)
    expression = expression.loc[~expression.index.duplicated(keep=False)]
    frame = pd.DataFrame({
        TIME: finite_numeric(matched[TIME]), EVENT: finite_numeric(matched[EVENT]),
        "expression": finite_numeric(expression).reindex(matched.index),
    })
    valid = frame[TIME].ge(0) & frame[EVENT].isin([0, 1])
    return frame.loc[valid].dropna()


def add_fdr(frame: pd.DataFrame, p_col="p", output="fdr", family=None) -> pd.DataFrame:
    frame[output] = np.nan
    groups = frame.groupby(family, dropna=False, sort=False) if family else [(None, frame)]
    for _, group in groups:
        p = finite_numeric(group[p_col]).dropna().sort_values()
        if len(p):
            adjusted = p.to_numpy() * len(p) / np.arange(1, len(p) + 1)
            frame.loc[p.index, output] = np.minimum.accumulate(adjusted[::-1])[::-1].clip(0, 1)
    return frame


def encode_covariates(frame, clinical, options):
    design = frame[[TIME, EVENT, TARGET]].copy()
    exclusions, references = [], {}
    clinical = align_clinical(clinical).reindex(frame.index)
    categorical = set(options.get("categorical_covariates") or [])
    configured_refs = options.get("reference_levels") or {}
    for name in dict.fromkeys(options.get("covariates") or []):
        reason = ""
        if name.casefold() in OUTCOMES or name not in clinical:
            exclusions.append({"covariate": name, "status": "skipped", "reason": "missing_or_outcome_covariate"})
            continue
        values = clinical[name].replace(r"^\s*$", np.nan, regex=True)
        numerical = finite_numeric(values)
        if name in categorical or numerical.notna().sum() != values.notna().sum():
            levels = sorted(values.dropna().astype(str).unique())
            reference = str(configured_refs.get(name, levels[0] if levels else ""))
            if reference not in levels:
                reason = "invalid_reference_level"
            block = pd.DataFrame({
                f"{name}={level}": values.astype(str).eq(level).astype(float).where(values.notna())
                for level in levels if level != reference
            }, index=values.index)
        else:
            values = numerical
            block = values.rename(name).to_frame()
            reference = ""
        if len(values) == 0 or values.isna().mean() > float(options.get("max_covariate_missing", 0.3)):
            reason = "excess_missing"
        elif values.nunique() <= 1:
            reason = "zero_variance"
        elif not reason:
            candidate = design.join(block).dropna()
            x = candidate.drop(columns=[TIME, EVENT]).to_numpy(dtype=float)
            if len(x) <= x.shape[1] or (x.std(axis=0) == 0).any():
                reason = "insufficient_complete_cases_or_constant"
            else:
                scaled = (x - x.mean(axis=0)) / x.std(axis=0)
                if np.linalg.cond(scaled) > 1e5:
                    reason = "collinear_covariate"
        if reason:
            exclusions.append({"covariate": name, "status": "skipped", "reason": reason})
            continue
        if reference:
            references[name] = reference
        design = design.join(block).dropna()
        exclusions.append({"covariate": name, "status": "included", "reason": "", "reference": reference})
    return design, exclusions, references


@dataclass
class CoxFit:
    reason: str = ""
    coefficients: pd.DataFrame = field(default_factory=pd.DataFrame)
    ph: pd.DataFrame = field(default_factory=pd.DataFrame)
    c_index: float | None = None
    n: int = 0
    events: int = 0
    log_likelihood: float | None = None

    @property
    def ready(self):
        return not self.reason


def fit_cox(design: pd.DataFrame, engine: str, module: str, *, min_events_per_term=1, ph=True) -> CoxFit:
    design = design.dropna()
    covariates = list(design.columns.drop([TIME, EVENT]))
    n, events = len(design), int(design[EVENT].sum())
    result = CoxFit(n=n, events=events)
    if not engine:
        result.reason = "no_survival_engine_lifelines_or_R"
    elif events < 2:
        result.reason = "insufficient_events"
    elif n < 4 or events < min_events_per_term * len(covariates):
        result.reason = "insufficient_samples_or_events_per_term"
    elif not covariates or any(design[col].nunique() < 2 for col in covariates):
        result.reason = "zero_variance"
    if result.reason:
        return result

    # Avoid formula interpolation and preserve labels as data across both engines.
    internal = [f"x{i}" for i in range(len(covariates))]
    renamed = design.rename(columns=dict(zip(covariates, internal)))
    if engine == "lifelines":
        try:
            from lifelines import CoxPHFitter
            from lifelines.exceptions import ConvergenceError, ConvergenceWarning
        except ImportError:
            result.reason = "dependency_missing:lifelines"
            return result

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", ConvergenceWarning)
                fit = CoxPHFitter().fit(renamed, duration_col=TIME, event_col=EVENT)
            coefficients = fit.summary[["coef", "se(coef)", "p"]].set_axis(["log_hr", "se", "p"], axis=1)
            result.c_index = float(fit.concordance_index_)
            result.log_likelihood = float(fit.log_likelihood_)
        except ConvergenceWarning:
            result.reason = "separation_warning"
            return result
        except (ConvergenceError, np.linalg.LinAlgError, ValueError, FloatingPointError):
            result.reason = "non_converged"
            return result
        if ph:
            result.ph = _lifelines_ph(fit, renamed)
    else:
        payload = _r_cox(renamed, module, ph)
        if payload.get("status") != "ready":
            result.reason = payload.get("reason", "r_cox_failed")
            return result
        coefficients = pd.DataFrame(payload["coefficients"]).set_index("term")
        coefficients = coefficients.reindex(index=internal, columns=["log_hr", "se", "p"]).apply(pd.to_numeric, errors="coerce")
        result.ph = pd.DataFrame(payload.get("ph") or []).drop(columns="_row", errors="ignore")
        for column in ("p", "test_statistic"):
            if column in result.ph:
                result.ph[column] = finite_numeric(result.ph[column])
        result.c_index = payload.get("c_index")
        result.log_likelihood = payload.get("log_likelihood")

    if not np.isfinite(coefficients.to_numpy(dtype=float)).all() or (coefficients["se"] <= 0).any():
        result.reason = "non_finite_cox_estimate"
        return result
    # A finite exponent can still hide a numerical separation at the limit.
    if (coefficients["log_hr"].abs() + Z95 * coefficients["se"] > 700).any():
        result.reason = "separation_warning"
        return result
    labels = dict(zip(internal, covariates))
    result.coefficients = coefficients.rename(index=labels)
    if not result.ph.empty:
        result.ph["term"] = result.ph["term"].replace(labels)
    return result


def _lifelines_ph(fit, design):
    from lifelines.statistics import proportional_hazard_test
    from scipy.stats import chi2

    # PH test uses event ranks. The joint test uses the full empirical
    # covariance of scaled Schoenfeld residuals, including cross-term covariance.
    data = design.sort_values([TIME, EVENT], kind="stable")
    residuals = fit.compute_residuals(data, "scaled_schoenfeld")
    per_term = proportional_hazard_test(fit, data, time_transform="rank", precomputed_residuals=residuals)
    output = per_term.summary.rename_axis("term").reset_index().drop(columns=" -log2(p)", errors="ignore")
    output["method"] = "scaled_schoenfeld_rank"
    residual_matrix = residuals.to_numpy()
    rank = np.arange(len(residual_matrix), dtype=float)
    rank -= rank.mean()
    covariance = np.atleast_2d(np.cov(residual_matrix, rowvar=False))
    norm = rank @ rank
    joint = {"term": "GLOBAL", "method": "joint_scaled_schoenfeld_rank", "status": "skipped", "reason": "singular_residual_covariance"}
    if norm > 0 and np.isfinite(covariance).all() and np.linalg.matrix_rank(covariance) == len(covariance):
        score = rank @ residual_matrix
        statistic = float(score @ np.linalg.solve(covariance, score) / norm)
        joint.update(test_statistic=statistic, p=float(chi2.sf(statistic, len(covariance))), status="ready", reason="")
    return pd.concat([output, pd.DataFrame([joint])], ignore_index=True)


def _r_cox(design, module, ph):
    from ultimate.env_router import resolve_packaged_asset, resolve_rscript

    runner = resolve_rscript(module)
    if runner is None:
        return {"reason": "missing_rscript"}
    script = resolve_packaged_asset("scripts", "R", "survival_backend.R")
    with tempfile.TemporaryDirectory(prefix="ultimate-cox-") as directory:
        path = Path(directory) / "design.tsv"
        design.to_csv(path, sep="\t", index=False)
        try:
            completed = subprocess.run(
                [str(runner), str(script), "--mode", "cox", "--input", str(path), "--ph", str(ph).lower()],
                check=True, text=True, capture_output=True, timeout=120,
            )
            return json.loads(completed.stdout)
        except (OSError, subprocess.SubprocessError, ValueError) as exc:
            return {"reason": f"r_cox_failed:{type(exc).__name__}"}


def event_counts(time, event):
    unique, inverse, totals = np.unique(time, return_inverse=True, return_counts=True)
    failures = np.bincount(inverse, weights=event, minlength=len(unique))
    at_risk = np.cumsum(totals[::-1])[::-1]
    return unique, inverse, at_risk, failures


def logrank(time, event, high):
    unique, index, risk, failures = event_counts(time, event)
    high_count = np.bincount(index[high], minlength=len(unique))
    high_risk = np.cumsum(high_count[::-1])[::-1]
    high_events = np.sum(event[high])
    return logrank_statistic(risk, failures, high_risk, high_events)


def logrank_statistic(risk, failures, high_risk, high_events):
    proportion = high_risk / risk
    variance_weights = failures * (risk - failures) / np.maximum(risk - 1, 1)
    variance = np.sum(variance_weights * proportion * (1 - proportion), axis=-1)
    numerator = high_events - np.sum(proportion * failures, axis=-1)
    return np.divide(numerator ** 2, variance, out=np.full_like(variance, np.nan, dtype=float), where=variance > 0)


def optimal_cutpoint(time, event, expression, minprop):
    distinct, counts = np.unique(expression, return_counts=True)
    low = np.r_[0, np.cumsum(counts)[:-1]]
    minimum = max(10, int(np.ceil(len(expression) * max(0.1, minprop))))
    candidates = distinct[(low >= minimum) & (len(expression) - low >= minimum)]
    best_threshold, best_statistic = None, -1.0
    unique, index, risk, failures = event_counts(time, event)
    # Bound memory when expressions and follow-up times are both continuous.
    for start in range(0, len(candidates), 64):
        block = candidates[start:start + 64]
        high = expression[None, :] >= block[:, None]
        high_events = high @ event
        high_counts = np.stack([np.bincount(index[row], minlength=len(unique)) for row in high])
        high_risk = np.cumsum(high_counts[:, ::-1], axis=1)[:, ::-1]
        statistics = logrank_statistic(risk, failures, high_risk, high_events)
        if np.isfinite(statistics).any():
            best = int(np.nanargmax(statistics))
            if statistics[best] > best_statistic:
                best_threshold, best_statistic = float(block[best]), float(statistics[best])
    return best_threshold


def ipcw_roc(time, event, scores, horizons, *, min_count=5):
    """Cumulative/dynamic ROC, using G(event time-) and mid-ranks for score ties."""
    time, event, scores = map(np.asarray, (time, event, scores))
    # With coincident times, assess the risk set before any tied removals.
    _, index, risk, censors = event_counts(time, 1 - event)
    censor_before = np.r_[1.0, np.cumprod(1 - censors / risk)[:-1]] if len(risk) else np.array([])
    rows, curves = [], {}
    for horizon in horizons:
        cases = (time <= horizon) & (event == 1)
        controls = time > horizon
        n_cases, n_controls = int(cases.sum()), int(controls.sum())
        row = dict(horizon=float(horizon), n_cases=n_cases, n_controls=n_controls,
                   n_censored_before_t=len(time) - n_cases - n_controls,
                   auc=None, status="skipped", reason="")
        if min(n_cases, n_controls) < min_count:
            row["reason"] = "insufficient_cases_or_controls"
        elif (censor_before[index[cases]] <= 0).any():
            row["reason"] = "censoring_survival_zero"
        else:
            used = cases | controls
            weights = np.zeros(len(time), dtype=float)
            weights[cases] = 1 / censor_before[index[cases]]
            _, groups = np.unique(-scores[used], return_inverse=True)
            tpr = np.r_[0.0, np.cumsum(np.bincount(groups, weights=weights[used])) / weights.sum()]
            fpr = np.r_[0.0, np.cumsum(np.bincount(groups, weights=controls[used])) / n_controls]
            auc = np.sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2)
            row.update(auc=float(auc), status="ready")
            curves[float(horizon)] = (fpr, tpr)
        rows.append(row)
    return pd.DataFrame(rows), curves


def harrell_c_index(time, event, scores):
    """Harrell concordance with half-credit for tied risks, in O(n log n)."""
    time, event, scores = map(np.asarray, (time, event, scores))
    _, score_rank = np.unique(scores, return_inverse=True)
    order = np.argsort(-time, kind="stable")
    _, ties = np.unique(-time[order], return_index=True)
    ranking_tree = np.zeros(len(time) + 1, dtype=np.int64)

    def cumulative(rank):
        count = 0
        while rank > 0:
            count += ranking_tree[rank]
            rank -= rank & -rank
        return count

    def add(indices):
        for rank in score_rank[indices] + 1:
            while rank < len(ranking_tree):
                ranking_tree[rank] += 1
                rank += rank & -rank

    concordant, n_pairs = 0.0, 0
    n_controls = 0
    for tied in np.split(order, ties[1:]):
        censored, observed = tied[event[tied] == 0], tied[event[tied] == 1]
        # An event and a censoring at the same time are comparable.
        add(censored)
        n_controls += len(censored)
        for risk_rank in score_rank[observed]:
            lower = cumulative(risk_rank)
            same = cumulative(risk_rank + 1) - lower
            concordant += lower + 0.5 * same
            n_pairs += n_controls
        add(observed)
        n_controls += len(observed)
    return float(concordant / n_pairs) if n_pairs else None


def pool_log_hr(effects):
    """Inverse-variance fixed effect and DerSimonian–Laird random effects."""
    from scipy.stats import chi2, norm

    beta = np.asarray([item[0] for item in effects])
    variance = np.asarray([item[1] ** 2 for item in effects])
    weights = 1 / variance
    fixed = np.average(beta, weights=weights)
    q = float(np.sum(weights * (beta - fixed) ** 2))
    df = len(beta) - 1
    tau2 = max(0.0, (q - df) / (weights.sum() - (weights @ weights) / weights.sum()))
    i2 = max(0.0, (q - df) / q) * 100 if q > 0 else 0.0
    rows = []
    for method, weight in [("fixed_inverse_variance", weights), ("random_dersimonian_laird", 1 / (variance + tau2))]:
        estimate = float(np.average(beta, weights=weight))
        se = float(1 / np.sqrt(weight.sum()))
        rows.append(dict(method=method, log_hr=estimate, se=se, hr=float(np.exp(estimate)),
                         ci_low=float(np.exp(estimate - Z95 * se)), ci_high=float(np.exp(estimate + Z95 * se)),
                         p=float(2 * norm.sf(abs(estimate / se))), q=q, q_p=float(chi2.sf(q, df)),
                         i2=i2, tau2=tau2, n_cohorts=len(beta), status="ready"))
    return rows
