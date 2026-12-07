"""Prognostic model fitting, diagnostics and presentation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from ultimate.plot_style import apply_clinical_journal_style, save_figure
from ultimate.prognosis_statistics import (
    EVENT, TARGET, TIME, Z95, CoxFit, add_fdr, encode_covariates, event_counts,
    fit_cox, ipcw_roc, logrank, optimal_cutpoint, survival_frame,
)

OPTIMISM_WARNING = (
    "同一队列搜索截断值会抬高 I 类错误率，使 p 值偏乐观。请在独立队列按固定阈值验证。 "
    "Searching a cutoff in the same cohort inflates type I error and yields optimistic p values. "
    "Validate the fixed cutoff in an independent cohort."
)
COX_COLUMNS = ["model", "term", "feature", "log_hr", "se", "hr", "ci_low", "ci_high",
               "p", "fdr", "c_index", "n_samples", "n_events", "status", "reason"]


@dataclass
class Prognosis:
    result: object
    tables: dict
    figures: dict
    metadata: dict
    frame: pd.DataFrame
    univariate: CoxFit | None = None
    adjusted: CoxFit | None = None
    design: pd.DataFrame | None = None


def write_table(tables, directory, key, records, *, filename=None):
    path = directory / (filename or f"{key}.tsv")
    frame = records if isinstance(records, pd.DataFrame) else pd.DataFrame(records)
    frame.to_csv(path, sep="\t", index=False, na_rep="")
    tables[key] = str(path)
    return frame


def coefficient_rows(fit, model, label, *, scale=None):
    shared = dict(model=model, feature=label, n_samples=fit.n, n_events=fit.events,
                  c_index=fit.c_index if fit.ready else None, status="ready" if fit.ready else "skipped", reason=fit.reason)
    if not fit.ready:
        return [dict(shared, term=TARGET)]
    rows = []
    for term, stats in fit.coefficients.iterrows():
        variants = [(term, 1.0)]
        if term == TARGET and scale:
            variants.append(("target_per_raw_unit", scale))
        for name, divisor in variants:
            beta, se = float(stats.log_hr / divisor), float(stats.se / divisor)
            bounds = np.array([beta, beta - Z95 * se, beta + Z95 * se])
            if np.abs(bounds).max() > 700:
                rows.append(dict(shared, term=name, status="skipped", reason="raw_unit_hr_out_of_range"))
                continue
            hr, lower, upper = np.exp(bounds)
            rows.append(dict(shared, term=name, log_hr=beta, se=se, hr=hr, ci_low=lower, ci_high=upper, p=stats.p))
    return rows


def table_cox(rows):
    frame = pd.DataFrame(rows).reindex(columns=COX_COLUMNS)
    # Raw and SD scales describe the same hypothesis. Count it once per model.
    primary = frame[frame["term"] != "target_per_raw_unit"].copy()
    add_fdr(primary, family="model")
    frame.loc[primary.index, "fdr"] = primary["fdr"]
    for model, rows in primary[primary.term == TARGET].groupby("model"):
        frame.loc[(frame.model == model) & (frame.term == "target_per_raw_unit"), "fdr"] = rows.fdr.iloc[0]
    return frame


def rank_horizons(frame, configured):
    if configured is None:
        return sorted(set(float(x) for x in frame[TIME].quantile([0.25, 0.5, 0.75]))) if len(frame) else []
    horizons = sorted(set(map(float, configured)))
    if not horizons or not np.isfinite(horizons).all() or min(horizons) <= 0:
        raise ValueError("time_horizons must contain positive finite values")
    return horizons


def _km_table(time, event, names):
    from scipy.stats import norm

    frames = []
    remaining = {}
    for name in ("low", "high"):
        mask = names == name
        times, _, risk, failures = event_counts(time[mask], event[mask])
        survival = np.cumprod(1 - failures / risk)
        greenwood = np.divide(failures, risk * (risk - failures), out=np.zeros_like(failures), where=risk > failures)
        interior = (survival > 0) & (survival < 1)
        transformed = np.log(-np.log(survival[interior]))
        delta = norm.ppf(0.975) * np.sqrt(np.cumsum(greenwood)[interior]) / -np.log(survival[interior])
        lower, upper = survival.copy(), survival.copy()
        lower[interior] = np.exp(-np.exp(transformed + delta))
        upper[interior] = np.exp(-np.exp(transformed - delta))
        frames.append(pd.DataFrame(dict(time=times, group=name, surv=survival, lower=lower, upper=upper,
                                        n_at_risk=risk, n_events=failures.astype(int))))
        reached = times[survival <= 0.5]
        remaining[name] = float(reached[0]) if len(reached) else None
    return pd.concat(frames, ignore_index=True), remaining


def _plot_km(km, risk_table, path, label, cutpoint):
    import matplotlib.pyplot as plt

    colors = apply_clinical_journal_style()
    fig, (ax, risk_ax) = plt.subplots(2, 1, sharex=True, figsize=(7.2, 6), gridspec_kw={"height_ratios": [4.5, 1]})
    for name, color in [("low", colors["control"]), ("high", colors["case"])]:
        rows = km[km.group == name]
        time = np.r_[0, rows.time]
        ax.step(time, np.r_[1, rows.surv], where="post", color=color, label=name.capitalize())
        ax.fill_between(time, np.r_[1, rows.lower], np.r_[1, rows.upper], step="post", alpha=0.18, color=color)
        risks = risk_table[risk_table.group == name]
        y = int(name == "low")
        for row in risks.itertuples():
            risk_ax.text(row.time, y, str(row.n_at_risk), color=color, ha="center", va="center")
    risk_ax.set(ylim=(-0.7, 1.7), yticks=[0, 1], yticklabels=["High", "Low"],
                xticks=risk_table["time"].unique(), xlabel="Follow-up time")
    risk_ax.set_title("Number at risk", loc="left", fontsize=10)
    for spine in risk_ax.spines.values():
        spine.set_visible(False)
    def fmt(value):
        return "NR" if value is None else f"{value:.3g}"
    title = f"{label} · {cutpoint['method']} split"
    subtitle = f"Median survival (low / high) {fmt(cutpoint['median_low'])} / {fmt(cutpoint['median_high'])}"
    if cutpoint.get("logrank_p") is not None:
        subtitle += f"   |   log-rank p={fmt(cutpoint['logrank_p'])}"
    if cutpoint.get("hr") is not None:
        subtitle += f"\nHR {fmt(cutpoint['hr'])} (95% CI {fmt(cutpoint['ci_low'])}–{fmt(cutpoint['ci_high'])})"
    if cutpoint["optimistic_p_warning"]:
        subtitle += "\nExploratory cutoff; validate in an independent cohort."
    ax.set(title=title, ylabel="Survival probability", ylim=(0, 1.03))
    ax.legend()
    ax.text(0, -0.06, subtitle, transform=ax.transAxes, fontsize=9, va="top")
    fig.subplots_adjust(hspace=0.44)
    save_figure(path)
    plt.close(fig)


def forest_plot(frame, path, title, *, label="term", subtitle="", diamond_methods=()):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon

    ready = frame[frame["status"] == "ready"].dropna(subset=["hr", "ci_low", "ci_high"])
    if ready.empty:
        return False
    apply_clinical_journal_style()
    fig, ax = plt.subplots(figsize=(8, max(3.2, 1.9 + 0.48 * len(ready))))
    ax.axvline(1, color="#777777", linestyle="--", lw=1)
    for y, (_, row) in enumerate(ready.iterrows()):
        if row.get("method") in diamond_methods:
            ax.add_patch(Polygon([(row.ci_low, y), (row.hr, y + 0.22), (row.ci_high, y), (row.hr, y - 0.22)],
                                 closed=True, facecolor="#B5651D"))
            ax.update_datalim([(row.ci_low, y), (row.ci_high, y)])
        else:
            ax.errorbar(row.hr, y, xerr=[[row.hr - row.ci_low], [row.ci_high - row.hr]], fmt="o", color="#2E6F9E")
        p = row.get("p")
        if p is not None and pd.notna(p):
            ax.text(1.02, y, f"p={p:.3g}", transform=ax.get_yaxis_transform(), va="center", fontsize=9)
    ax.set(yticks=np.arange(len(ready)), yticklabels=ready[label], xscale="log",
           title=f"{title}\n{subtitle}" if subtitle else title, xlabel="Hazard ratio (95% CI)")
    ax.autoscale_view()
    ax.set_ylim(len(ready) - 0.4, -0.6)
    fig.tight_layout()
    save_figure(path)
    plt.close(fig)
    return True


def plot_roc(table, curves, path, label):
    import matplotlib.pyplot as plt

    apply_clinical_journal_style()
    fig, ax = plt.subplots(figsize=(6.7, 5.5))
    ax.plot([0, 1], [0, 1], "--", color="#777777")
    for row in table.itertuples():
        if row.horizon in curves:
            fpr, tpr = curves[row.horizon]
            ax.plot(fpr, tpr, label=f"t={row.horizon:g}, AUC={row.auc:.3f} ({row.n_cases}/{row.n_controls})")
    ax.set(xlabel="False positive rate", ylabel="True positive rate", title=f"{label} · IPCW ROC (cases / controls)",
           xlim=(0, 1), ylim=(0, 1.02))
    ax.legend(loc="lower right")
    fig.tight_layout()
    save_figure(path)
    plt.close(fig)


def run_prognosis(clinical, expression, *, figures_dir: Path, tables_dir: Path, label: str, module: str, options):
    from scipy.stats import chi2

    from ultimate.survival_backend import SurvivalResult, _available_engine, validate_survival_columns

    figures_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    tables, figures = {}, {}
    result = SurvivalResult(status="skipped")
    outcome = Prognosis(result, tables, figures, {}, pd.DataFrame())
    valid, result.reason = validate_survival_columns(clinical)
    frame = survival_frame(clinical, expression) if valid else pd.DataFrame()
    outcome.frame = frame
    result.n_samples = len(frame)
    result.engine = str(options.get("survival_engine") or _available_engine(module)) if valid else ""
    if result.engine not in {"", "lifelines", "r_survival"}:
        raise ValueError("survival_engine must be lifelines or r_survival")
    events = int(frame[EVENT].sum()) if len(frame) else 0
    requested = str(options.get("cutpoint_method", "median"))
    if requested not in {"median", "optimal", "both"}:
        raise ValueError("cutpoint_method must be median, optimal or both")
    base = dict(target=label, n_samples=len(frame), n_events=events, engine=result.engine,
                covariates=list(options.get("covariates") or []), cutpoint_method=requested)
    outcome.metadata.update(base)
    figures_meta = {}
    if valid and len(frame) < 4:
        result.reason = "insufficient_matched_samples"
    elif valid and events < 2:
        result.reason = "insufficient_events"
    elif valid and frame.expression.nunique() < 2:
        result.reason = "constant_feature"
    elif valid and not result.engine:
        result.reason = "no_survival_engine_lifelines_or_R"

    if result.reason:
        for key in ("cox_univariate", "cox_multivariable", "cox_ph_test", "time_roc_auc", "cutpoint_summary"):
            write_table(tables, tables_dir, key, [dict(feature=label, status="skipped", reason=result.reason)])
    else:
        result.status = "ready"
        mean = float(options.get("_target_center", frame.expression.mean()))
        scale = float(options.get("_target_scale", frame.expression.std(ddof=0)))
        frame[TARGET] = (frame.expression - mean) / scale
        primary = frame[[TIME, EVENT, TARGET]]
        outcome.univariate = fit_cox(primary, result.engine, module)
        design, excluded, references = encode_covariates(frame, clinical, options)
        outcome.design = design
        if design.shape[1] > 3:
            outcome.adjusted = fit_cox(design, result.engine, module, min_events_per_term=max(5, int(options.get("min_events_per_term", 10))))
        else:
            reason = "no_usable_covariates" if base["covariates"] else "no_covariates_configured"
            outcome.adjusted = CoxFit(reason=reason, n=len(frame), events=events)
        outcome.metadata.update(target_center=mean, target_scale=scale, reference_levels=references,
                                covariate_exclusions=[row for row in excluded if row["status"] == "skipped"])
        write_table(tables, tables_dir, "cox_covariates", pd.DataFrame(excluded,
                    columns=["covariate", "status", "reason", "reference"]))
        univariate_rows = coefficient_rows(outcome.univariate, "continuous_univariate", label, scale=scale)
        adjusted_table = table_cox(coefficient_rows(outcome.adjusted, "continuous_adjusted", label, scale=scale))
        write_table(tables, tables_dir, "cox_multivariable", adjusted_table)
        forest = figures_dir / "cox_forest_plot.png"
        forest_fit = outcome.adjusted if outcome.adjusted.ready else outcome.univariate
        forest_rows = adjusted_table if outcome.adjusted.ready else pd.DataFrame(univariate_rows)
        if forest_fit.ready and forest_plot(forest_rows[forest_rows.term != "target_per_raw_unit"], forest,
                                            f"{label} · {'Adjusted' if outcome.adjusted.ready else 'Univariate'} Cox model",
                                            subtitle=f"C-index {forest_fit.c_index:.3f} | {forest_fit.events} events / {forest_fit.n} samples"):
            figures["cox_forest_plot"] = str(forest)

        time = frame[TIME].to_numpy()
        event = frame[EVENT].to_numpy()
        values = frame.expression.to_numpy()
        thresholds = {"median": float(options.get("_median_threshold", np.median(values)))}
        if requested in {"optimal", "both"}:
            thresholds["optimal"] = optimal_cutpoint(time, event, values, float(options.get("cutpoint_minprop", 0.1)))
        main = "optimal" if requested == "optimal" else "median"
        cutpoints, binary_fits = [], {}
        for method, threshold in thresholds.items():
            row = dict(method=method, primary=method == main, threshold=threshold, feature=label,
                       optimistic_p_warning=method == "optimal", warning=OPTIMISM_WARNING if method == "optimal" else "",
                       status="skipped", reason="insufficient_samples_for_two_groups")
            high = values >= threshold if threshold is not None else np.zeros(len(frame), dtype=bool)
            row.update(n_low=int((~high).sum()), n_high=int(high.sum()))
            if threshold is None or min(row["n_low"], row["n_high"]) < 2:
                cutpoints.append(row)
                continue
            statistic = float(logrank(time, event, high))
            row.update(status="ready", reason="", logrank_p=float(chi2.sf(statistic, 1)) if np.isfinite(statistic) else None)
            binary = fit_cox(primary[[TIME, EVENT]].assign(group_high=high.astype(int)), result.engine, module)
            binary_fits[method] = binary
            binary_rows = coefficient_rows(binary, f"binary_{method}", label)
            if not binary.ready:
                binary_rows[0]["term"] = "group_high"
            univariate_rows.extend(binary_rows)
            row.update({key: binary_rows[0].get(key) for key in ("hr", "ci_low", "ci_high")})
            row.update(cox_status="ready" if binary.ready else "skipped", cox_reason=binary.reason)
            km, median = _km_table(time, event, np.where(high, "high", "low"))
            row.update(median_low=median["low"], median_high=median["high"],
                       median_low_status="estimated" if median["low"] is not None else "not_reached",
                       median_high_status="estimated" if median["high"] is not None else "not_reached")
            cutpoints.append(row)
            fig = figures_dir / ("km_curve.png" if method == main else f"km_curve_{method}.png")
            ticks = np.linspace(0, time.max(), 5)
            risk = pd.DataFrame([dict(group=group, time=t, n_at_risk=int(((time >= t) & mask).sum()))
                                 for group, mask in (("low", ~high), ("high", high)) for t in ticks])
            _plot_km(km, risk, fig, label, row)
            figures["km_curve" if method == main else f"km_curve_{method}"] = str(fig)
            write_table(tables, tables_dir, "km_number_at_risk" if method == main else f"km_number_at_risk_{method}", risk)
            if method == main:
                result.km_table = km.assign(**{name: km.surv.where(km.group == name) for name in ("low", "high")})
                result.figure_path = str(fig)
                result.logrank_p = row["logrank_p"]
                result.cox_hr, result.cox_hr_low, result.cox_hr_high = row["hr"], row["ci_low"], row["ci_high"]
                write_table(tables, tables_dir, "survival_results", result.km_table)
        write_table(tables, tables_dir, "cutpoint_summary", cutpoints)
        write_table(tables, tables_dir, "cox_univariate", table_cox(univariate_rows))
        ph_rows = []
        for name, fit in {"continuous_univariate": outcome.univariate, "continuous_adjusted": outcome.adjusted,
                          **{f"binary_{method}": fit for method, fit in binary_fits.items()}}.items():
            if fit.ph.empty:
                ph = pd.DataFrame([dict(term="GLOBAL", status="skipped", reason=fit.reason or "ph_test_unavailable")])
            else:
                ph = fit.ph.copy()
                ph["status"] = ph["status"].fillna("ready") if "status" in ph else "ready"
                ph["reason"] = ph["reason"].fillna("") if "reason" in ph else ""
            ph_rows.append(ph.assign(model=name))
        ph = pd.concat(ph_rows, ignore_index=True)
        if "p" not in ph:
            ph["p"] = np.nan
        ph["ph_assumption_warning"] = ph.p.lt(0.05)
        write_table(tables, tables_dir, "cox_ph_test", ph)
        outcome.metadata.update(ph_assumption_warning=bool(ph.ph_assumption_warning.any()),
                                optimistic_p_warning=requested in {"optimal", "both"},
                                optimism_warning=OPTIMISM_WARNING if requested in {"optimal", "both"} else "")
        # Apparent discrimination uses the multivariable score on complete cases.
        # External validation calls the same estimator with a transported score.
        if outcome.adjusted.ready:
            score = design[outcome.adjusted.coefficients.index] @ outcome.adjusted.coefficients.log_hr
            evaluation = design
        else:
            evaluation = primary
            score = primary[TARGET] * outcome.univariate.coefficients.loc[TARGET, "log_hr"] if outcome.univariate.ready else None
        horizons = rank_horizons(frame, options.get("time_horizons"))
        if score is not None:
            auc, curves = ipcw_roc(evaluation[TIME], evaluation[EVENT], score, horizons)
            roc_path = figures_dir / "time_roc_curve.png"
            if curves:
                plot_roc(auc, curves, roc_path, label)
                figures["time_roc_curve"] = str(roc_path)
        else:
            auc = pd.DataFrame([dict(horizon=h, status="skipped", reason="no_converged_prediction_model") for h in horizons])
        write_table(tables, tables_dir, "time_roc_auc", auc.assign(feature=label, evaluation="apparent"))
        if not outcome.univariate.ready and not outcome.adjusted.ready:
            result.status, result.reason = "skipped", outcome.univariate.reason
        figures_meta = dict(figure=result.figure_path)
    write_table(tables, tables_dir, "survival_status", [
        dict(feature=label, status=result.status, reason=result.reason, n_samples=len(frame), n_events=events)])
    outcome.metadata.update(status=result.status, reason=result.reason, **figures_meta)
    return outcome
