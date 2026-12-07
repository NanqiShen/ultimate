"""Offline clinical associations, single-gene reports and cross-cohort validation."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ultimate.plot_style import apply_clinical_journal_style, save_figure
from ultimate.prognosis_inputs import CLINICAL_KEYS, MATRIX_KEYS, cohort_path, cohort_specs, discovery_spec
from ultimate.prognosis_statistics import (
    EVENT, OUTCOMES, TARGET, TIME, add_fdr, align_clinical, finite_numeric,
    fit_cox, harrell_c_index, ipcw_roc, pool_log_hr,
)
from ultimate.survival_prognosis import coefficient_rows, forest_plot, rank_horizons, run_prognosis, write_table


def clinical_variables(clinical, specified=None):
    return [name for name in (specified or clinical.columns)
            if name in clinical and name.casefold() not in OUTCOMES]


def _correlations(x, y):
    from scipy.stats import pearsonr, spearmanr

    pairs = pd.DataFrame({"x": finite_numeric(x), "y": finite_numeric(y)}).dropna()
    if len(pairs) < 3 or min(pairs.nunique()) < 2:
        return [], len(pairs)
    return [("pearson", *pearsonr(pairs.x, pairs.y)), ("spearman", *spearmanr(pairs.x, pairs.y))], len(pairs)


def _categories(x, group):
    from scipy.stats import kruskal, mannwhitneyu, ttest_ind

    data = pd.DataFrame({"expression": finite_numeric(x), "group": group}).dropna()
    values = [(str(name), rows.expression.to_numpy()) for name, rows in data.groupby("group", sort=True)]
    sizes = [len(series) for _, series in values]
    if len(values) < 2 or min(sizes) < 3 or data.expression.nunique() < 2:
        return [], data
    levels, groups = zip(*values)
    n = sum(sizes)
    common = dict(n_samples=n, levels=" | ".join(levels), group_sizes=" | ".join(map(str, sizes)), status="ready")
    if len(groups) == 2:
        left, right = groups
        u, p = mannwhitneyu(left, right, alternative="two-sided")
        rows = [dict(common, method="mann_whitney_u", statistic=u, p=p,
                     effect=2 * u / (len(left) * len(right)) - 1, effect_type="rank_biserial_first_minus_second")]
        if np.var(left) > 0 or np.var(right) > 0:
            statistic, p = ttest_ind(left, right, equal_var=False)
            rows.append(dict(common, method="welch_t", statistic=statistic, p=p,
                             effect=left.mean() - right.mean(), effect_type="mean_difference_first_minus_second"))
        else:
            rows.append(dict(common, method="welch_t", status="skipped", reason="zero_within_group_variance"))
    else:
        h, p = kruskal(*groups)
        rows = [dict(common, method="kruskal_wallis", statistic=h, p=p,
                     effect=max(0.0, (h - len(groups) + 1) / (n - len(groups))), effect_type="epsilon_squared")]
    return rows, data


def feature_associations(matrix, clinical, *, options=None):
    options = options or {}
    aligned = align_clinical(clinical).reindex(matrix.columns)
    rows = []
    categorical = set(options.get("categorical_covariates") or []) | set(options.get("categorical_variables") or [])
    for feature, values in matrix.iterrows():
        for name in clinical_variables(aligned, options.get("clinical_variables")):
            variable = aligned[name].replace(r"^\s*$", np.nan, regex=True)
            meta = dict(feature_id=feature, clinical_variable=name)
            if name in categorical or finite_numeric(variable).notna().sum() < variable.notna().sum():
                estimates, _ = _categories(values, variable)
                rows.extend(dict(meta, **row) for row in estimates)
            else:
                estimates, n = _correlations(values, variable)
                rows.extend(dict(meta, method=method, correlation=r, effect=r, effect_type="correlation",
                                 p=p, n_samples=n, status="ready") for method, r, p in estimates)
    if not rows:
        rows.append(dict(feature_id=matrix.index[0] if len(matrix) else "", clinical_variable="none",
                         n_samples=0, status="skipped", reason="no_testable_clinical_associations"))
    frame = pd.DataFrame(rows)
    for name in ("correlation", "p", "method"):
        if name not in frame:
            frame[name] = np.nan
    return add_fdr(frame, family="method")


def feature_score(matrix, stats, module, options, *, basis=None):
    if module == "single_gene" and "gene" in options:
        target = str(options["gene"])
        genes = [target]
    elif module != "single_gene" and options.get("signature_genes"):
        genes = list(map(str, options["signature_genes"]))
        target = str(options.get("signature_name") or "+".join(genes))
    else:
        explicit = options.get("target_feature") or options.get("gene")
        target = str(explicit or ("TP53" if "TP53" in matrix.index else stats.feature_id.iloc[0]))
        genes = [target]
    missing = [gene for gene in genes if (matrix.index == gene).sum() != 1]
    if missing:
        reason = "target_gene_not_found" if missing[0] not in matrix.index else "target_gene_ambiguous"
        return target, None, {}, f"{reason}:{','.join(missing)}"
    transformed = matrix.loc[genes].astype(float).replace([np.inf, -np.inf], np.nan)
    transform = options.get("expression_transform", "identity")
    if transform == "log2p1":
        transformed = np.log2(transformed.where(transformed.ge(0)) + 1)
    elif transform != "identity":
        raise ValueError("expression_transform must be identity or log2p1")
    if len(genes) == 1:
        return target, transformed.iloc[0].rename(target), {}, ""
    if len(set(genes)) != len(genes):
        raise ValueError("signature_genes must be unique")
    if basis is None:
        weights = options.get("signature_weights")
        if isinstance(weights, dict):
            weights = [weights[gene] for gene in genes]
        weights = np.array(weights if weights is not None else [1 / len(genes)] * len(genes), dtype=float)
        if weights.shape != (len(genes),) or not np.isfinite(weights).all() or not np.any(weights):
            raise ValueError("signature_weights must supply one finite weight per gene and at least one nonzero weight")
        scale = transformed.std(axis=1, ddof=0)
        centers = transformed.mean(axis=1)
        if scale.isna().any() or scale.le(0).any():
            return target, None, {}, "constant_signature_gene"
        basis = dict(center=centers.to_dict(), scale=scale.to_dict(), weights=dict(zip(genes, weights)))
    score = transformed.sub(pd.Series(basis["center"]), axis=0).div(pd.Series(basis["scale"]), axis=0)
    score = score.mul(pd.Series(basis["weights"]), axis=0).sum(axis=0, min_count=len(genes))
    return target, score.rename(target), basis, ""


def _subgroup_cox(outcome, clinical, options, module, label):
    from scipy.stats import chi2

    frame = outcome.frame
    tables, figures = outcome.tables, outcome.figures
    if TARGET not in frame:
        return [dict(feature=label, status="skipped", reason=outcome.result.reason)]
    matched = align_clinical(clinical).reindex(frame.index)
    subgroups = options.get("subgroup_variables")
    if subgroups is None:
        subgroups = [name for name in clinical_variables(matched) if 2 <= matched[name].nunique() <= 8
                     and (name in {"stage", "sex", "treatment", "grade", "condition"} or
                          not pd.api.types.is_numeric_dtype(matched[name]))]
    rows = []
    min_n = max(10, int(options.get("min_subgroup_samples", 20)))
    min_events = max(2, int(options.get("min_subgroup_events", 8)))
    for variable in subgroups:
        if variable not in clinical_variables(matched):
            rows.append(dict(subgroup=variable, feature=label, status="skipped", reason="missing_or_outcome_subgroup"))
            continue
        values = matched[variable].replace(r"^\s*$", np.nan, regex=True)
        design = frame[[TIME, EVENT, TARGET]]
        ready_levels = []
        first = len(rows)
        for level, group in design.groupby(values, sort=True):
            if len(group) < min_n or group[EVENT].sum() < min_events:
                rows.append(dict(subgroup=variable, level=str(level), feature=label, status="skipped",
                                 reason="insufficient_subgroup_samples_or_events", n_samples=len(group), n_events=int(group[EVENT].sum())))
                continue
            fit = fit_cox(group, outcome.result.engine, module, ph=False)
            rows.append(dict(coefficient_rows(fit, "within_subgroup", label)[0], subgroup=variable, level=str(level)))
            if fit.ready:
                ready_levels.append(level)
        p, reason = None, "insufficient_eligible_subgroups"
        if len(ready_levels) >= 2:
            selected = design.loc[values.isin(ready_levels)]
            indicators = pd.get_dummies(values.loc[selected.index].astype(str), drop_first=True, dtype=float)
            indicators.columns = [f"subgroup_{i}" for i in range(indicators.shape[1])]
            interactions = indicators.mul(selected[TARGET], axis=0).add_prefix("interaction_")
            main = selected.join(indicators)
            reduced = fit_cox(main, outcome.result.engine, module, min_events_per_term=5, ph=False)
            full = fit_cox(main.join(interactions), outcome.result.engine, module, min_events_per_term=5, ph=False)
            reason = full.reason or reduced.reason
            if full.ready and reduced.ready:
                p = float(chi2.sf(max(0.0, 2 * (full.log_likelihood - reduced.log_likelihood)), indicators.shape[1]))
        for row in rows[first:]:
            row.update(p_interaction=p, interaction_status="ready" if p is not None else "skipped", interaction_reason=reason)
    return rows or [dict(feature=label, status="skipped", reason="no_subgroup_variables")]


def _single_gene_artifacts(matrix, score, clinical, samples, config, outcome, output_dir, tables_dir, figures_dir, label, analysis_level):
    import matplotlib.pyplot as plt

    from ultimate.enrichment_backend import run_enrichment

    tables, figures = outcome.tables, outcome.figures
    aligned = align_clinical(clinical).combine_first(align_clinical(samples)).reindex(score.index)
    options = (config.get("modules") or {}).get("single_gene") or {}
    grouping = options.get("expression_group") or (config.get("design") or {}).get("condition_column", "condition")
    groups = aligned[grouping] if grouping in aligned and grouping.casefold() not in OUTCOMES else pd.Series(index=score.index, dtype=str)
    comparisons, paired = _categories(score, groups)
    write_table(tables, tables_dir, "single_gene_group_comparison",
                [dict(gene=label, clinical_variable=grouping, **row) for row in comparisons] or
                [dict(gene=label, status="skipped", reason="insufficient_expression_groups")])
    if comparisons:
        tokens = apply_clinical_journal_style()
        fig, ax = plt.subplots(figsize=(6.6, 4.9))
        grouped = list(paired.groupby("group", sort=True))
        ax.boxplot([part.expression for _, part in grouped], positions=np.arange(1, len(grouped) + 1), showfliers=False)
        rng = np.random.default_rng(47)
        for i, (_, part) in enumerate(grouped, 1):
            ax.scatter(i + rng.uniform(-0.13, 0.13, len(part)), part.expression, alpha=0.28, s=8, color=tokens["control"])
        row = comparisons[0]
        ax.set(xticks=np.arange(1, len(grouped) + 1), xticklabels=[str(name) for name, _ in grouped],
               ylabel="Expression", title=f"{label} by {grouping}\n{row['method']}, p={row['p']:.3g}, effect={row['effect']:.3g}")
        path = figures_dir / "single_gene_expression.png"
        save_figure(path)
        figures["single_gene_expression"] = str(path)

    rows = []
    for feature, values in matrix.drop(index=label).iterrows():
        estimates, n = _correlations(score, values)
        row = dict(gene=label, feature_id=feature, n_samples=n, status="ready" if estimates else "skipped",
                   reason="" if estimates else "constant_or_insufficient_pairs")
        for method, r, p in estimates:
            row.update({f"{method}_r": r, f"{method}_p": p})
        rows.append(row)
    coexpression = pd.DataFrame(rows).reindex(columns=["gene", "feature_id", "n_samples", "pearson_r", "pearson_p",
                                                       "spearman_r", "spearman_p", "status", "reason"])
    for method in ("pearson", "spearman"):
        add_fdr(coexpression, f"{method}_p", f"{method}_fdr")
    coexpression = coexpression.assign(abs_spearman_r=coexpression.spearman_r.abs()).sort_values("abs_spearman_r", ascending=False)
    write_table(tables, tables_dir, "single_gene_coexpression", coexpression)
    top = pd.concat([coexpression[coexpression.spearman_r.gt(0)].nlargest(10, "spearman_r"),
                     coexpression[coexpression.spearman_r.lt(0)].nsmallest(10, "spearman_r")])
    write_table(tables, tables_dir, "single_gene_coexpression_top", top)
    if len(top):
        tokens = apply_clinical_journal_style()
        top = top.sort_values("spearman_r")
        fig, ax = plt.subplots(figsize=(7, max(3.4, 1.5 + len(top) * 0.33)))
        ax.barh(top.feature_id, top.spearman_r, color=np.where(top.spearman_r > 0, tokens["case"], tokens["control"]))
        ax.axvline(0, color="#666666", linewidth=0.7)
        ax.set(xlabel="Spearman r", title=f"{label} · strongest positive and negative correlations")
        path = figures_dir / "single_gene_coexpression.png"
        save_figure(path)
        figures["single_gene_coexpression"] = str(path)
    ranking = coexpression.assign(statistic=coexpression.spearman_r)
    enrichment = run_enrichment(de_table=ranking, config=config, module_name="single_gene",
                                output_dir=output_dir, analysis_level=analysis_level)
    for key, path in enrichment.get("artifacts", {}).items():
        if Path(path).is_file():
            (figures if Path(path).suffix == ".png" else tables)[key] = path
    outcome.metadata["enrichment_status"] = enrichment.get("status")
    outcome.metadata["enrichment_reason"] = enrichment.get("reason", "")
    write_table(tables, tables_dir, "single_gene_summary",
                pd.DataFrame(dict(sample_id=score.index, gene=label, expression=score.to_numpy(),
                                  group=np.where(score.isna(), "", np.where(score >= score.median(), "high", "low")))))


def _transport_linear_predictor(discovery, external, clinical):
    model = discovery.adjusted if discovery.adjusted and discovery.adjusted.ready else discovery.univariate
    if model is None or not model.ready or TARGET not in external.frame:
        return None, "discovery_model_unavailable"
    design = external.frame[[TIME, EVENT, TARGET]].copy()
    clinical = align_clinical(clinical).reindex(design.index)
    coefficients = model.coefficients.log_hr
    for term in coefficients.index.drop(TARGET):
        if term in clinical:
            design[term] = finite_numeric(clinical[term])
        else:
            variable, separator, level = term.partition("=")
            if not separator or variable not in clinical:
                return None, f"missing_transport_covariate:{variable}"
            allowed = {discovery.metadata["reference_levels"][variable]} | {
                t.split("=", 1)[1] for t in coefficients.index if t.startswith(f"{variable}=")}
            values = clinical[variable].astype("string")
            design[term] = values.eq(level).astype(float).where(values.isin(allowed))
    design = design.dropna()
    return design.assign(score=design[coefficients.index] @ coefficients), ""


def _effect(fit):
    if fit is None or not fit.ready:
        return {}
    term = fit.coefficients.loc[TARGET]
    row = coefficient_rows(fit, "effect", "")[0]
    return dict(hr=float(row["hr"]), ci_low=float(row["ci_low"]), ci_high=float(row["ci_high"]),
                log_hr=float(term.log_hr), se=float(term.se), p=float(term.p), c_index=fit.c_index)


def _multi_cohort(outcome, clinical, score, stats, config, options, label, basis, tables_dir, figures_dir):
    from ultimate.bulk import _read_matrix

    tables, figures = outcome.tables, outcome.figures
    spec = discovery_spec(config, config["modules"]["publicdb"])
    external = [cohort for cohort in cohort_specs(config) if cohort is not spec]
    discovery_id = str((spec or {}).get("cohort_id") or options.get("discovery_id") or "discovery")
    ids = [discovery_id, *[str(cohort.get("cohort_id", "")) for cohort in external]]
    if not all(ids) or len(set(ids)) != len(ids):
        raise ValueError("publicdb requires unique nonempty cohort_id values")
    rows, auc_rows, effects = [], [], []
    horizons = rank_horizons(outcome.frame, options.get("time_horizons"))
    for i, cohort in enumerate([None, *external]):
        cid = ids[i]
        cohort_role = "discovery" if i == 0 else "external"
        prognosis, cohort_clinical = outcome, clinical
        reason = ""
        if i:
            matrix_path = cohort_path(cohort, MATRIX_KEYS)
            clinical_path = cohort_path(cohort, CLINICAL_KEYS)
            if not matrix_path or not clinical_path or not Path(matrix_path).is_file() or not Path(clinical_path).is_file():
                reason = "missing_local_cohort_inputs"
            else:
                try:
                    cohort_clinical = pd.read_csv(clinical_path, sep=None, engine="python", dtype={"sample_id": str})
                    cohort_matrix = _read_matrix(Path(matrix_path), fill_missing=False)
                except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeError):
                    reason = "invalid_local_cohort_inputs"
                else:
                    explicit = {**options, "target_feature": label}
                    _, values, _, reason = feature_score(cohort_matrix, stats, "publicdb", explicit, basis=basis)
                    if not reason and "target_scale" not in outcome.metadata:
                        reason = "discovery_target_scale_unavailable"
            if reason:
                rows.append(dict(cohort_id=cid, role=cohort_role, target=label, status="skipped", reason=reason))
                continue
            cohort_options = dict(explicit, cutpoint_method="median", time_horizons=horizons or None,
                                  _target_center=outcome.metadata["target_center"], _target_scale=outcome.metadata["target_scale"],
                                  _median_threshold=score.median(), reference_levels=outcome.metadata["reference_levels"])
            prognosis = run_prognosis(cohort_clinical, values, figures_dir=figures_dir / f"cohort_{i}",
                                      tables_dir=tables_dir / f"cohort_{i}", label=label, module="publicdb", options=cohort_options)
            for key, path in prognosis.tables.items():
                tables[f"cohort_{i}_{key}"] = path
            for key, path in prognosis.figures.items():
                figures[f"cohort_{i}_{key}"] = path
        row = dict(cohort_id=cid, role=cohort_role, target=label, status=prognosis.result.status,
                   reason=prognosis.result.reason, n_samples=len(prognosis.frame), n_events=prognosis.metadata["n_events"],
                   logrank_p=prognosis.result.logrank_p)
        uni, adj = _effect(prognosis.univariate), _effect(prognosis.adjusted)
        row.update(uni)
        row.update({f"adjusted_{key}": val for key, val in adj.items()})
        row.update(adjusted_status="ready" if adj else "skipped", adjusted_reason=getattr(prognosis.adjusted, "reason", "survival_unavailable"))
        if uni:
            effects.append((cid, uni))
        discovery_effect = effects[0][1] if effects and effects[0][0] == discovery_id else {}
        row["direction_consistent"] = bool(np.sign(uni["log_hr"]) == np.sign(discovery_effect["log_hr"])) if uni and discovery_effect else None
        prediction, reason = _transport_linear_predictor(outcome, prognosis, cohort_clinical)
        if prediction is not None and not prediction.empty:
            c_index = harrell_c_index(prediction[TIME], prediction[EVENT], prediction.score)
            if c_index is None:
                row["prediction_status"], row["prediction_reason"] = "skipped", "no_comparable_pairs"
            else:
                row.update(prediction_status="ready", prediction_c_index=c_index)
            row["prediction_n"] = len(prediction)
            evaluation, _ = ipcw_roc(prediction[TIME], prediction[EVENT], prediction.score, horizons)
        else:
            row.update(prediction_status="skipped", prediction_reason=reason or "no_complete_transport_cases")
            evaluation = pd.DataFrame([dict(horizon=h, status="skipped", reason=row["prediction_reason"]) for h in horizons])
        auc_rows.extend(evaluation.assign(cohort_id=cid, evaluation="transported_discovery_model" if i else "apparent_discovery").to_dict("records"))
        for value in evaluation.to_dict("records"):
            row[f"ipcw_auc_at_{value['horizon']:g}"] = value.get("auc")
        rows.append(row)
    validation = write_table(tables, tables_dir, "multi_cohort_validation", rows)
    write_table(tables, tables_dir, "multi_cohort_time_roc_auc", auc_rows or [dict(status="skipped", reason="no_evaluable_horizons")])
    pooled, diamonds = [], ("fixed_inverse_variance", "random_dersimonian_laird")
    # Pool the same single-target effect per discovery SD in every cohort.
    if len(effects) < 2 or effects[0][0] != discovery_id:
        pooled.append(dict(model="univariate", status="skipped",
                           reason="single_cohort_only" if not external else "insufficient_comparable_cohorts"))
    else:
        pooled.extend(dict(model="univariate", cohort_id=record["method"], **record)
                      for record in pool_log_hr([(record["log_hr"], record["se"]) for _, record in effects]))
    meta = write_table(tables, tables_dir, "multi_cohort_meta_hr", pooled)
    out = pd.concat([validation, meta], ignore_index=True)
    path = figures_dir / "multi_cohort_forest.png"
    if external and "hr" in out and forest_plot(out, path, f"{label} · cross-cohort association",
                                                label="cohort_id", subtitle="Unadjusted HR per discovery SD", diamond_methods=diamonds):
        figures["multi_cohort_forest"] = str(path)
    outcome.metadata.update(validation_status="ready" if any(row["status"] == "ready" for row in pooled)
                            else ("single_cohort_only" if not external else "insufficient_comparable_cohorts"),
                            cohort_ids=ids, expression_transform=options.get("expression_transform", "identity"), signature_basis=basis)


def run_clinical_prognosis(module, matrix, stats, clinical, samples, config, options, output_dir, tables_dir, figures_dir, analysis_level):
    label, score, basis, reason = feature_score(matrix, stats, module, options)
    if reason:
        tables = {}
        row = dict(gene=label, feature=label, status="skipped", reason=reason)
        write_table(tables, tables_dir, "survival_status", [row])
        if module == "single_gene":
            write_table(tables, tables_dir, "single_gene_summary", [row])
        return tables, {}, dict(row, target=label)
    outcome = run_prognosis(clinical, score, figures_dir=figures_dir, tables_dir=tables_dir, label=label, module=module, options=options)
    tables, figures = outcome.tables, outcome.figures
    if "km_curve" in figures:
        figures["survival"] = figures["km_curve"]
    if module in {"single_gene", "clinical_assoc"}:
        assoc_matrix = score.to_frame().T if module == "single_gene" else matrix
        write_table(tables, tables_dir, "clinical_feature_associations", feature_associations(assoc_matrix, clinical, options=options))
        subgroup = write_table(tables, tables_dir, "subgroup_cox", _subgroup_cox(outcome, clinical, options, module, label))
        subgroup_path = figures_dir / "subgroup_cox_forest.png"
        if "hr" in subgroup:
            subgroup["label"] = subgroup.subgroup.astype(str) + " · " + subgroup.level.astype(str)
            if forest_plot(subgroup, subgroup_path, f"{label} · clinical subgroups", label="label", subtitle="Unadjusted HR per cohort SD"):
                figures["subgroup_cox_forest"] = str(subgroup_path)
    if module == "single_gene":
        _single_gene_artifacts(matrix, score, clinical, samples, config, outcome, output_dir, tables_dir, figures_dir, label, analysis_level)
    if module == "publicdb":
        joined = align_clinical(clinical).drop(columns=["sample_id"], errors="ignore").reindex(matrix.columns)
        write_table(tables, tables_dir, "expression_clinical_manifest",
                    joined.assign(sample_id=matrix.columns, matrix_column=matrix.columns).reset_index(drop=True))
        _multi_cohort(outcome, clinical, score, stats, config, options, label, basis, tables_dir, figures_dir)
    if module in {"single_gene", "publicdb"}:
        compatibility = "single_gene_survival_proxy" if module == "single_gene" else "survival_proxy"
        write_table(tables, tables_dir, compatibility, [dict(feature=label, status=outcome.result.status,
                    reason=outcome.result.reason, primary_results="survival_results.tsv", logrank_p=outcome.result.logrank_p,
                    cox_hr=outcome.result.cox_hr, cox_hr_low=outcome.result.cox_hr_low, cox_hr_high=outcome.result.cox_hr_high)])
    return tables, figures, outcome.metadata
