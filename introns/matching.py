"""Expression matching of case and control introns or genes without replacement."""

import numpy as np



VARIABLES = ('log2_exon_umis_plus_1', 'log2_exon_cells_plus_1')


CALIPER = 0.5


def covariates(genes, keys=('exon', 'exon_cells')):
    return np.log2(np.array([[g[k] for k in keys] for g in genes], dtype=float).reshape(-1, len(keys)) + 1)


def describe(values):
    if len(values) == 0:
        return None
    return dict(min=float(np.min(values)), median=float(np.median(values)),
                mean=float(np.mean(values)), max=float(np.max(values)))


def caliper_options(x, y, caliper):
    """Exact caliper candidates, pruning by a sorted first covariate.

    Outward-rounded search bounds avoid losing floating-point boundary matches.
    Keep original control order to preserve deterministic distance/ID tie breaking.
    """
    order = np.argsort(y[:, 0], kind='stable')
    first = y[order, 0]
    lower = np.searchsorted(first, np.nextafter(x[:, 0] - caliper, -np.inf), side='left')
    upper = np.searchsorted(first, np.nextafter(x[:, 0] + caliper, np.inf), side='right')
    for point, lo, hi in zip(x, lower, upper):
        candidates = np.sort(order[lo:hi])
        yield candidates[np.all(np.abs(y[candidates] - point) <= caliper, axis=1)]


def match_groups(cases, controls, max_cases, seed, caliper=CALIPER, keys=('exon', 'exon_cells')):
    x_all, y = covariates(cases, keys), covariates(controls, keys)
    selected = np.arange(len(cases))
    if max_cases and len(cases) > max_cases:
        selected = np.sort(np.random.default_rng(seed).choice(selected, max_cases, replace=False))
    x = x_all[selected]
    options = list(caliper_options(x, y, caliper))
    order = sorted(range(len(x)), key=lambda i: (len(options[i]), cases[selected[i]]['gene_id']))
    used, matched, unmatched = set(), [], []
    for i in order:
        available = [j for j in options[i] if int(j) not in used]
        if not available:
            unmatched.append(dict(gene_id=cases[selected[i]]['gene_id'],
                                  reason='no_control_in_caliper' if not len(options[i]) else 'controls_already_used'))
            continue
        j = min(available, key=lambda j: (float(np.abs(x[i] - y[j]).sum()), controls[j]['gene_id']))
        used.add(int(j))
        matched.append((i, int(j)))
    pairs = [dict(case=cases[selected[i]], control=controls[j],
                  absolute_log2_differences=np.abs(x[i] - y[j]).tolist()) for i, j in matched]
    balance = {}
    names = VARIABLES if tuple(keys) == ('exon', 'exon_cells') else tuple(f'log2_{key}_plus_1' for key in keys)
    for k, variable in enumerate(names):
        sd = float(np.sqrt((np.var(x_all[:, k], ddof=1) + np.var(y[:, k], ddof=1)) / 2)) if min(len(x_all), len(y)) >= 2 else None
        before_a, before_b = x[:, k], y[:, k]
        after_a = np.array([x[i, k] for i, _ in matched])
        after_b = np.array([y[j, k] for _, j in matched])

        def smd(a, b):
            return float((np.mean(a) - np.mean(b)) / sd) if sd and len(a) and len(b) else None

        balance[variable] = dict(pre_match_pooled_sd=sd,
                                 before_smd=smd(before_a, before_b), after_smd=smd(after_a, after_b),
                                 before_case=describe(before_a), before_control=describe(before_b),
                                 after_case=describe(after_a), after_control=describe(after_b))
    passed = len(pairs) >= 20 and all(v['after_smd'] is not None and abs(v['after_smd']) < 0.1 for v in balance.values())
    return dict(eligible_cases=len(cases), eligible_controls=len(controls),
                cases_attempted=len(selected), cases_not_sampled=len(cases) - len(selected),
                matched_pairs=len(pairs), unmatched_cases=unmatched,
                unused_controls=len(controls) - len(used), matching_gate='PASS' if passed else 'REVIEW',
                balance=balance, pairs=pairs)
