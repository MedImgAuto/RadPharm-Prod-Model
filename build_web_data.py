# -*- coding: utf-8 -*-
"""Embedded data for the online tool (calculator.html) and simulation demo (simulation.html),
generated from the project's result tables.

Write the aggregated data needed by the trade-off chart and the simulation demo into the
marker blocks (/* >>>WEB_DATA */ ... /* <<<WEB_DATA */) of calculator.html and simulation.html,
keeping each page a single offline-capable file.

Data (all aggregated values or operation records; no patient information):
  - Coefficient curves: eta0 grid (1.00-2.00, step 0.01) x strategies A-D median relative
    residual and uncovered batch count
      Calibration: outputs/1_calibration/calibration_coefficient_curve.csv
                   (Figure 4 data source; aggregated values used directly)
      Validation: outputs/2_validation/validation_per_batch_detail.csv aggregated in this
                  script; per-batch data never enters the page
  - Simulation empirical pools: patients per batch, injection service time, activity
    deviation, and QC loss from data/DES.csv (same definitions as load_data() in
    outputs/3_simulation/mc.py); body weight compressed into 201-point quantile tables by sex
  - Constants: outputs/0_shared/calibration_constants.json

Build-time assertions:
  - The 99% / 95% eta0,s found by searching the curves equal calibration_constants.json
  - The uncovered batch counts at the paper's eta0,s on the validation curves equal
    0 / 4 / 1 / 1 (Table 1)
  - Each empirical pool's size and mean equal mc.py's load_data()

Usage: python subpackage/Code/build_web_data.py
"""

import csv
import heapq
import json
import math
import os

_HERE = os.path.dirname(os.path.abspath(__file__))        # this directory = subpackage/Code
PROJECT_ROOT = os.path.dirname(os.path.dirname(_HERE))
HTML_CALC = os.path.join(_HERE, 'tools', 'calculator.html')
HTML_SIM = os.path.join(_HERE, 'tools', 'simulation.html')
BEGIN = '/* >>>WEB_DATA */'
END = '/* <<<WEB_DATA */'

STRATEGIES = ('A', 'B', 'C', 'D')
ETA_GRID = [round(1.00 + 0.01 * i, 2) for i in range(101)]
BETA_GRID = [round(3.0 + 0.5 * i, 1) for i in range(11)]
TARGETS = (0.99, 0.95)
N_Q = 201                    # weight quantile table points per sex: weight is a right-skewed integer distribution; 51 points do not preserve the mean


def _read(path):
    """Read a CSV, strip column-name whitespace, and tolerate a BOM."""
    with open(path, encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    return [{str(k).strip(): (v or '').strip() for k, v in r.items()} for r in rows]


def _path(*parts):
    return os.path.join(PROJECT_ROOT, *parts)


def calibration_curves(path):
    """Calibration coefficient curves -> {strategy: {mean: [...], unc: [...]}} (sorted by eta0 grid).

    The 99% and 95% targets are computed from the same data and give identical curves;
    after checking every point, keep one target.
    """
    by_target = {t: {s: {} for s in STRATEGIES} for t in TARGETS}
    for r in _read(path):
        target = round(float(r['coverage_target']), 2)
        eta = round(float(r['safety_factor']), 2)
        by_target[target][r['strategy']][eta] = (float(r['median_relative_residual_pct']),
                                           int(r['uncovered_batches']))
    assert by_target[0.99] == by_target[0.95], 'calibration coefficient curve: 99% and 95% targets differ'
    src = by_target[0.99]
    curves = {}
    for s in STRATEGIES:
        assert sorted(src[s]) == ETA_GRID, f'calibration coefficient curve: strategy {s} has an incomplete eta0 grid'
        curves[s] = {'mean': [round(src[s][e][0], 2) for e in ETA_GRID],
                     'unc': [src[s][e][1] for e in ETA_GRID]}
    return curves


def validation_curves(path, eps0_bar):
    """Validation-cohort curves on the eta0 grid (frozen calibration eps0_bar; decision value = eps0_bar + eta0 * S_hat)."""
    rows = _read(path)
    truths = [float(r['actual_demand_MBq']) for r in rows]
    curves = {}
    for s in STRATEGIES:
        est = [float(r[f'strategy_{s}_estimate_MBq']) for r in rows]
        mean, unc = [], []
        for eta in ETA_GRID:
            res = [eps0_bar + eta * e - t for e, t in zip(est, truths)]
            unc.append(int(sum(x < 0 for x in res)))
            rels = sorted((x / t) * 100.0 for x, t in zip(res, truths))
            n_r = len(rels)
            med_val = rels[n_r // 2] if n_r % 2 == 1 else 0.5 * (rels[n_r // 2 - 1] + rels[n_r // 2])
            mean.append(round(med_val, 2))
        curves[s] = {'mean': mean, 'unc': unc}
    return curves, len(rows)


def search_eta0(curve, target, n_batches):
    """Smallest eta0 on the curve that reaches coverage >= target (same definition as the search in eta0.py)."""
    allow = int((1 - target) * n_batches + 1e-9)
    for eta, unc in zip(ETA_GRID, curve['unc']):
        if unc <= allow:
            return eta
    raise AssertionError(f'cannot reach coverage target {target}')


def quantile_table(values, n=N_Q):
    """Quantile table of the empirical distribution (linear interpolation), replacing the per-patient weight pool."""
    v = sorted(values)
    out = []
    for k in range(n):
        h = (len(v) - 1) * k / (n - 1)
        lo = int(h)
        hi = min(lo + 1, len(v) - 1)
        out.append(round(v[lo] + (v[hi] - v[lo]) * (h - lo), 1))
    return out


def sim_pools(path):
    """Independent empirical pools for each DES.csv column, with the same definitions as load_data() in mc.py."""
    n_pool, male, female, tau, bias, qc = [], [], [], [], [], []
    for r in _read(path):
        if r['N']:
            n_pool.append(int(float(r['N'])))
        if r['weight']:
            (male if r['sex'] == 'male' else female).append(float(r['weight']))
        if r['qc_loss_MBq']:
            qc.append(float(r['qc_loss_MBq']))
        if r['inj_dose_bias']:
            bias.append(float(r['inj_dose_bias'].rstrip('%')))
        if r['inj_interval_seconds']:
            tau.append(float(r['inj_interval_seconds']) / 60.0)

    assert len(n_pool) == 29, f'patients-per-batch pool should contain 29 batches, got {len(n_pool)}'
    assert len(tau) == 400, f'injection service-time pool should contain 400 cases, got {len(tau)}'
    assert abs(sum(tau) / len(tau) - 11.96) < 0.005, 'mean injection service time should be about 11.96 min'
    assert len(qc) == 158, f'batch QC-loss pool should contain 158 batches, got {len(qc)}'
    assert abs(sum(qc) / len(qc) - 105.73) < 0.005, 'mean batch QC loss should be about 105.73 MBq'
    assert (len(male), len(female)) == (2862, 2195), 'weight-pool sizes do not match mc.py / Supplementary Table S1'

    wq = {'m': quantile_table(male), 'f': quantile_table(female)}
    for key, pool in (('m', male), ('f', female)):
        table = wq[key]
        table_mean = sum(a + b for a, b in zip(table, table[1:])) / 2 / (len(table) - 1)
        assert abs(table_mean - sum(pool) / len(pool)) < 0.1, \
            f'weight quantile table ({"male" if key == "m" else "female"}) mean deviates from the empirical pool'

    # weight histogram (30-120 kg, step 5 kg, last bin includes >=115 kg) for the sex-by-weight chart on the simulation page
    bins = list(range(30, 120, 5))
    def hist_counts(vals):
        c = [0] * (len(bins) - 1)
        for v in vals:
            idx = int((v - bins[0]) // 5)
            idx = max(0, min(len(c) - 1, idx))
            c[idx] += 1
        return [round(x / len(vals) * 100, 2) for x in c]

    s_male = sorted(male)
    s_female = sorted(female)
    return {
        'tau': round(sum(tau) / len(tau), 4),           # planned injection interval tau_bar (min)
        'pMale': round(len(male) / (len(male) + len(female)), 4),
        'nMale': len(male),
        'nFemale': len(female),
        'meanMale': round(sum(male) / len(male), 1),
        'meanFemale': round(sum(female) / len(female), 1),
        'medMale': round(s_male[len(s_male) // 2], 1),
        'medFemale': round(s_female[len(s_female) // 2], 1),
        'wBins': bins,
        'wHistM': hist_counts(male),
        'wHistF': hist_counts(female),
        'nPool': sorted(n_pool),
        'tauPool': [round(x, 2) for x in sorted(tau)],
        'biasPool': [round(x, 2) for x in sorted(bias)],  # percentage, e.g. -5.82
        'qcPool': [round(x, 2) for x in sorted(qc)],
        'wq': wq,
    }


def _beta2_ppf(u, b):
    """Inverse CDF of Beta(2, b) (analytic CDF + 54-step bisection; float64 machine precision)."""
    lo, hi = 0.0, 1.0
    b1 = b + 1.0
    for _ in range(54):
        mid = 0.5 * (lo + hi)
        y = 1.0 - mid
        cdf = b1 * (1.0 - y ** b) - b * (1.0 - y ** b1)
        if cdf < u:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _schedule_single(arrival, service):
    """Single-server scheduling: among arrived patients, the smallest planned index goes first (identical to mc.schedule)."""
    n = len(arrival)
    t_inj = [0.0] * n
    order = sorted(range(n), key=lambda i: (arrival[i], i))
    heap = []
    ptr = 0
    current = 0.0
    served = 0
    while served < n:
        while ptr < n and arrival[order[ptr]] <= current:
            heapq.heappush(heap, order[ptr])
            ptr += 1
        if not heap:
            current = max(0.0, arrival[order[ptr]])
            continue
        i = heapq.heappop(heap)
        t_inj[i] = current
        current += service[i]
        served += 1
    return t_inj


def des_tradeoff(trade_path, sens_path, eps0_bar, half_life_min):
    """Build the safety-factor trade-off curves for the 5,000-batch Monte Carlo simulation at
    each beta (3.0-8.0, step 0.5, strategy group A/C), and assert every item against
    DES_tradeoff_curve.csv and DES_sensitivity.csv."""
    lam = math.log(2.0) / half_life_min

    # 1. read the baseline (beta=5.0) trade-off curve for cross-checking
    base_by_eta = {}
    for r in _read(trade_path):
        if r['scenario'] == 'baseline' and r['strategy'] == 'A':
            base_by_eta[round(float(r['safety_factor']), 2)] = (
                round(float(r['median_relative_residual_pct']), 2),
                int(float(r['shortage_batches']))
            )

    # 2. read eta_s and median delay for each beta from DES_sensitivity.csv
    sens_ref = {0.99: {}, 0.95: {}}
    med_delay_by_beta = {}
    for r in _read(sens_path):
        if r['scenario'] == 'tau-1min' or r['strategy'] != 'A':
            continue
        t_cov = round(float(r['coverage_target']), 2)
        b_val = round(float(r['β']), 1)
        if t_cov in sens_ref:
            sens_ref[t_cov][b_val] = round(float(r['η_s']), 2)
        med_delay_by_beta[b_val] = round(float(r['median_delay_min']), 1)

    # 3. replay the 5,000-batch actual demand at each beta from the DES standard tables and compute the full trade-off curves
    qc_map = {}
    for r in _read(_path('data', 'DES_batch_sampling.csv')):
        qc_map[int(r['batch_id'])] = float(r['qc_loss_sample_MBq'])

    plan_by_batch = {}
    for r in _read(_path('data', 'DES_schedule.csv')):
        b_idx = int(r['batch_id'])
        plan_by_batch.setdefault(b_idx, []).append((
            int(r['patient_id']),
            float(r['planned_injection_time_min']),
            float(r['prescribed_activity_MBq']),
            float(r['prescribed_activity_corrected_MBq']),
        ))

    exec_by_batch = {}
    for r in _read(_path('data', 'DES_standard_execution.csv')):
        b_idx = int(r['batch_id'])
        exec_by_batch.setdefault(b_idx, []).append((
            int(r['patient_id']),
            float(r['arrival_deviation_quantile_u']),
            float(r['service_duration_min']),
            float(r['dose_deviation_pct']) / 100.0,
            float(r['decay_corrected_activity_MBq']),
        ))

    batch_ids = sorted(plan_by_batch.keys())
    m_batches = len(batch_ids)
    assert m_batches == 5000, f'DES standard tables should contain 5000 batches, got {m_batches}'

    est_a = []
    batch_records = []
    base_actual = []
    for b_idx in batch_ids:
        p_rows = sorted(plan_by_batch[b_idx], key=lambda x: x[0])
        e_rows = sorted(exec_by_batch[b_idx], key=lambda x: x[0])
        est_a.append(sum(x[3] for x in p_rows))
        qc_val = qc_map[b_idx]
        base_actual.append(sum(x[4] for x in e_rows) + qc_val)
        t_plan = [x[1] for x in p_rows]
        act_doses = [p[2] * (1.0 + e[3]) for p, e in zip(p_rows, e_rows)]
        u_arr = [e[1] for e in e_rows]
        tau_arr = [e[2] for e in e_rows]
        batch_records.append((t_plan, act_doses, u_arr, tau_arr, qc_val))

    try:
        from scipy.stats import beta as _scipy_beta
        import numpy as _np
        _has_scipy = True
    except ImportError:
        _has_scipy = False

    by_beta = {}
    for b_val in BETA_GRID:
        b_key = f'{b_val:.1f}'
        if abs(b_val - 5.0) < 1e-9:
            actuals = base_actual
        else:
            actuals = []
            if _has_scipy:
                all_u = _np.array([u for rec in batch_records for u in rec[2]])
                all_delta = -30.0 + 90.0 * _scipy_beta.ppf(all_u, 2.0, b_val)
                ptr = 0
                for t_plan, act_doses, u_arr, tau_arr, qc_val in batch_records:
                    n_p = len(u_arr)
                    arrival = [t_plan[i] + float(all_delta[ptr + i]) for i in range(n_p)]
                    ptr += n_p
                    t_inj = _schedule_single(arrival, tau_arr)
                    q_real = sum(d * math.exp(lam * ti) for d, ti in zip(act_doses, t_inj)) + qc_val
                    actuals.append(q_real)
            else:
                for t_plan, act_doses, u_arr, tau_arr, qc_val in batch_records:
                    arrival = [tp - 30.0 + 90.0 * _beta2_ppf(u, b_val) for tp, u in zip(t_plan, u_arr)]
                    t_inj = _schedule_single(arrival, tau_arr)
                    q_real = sum(d * math.exp(lam * ti) for d, ti in zip(act_doses, t_inj)) + qc_val
                    actuals.append(q_real)

        mean_arr, unc_arr = [], []
        for eta in ETA_GRID:
            unc_cnt = 0
            rels = []
            for sh, act in zip(est_a, actuals):
                res = eps0_bar + eta * sh - act
                if res < 0.0:
                    unc_cnt += 1
                rels.append((res / act) * 100.0)
            rels.sort()
            med_val = rels[m_batches // 2] if m_batches % 2 == 1 else 0.5 * (rels[m_batches // 2 - 1] + rels[m_batches // 2])
            mean_arr.append(round(med_val, 2))
            unc_arr.append(unc_cnt)

        curve = {
            'mean': mean_arr,
            'unc': unc_arr,
            'medDelay': med_delay_by_beta[b_val],
        }
        # check that the search results at 99% and 95% match DES_sensitivity.csv
        for target in TARGETS:
            found_eta = search_eta0(curve, target, m_batches)
            ref_eta = sens_ref[target][b_val]
            assert found_eta == ref_eta, (
                f'DES β={b_key} at {target:.0%} curve search value {found_eta} != DES_sensitivity.csv {ref_eta}'
            )
        by_beta[b_key] = curve

    # check that beta=5.0 matches DES_tradeoff_curve.csv exactly
    assert by_beta['5.0']['mean'] == [base_by_eta[e][0] for e in ETA_GRID], 'beta=5.0 mean does not match DES_tradeoff_curve.csv'
    assert by_beta['5.0']['unc'] == [base_by_eta[e][1] for e in ETA_GRID], 'beta=5.0 unc does not match DES_tradeoff_curve.csv'

    return {
        'M': m_batches,
        'mean': by_beta['5.0']['mean'],
        'unc': by_beta['5.0']['unc'],
        'byBeta': by_beta,
    }


def build():
    with open(_path('outputs', '0_shared', 'calibration_constants.json'), encoding='utf-8') as f:
        const = json.load(f)
    eps0_bar = const['eps0_bar_MBq']
    k = const['n_batches']

    cal = calibration_curves(_path('outputs', '1_calibration', 'calibration_coefficient_curve.csv'))
    val, n_val = validation_curves(_path('outputs', '2_validation', 'validation_per_batch_detail.csv'), eps0_bar)

    # curve search results must match the calibration (page coefficients are derived from the curves, not hard-coded)
    for target in TARGETS:
        for s in STRATEGIES:
            found = search_eta0(cal[s], target, k)
            ref = const['eta0'][f'{target:.2f}'][s]
            assert found == ref, \
                f'strategy {s} at {target:.0%} curve search value {found} != calibration value {ref}'
    # uncovered batch counts on the validation curves at the paper's eta0,s (Table 1: 52 / 48 / 51 / 51 batches covered)
    expected = {'A': 0, 'B': 4, 'C': 1, 'D': 1}
    for s in STRATEGIES:
        j = ETA_GRID.index(const['eta0']['0.99'][s])
        assert val[s]['unc'][j] == expected[s], f'validation curve: strategy {s} uncovered batch count at eta0 does not match'

    return {
        'K': k, 'n': n_val,
        'coef': const['dose_coef_MBq_per_kg'],
        'qbar': const['q_bar_MBq'],
        'eps0': round(eps0_bar, 2),
        'half': const['half_life_min'],
        'eta': ETA_GRID,
        'cal': {s: {'mean': cal[s]['mean'], 'unc': cal[s]['unc']} for s in STRATEGIES},
        'val': {s: {'mean': val[s]['mean'], 'unc': val[s]['unc']} for s in STRATEGIES},
        'sim': sim_pools(_path('data', 'DES.csv')),
        'des': des_tradeoff(
            _path('outputs', '3_simulation', 'DES_tradeoff_curve.csv'),
            _path('outputs', '3_simulation', 'DES_sensitivity.csv'),
            eps0_bar,
            const['half_life_min'],
        ),
    }


def write_html(path, block):
    """Write the data block into the target HTML marker block (content outside the markers is preserved verbatim)."""
    if not os.path.exists(path):
        return False
    with open(path, encoding='utf-8') as f:
        html = f.read()
    if BEGIN not in html or END not in html:
        raise SystemExit(f'{path} is missing the marker block {BEGIN} … {END}')
    head, rest = html.split(BEGIN, 1)
    _, tail = rest.split(END, 1)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(head + BEGIN + '\n' + block + '\n' + END + tail)
    return True


def main():
    data = build()
    calc_data = {k: data[k] for k in ('K', 'n', 'coef', 'qbar', 'eps0', 'half', 'eta', 'cal', 'val')}
    sim_data = {k: data[k] for k in ('coef', 'qbar', 'eps0', 'half', 'eta', 'sim', 'des')}
    calc_block = ('/* Generated by build_web_data.py; do not edit manually. Re-run after recalibration. */\n'
                  'var WD = ' + json.dumps(calc_data, ensure_ascii=False, separators=(',', ':')) + ';')
    sim_block = ('/* Generated by build_web_data.py; do not edit manually. Re-run after recalibration. */\n'
                 'var WD = ' + json.dumps(sim_data, ensure_ascii=False, separators=(',', ':')) + ';')

    write_html(HTML_CALC, calc_block)
    wrote_sim = write_html(HTML_SIM, sim_block)

    print('Embedded data written to HTML:')
    print(f'  calculator.html data block {len(calc_block.encode("utf-8")) / 1024:.1f} KB')
    if wrote_sim:
        print(f'  simulation.html data block {len(sim_block.encode("utf-8")) / 1024:.1f} KB')
    print(f'  coefficient curves: calibration K={data["K"]} / validation n={data["n"]}, eta0 grid {len(data["eta"])} points')
    for target in TARGETS:
        line = '  '.join(f'{s}={search_eta0(data["cal"][s], target, data["K"]):.2f}' for s in STRATEGIES)
        print(f'  η₀ {target:.0%} target  {line}')
    sim = data['sim']
    print(f'  simulation empirical pools: tau_bar={sim["tau"]} min, service time {len(sim["tauPool"])} cases, '
          f'activity deviation {len(sim["biasPool"])} cases, QC loss {len(sim["qcPool"])} batches, '
          f'patients per batch {len(sim["nPool"])} batches, weight quantile table {len(sim["wq"]["m"])} points/sex')


if __name__ == '__main__':
    main()
