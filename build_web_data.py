# -*- coding: utf-8 -*-
"""在线工具（calculator.html）与仿真演示（simulation.html）的嵌入数据 —— 由项目成品表生成

把权衡图与仿真演示需要的聚合数据写进 calculator.html 和 simulation.html 的标记区
（/* >>>WEB_DATA */ … /* <<<WEB_DATA */），页面保持单文件、离线可用。

数据（均为聚合值或操作记录，不含患者信息）：
  - 系数曲线：η₀ 网格（1.00–2.00，步长 0.01）× 策略 A–D 的中位相对残余与未覆盖批次数
      校准：outputs/1_校准/校准_系数曲线.csv（图 4 数据源，直接取聚合值）
      验证：outputs/2_验证/验证_逐批明细.csv 在本脚本内聚合，逐批数据不进页面
  - 仿真经验池：data/DES.csv 的单批患者数、注射服务时长、活度偏差、质控损耗
      （与 outputs/3_仿真/mc.py 的 load_data 同口径）；体重按性别压成 201 点分位数表
  - 常数：outputs/0_共享/校准常数.json

构建时断言：
  - 曲线上搜索的 99% / 95% 档 η₀,s 等于校准常数.json
  - 验证曲线在论文 η₀,s 处的未覆盖批次数等于 0 / 4 / 1 / 1（表 1）
  - 各经验池的规模与均值等于 mc.py 的 load_data()

用法：python subpackage/Code/build_web_data.py
"""

import csv
import heapq
import json
import math
import os

_HERE = os.path.dirname(os.path.abspath(__file__))        # 本目录 = subpackage/Code
PROJECT_ROOT = os.path.dirname(os.path.dirname(_HERE))
HTML_CALC = os.path.join(_HERE, 'tools', 'calculator.html')
HTML_SIM = os.path.join(_HERE, 'tools', 'simulation.html')
BEGIN = '/* >>>WEB_DATA */'
END = '/* <<<WEB_DATA */'

STRATEGIES = ('A', 'B', 'C', 'D')
ETA_GRID = [round(1.00 + 0.01 * i, 2) for i in range(101)]
BETA_GRID = [round(3.0 + 0.5 * i, 1) for i in range(11)]
TARGETS = (0.99, 0.95)
N_Q = 201                    # 体重分位数表点数（每性别）：体重为右偏的整数分布，51 点保不住均值


def _read(path):
    """读 CSV，列名去空格并兼容 BOM。"""
    with open(path, encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    return [{str(k).strip(): (v or '').strip() for k, v in r.items()} for r in rows]


def _path(*parts):
    return os.path.join(PROJECT_ROOT, *parts)


def calibration_curves(path):
    """校准系数曲线 → {策略: {mean: [...], unc: [...]}}（按 η₀ 网格排序）。

    99% 与 95% 两档由同一批数据算出，曲线相同；逐点核对后只取一档。
    """
    by_target = {t: {s: {} for s in STRATEGIES} for t in TARGETS}
    for r in _read(path):
        target = round(float(r['覆盖目标']), 2)
        eta = round(float(r['安全系数']), 2)
        by_target[target][r['策略']][eta] = (float(r['中位相对残余_%']),
                                           int(r['未覆盖批次数']))
    assert by_target[0.99] == by_target[0.95], '校准系数曲线：99% 与 95% 两档不一致'
    src = by_target[0.99]
    curves = {}
    for s in STRATEGIES:
        assert sorted(src[s]) == ETA_GRID, f'校准系数曲线：策略 {s} 的 η₀ 网格不完整'
        curves[s] = {'mean': [round(src[s][e][0], 2) for e in ETA_GRID],
                     'unc': [src[s][e][1] for e in ETA_GRID]}
    return curves


def validation_curves(path, eps0_bar):
    """验证队列在 η₀ 网格上的曲线（冻结校准的 ε̄(0)，决策量 = ε̄(0) + η₀·Ŝ）。"""
    rows = _read(path)
    truths = [float(r['实际需求_MBq']) for r in rows]
    curves = {}
    for s in STRATEGIES:
        est = [float(r[f'策略{s}_估计_MBq']) for r in rows]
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
    """曲线上达到覆盖率 ≥ target 的最小 η₀（与 eta0.py 的搜索同口径）。"""
    allow = int((1 - target) * n_batches + 1e-9)
    for eta, unc in zip(ETA_GRID, curve['unc']):
        if unc <= allow:
            return eta
    raise AssertionError(f'η₀ 网格内达不到覆盖目标 {target}')


def quantile_table(values, n=N_Q):
    """经验分布的分位数表（线性插值），用于替代逐例体重池。"""
    v = sorted(values)
    out = []
    for k in range(n):
        h = (len(v) - 1) * k / (n - 1)
        lo = int(h)
        hi = min(lo + 1, len(v) - 1)
        out.append(round(v[lo] + (v[hi] - v[lo]) * (h - lo), 1))
    return out


def sim_pools(path):
    """DES.csv 各列独立经验池，口径同 mc.py 的 load_data()。"""
    n_pool, male, female, tau, bias, qc = [], [], [], [], [], []
    for r in _read(path):
        if r['N']:
            n_pool.append(int(float(r['N'])))
        if r['weight']:
            (male if r['sex'] == '男' else female).append(float(r['weight']))
        if r['qc_loss_MBq']:
            qc.append(float(r['qc_loss_MBq']))
        if r['inj_dose_bias']:
            bias.append(float(r['inj_dose_bias'].rstrip('%')))
        if r['inj_interval_seconds']:
            tau.append(float(r['inj_interval_seconds']) / 60.0)

    assert len(n_pool) == 29, f'单批患者数池应为 29 个批次，实际 {len(n_pool)}'
    assert len(tau) == 400, f'注射服务时长池应为 400 例次，实际 {len(tau)}'
    assert abs(sum(tau) / len(tau) - 11.96) < 0.005, '注射服务时长均值应约为 11.96 min'
    assert len(qc) == 158, f'批次质控损耗池应为 158 个批次，实际 {len(qc)}'
    assert abs(sum(qc) / len(qc) - 105.73) < 0.005, '批次质控损耗均值应约为 105.73 MBq'
    assert (len(male), len(female)) == (2862, 2195), '体重池规模与 mc.py / 补充材料表 S1 不一致'

    wq = {'m': quantile_table(male), 'f': quantile_table(female)}
    for key, pool in (('m', male), ('f', female)):
        table = wq[key]
        table_mean = sum(a + b for a, b in zip(table, table[1:])) / 2 / (len(table) - 1)
        assert abs(table_mean - sum(pool) / len(pool)) < 0.1, \
            f'体重分位数表({"男" if key == "m" else "女"})的均值偏离经验池'

    # 体重直方图（30–120 kg，步长 5 kg，末箱含 >=115 kg）用于仿真页性别体重分布图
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
        'tau': round(sum(tau) / len(tau), 4),           # 计划注射间隔 τ̄（min）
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
        'biasPool': [round(x, 2) for x in sorted(bias)],  # 百分数，如 -5.82
        'qcPool': [round(x, 2) for x in sorted(qc)],
        'wq': wq,
    }


def _beta2_ppf(u, b):
    """Beta(2, b) 逆累积分布函数（解析 CDF + 54 步二分，精度达 float64 机器精度）。"""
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
    """单服务台调度：已到达患者中计划序号最小者优先（与 mc.schedule 完全同口径）。"""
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
    """构建 5 000 批蒙特卡罗仿真在各 β (3.0–8.0, 步长 0.5, 策略组 A/C) 下的安全系数权衡曲线，
    并与 DES_权衡曲线.csv 及 DES_敏感性.csv 逐项核对断言。"""
    lam = math.log(2.0) / half_life_min

    # 1. 读取基线 (β=5.0) 权衡曲线供核对
    base_by_eta = {}
    for r in _read(trade_path):
        if r['情景'] == '基线' and r['策略'] == 'A':
            base_by_eta[round(float(r['安全系数']), 2)] = (
                round(float(r['中位相对残余_%']), 2),
                int(float(r['缺药批次']))
            )

    # 2. 读取 DES_敏感性.csv 中各 β 的 η_s 与延迟中位数
    sens_ref = {0.99: {}, 0.95: {}}
    med_delay_by_beta = {}
    for r in _read(sens_path):
        if r['情景'] == 'tau-1min' or r['策略'] != 'A':
            continue
        t_cov = round(float(r['覆盖目标']), 2)
        b_val = round(float(r['β']), 1)
        if t_cov in sens_ref:
            sens_ref[t_cov][b_val] = round(float(r['η_s']), 2)
        med_delay_by_beta[b_val] = round(float(r['延迟中位_min']), 1)

    # 3. 从 DES 标准表重放各 β 下的 5,000 批实际需求，计算完整权衡曲线
    qc_map = {}
    for r in _read(_path('data', 'DES_批次抽样.csv')):
        qc_map[int(r['批次序号'])] = float(r['质控损耗抽样_MBq'])

    plan_by_batch = {}
    for r in _read(_path('data', 'DES_计划表.csv')):
        b_idx = int(r['批次序号'])
        plan_by_batch.setdefault(b_idx, []).append((
            int(r['患者序号']),
            float(r['计划注射时刻_min']),
            float(r['处方活度_MBq']),
            float(r['处方活度_校正_MBq']),
        ))

    exec_by_batch = {}
    for r in _read(_path('data', 'DES_标准执行表.csv')):
        b_idx = int(r['批次序号'])
        exec_by_batch.setdefault(b_idx, []).append((
            int(r['患者序号']),
            float(r['到达偏差分位_u']),
            float(r['服务时长_min']),
            float(r['剂量偏差_%']) / 100.0,
            float(r['衰减校正活度_MBq']),
        ))

    batch_ids = sorted(plan_by_batch.keys())
    m_batches = len(batch_ids)
    assert m_batches == 5000, f'DES 标准表应为 5000 批，实际 {m_batches}'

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
        # 核对 99% 与 95% 下的搜索结果与 DES_敏感性.csv 一致
        for target in TARGETS:
            found_eta = search_eta0(curve, target, m_batches)
            ref_eta = sens_ref[target][b_val]
            assert found_eta == ref_eta, (
                f'DES β={b_key} 在 {target:.0%} 档的曲线搜索值 {found_eta} ≠ DES_敏感性.csv {ref_eta}'
            )
        by_beta[b_key] = curve

    # 核对 β=5.0 与 DES_权衡曲线.csv 完全一致
    assert by_beta['5.0']['mean'] == [base_by_eta[e][0] for e in ETA_GRID], 'β=5.0 mean 与 DES_权衡曲线.csv 不一致'
    assert by_beta['5.0']['unc'] == [base_by_eta[e][1] for e in ETA_GRID], 'β=5.0 unc 与 DES_权衡曲线.csv 不一致'

    return {
        'M': m_batches,
        'mean': by_beta['5.0']['mean'],
        'unc': by_beta['5.0']['unc'],
        'byBeta': by_beta,
    }


def build():
    with open(_path('outputs', '0_共享', '校准常数.json'), encoding='utf-8') as f:
        const = json.load(f)
    eps0_bar = const['eps0_bar_MBq']
    k = const['n_batches']

    cal = calibration_curves(_path('outputs', '1_校准', '校准_系数曲线.csv'))
    val, n_val = validation_curves(_path('outputs', '2_验证', '验证_逐批明细.csv'), eps0_bar)

    # 曲线搜索结果须与校准一致（页面内置系数由曲线导出，不再硬编码）
    for target in TARGETS:
        for s in STRATEGIES:
            found = search_eta0(cal[s], target, k)
            ref = const['eta0'][f'{target:.2f}'][s]
            assert found == ref, \
                f'策略 {s} 在 {target:.0%} 档的曲线搜索值 {found} ≠ 校准值 {ref}'
    # 验证曲线在论文 η₀,s 处的未覆盖批次数（表 1：52 / 48 / 51 / 51 批覆盖）
    expected = {'A': 0, 'B': 4, 'C': 1, 'D': 1}
    for s in STRATEGIES:
        j = ETA_GRID.index(const['eta0']['0.99'][s])
        assert val[s]['unc'][j] == expected[s], f'验证曲线：策略 {s} 在 η₀ 处未覆盖批次数不符'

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
            _path('outputs', '3_仿真', 'DES_权衡曲线.csv'),
            _path('outputs', '3_仿真', 'DES_敏感性.csv'),
            eps0_bar,
            const['half_life_min'],
        ),
    }


def write_html(path, block):
    """把数据块写进目标 html 的标记区（标记区外的内容原样保留）。"""
    if not os.path.exists(path):
        return False
    with open(path, encoding='utf-8') as f:
        html = f.read()
    if BEGIN not in html or END not in html:
        raise SystemExit(f'{path} 中缺少标记区 {BEGIN} … {END}')
    head, rest = html.split(BEGIN, 1)
    _, tail = rest.split(END, 1)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(head + BEGIN + '\n' + block + '\n' + END + tail)
    return True


def main():
    data = build()
    calc_data = {k: data[k] for k in ('K', 'n', 'coef', 'qbar', 'eps0', 'half', 'eta', 'cal', 'val')}
    sim_data = {k: data[k] for k in ('coef', 'qbar', 'eps0', 'half', 'eta', 'sim', 'des')}
    calc_block = ('/* 由 build_web_data.py 生成，勿手改；重新校准后重跑该脚本 */\n'
                  'var WD = ' + json.dumps(calc_data, ensure_ascii=False, separators=(',', ':')) + ';')
    sim_block = ('/* 由 build_web_data.py 生成，勿手改；重新校准后重跑该脚本 */\n'
                 'var WD = ' + json.dumps(sim_data, ensure_ascii=False, separators=(',', ':')) + ';')

    write_html(HTML_CALC, calc_block)
    wrote_sim = write_html(HTML_SIM, sim_block)

    print('嵌入数据已写入 HTML：')
    print(f'  calculator.html 数据块 {len(calc_block.encode("utf-8")) / 1024:.1f} KB')
    if wrote_sim:
        print(f'  simulation.html 数据块 {len(sim_block.encode("utf-8")) / 1024:.1f} KB')
    print(f'  系数曲线  校准 K={data["K"]} / 验证 n={data["n"]}，η₀ 网格 {len(data["eta"])} 点')
    for target in TARGETS:
        line = '  '.join(f'{s}={search_eta0(data["cal"][s], target, data["K"]):.2f}' for s in STRATEGIES)
        print(f'  η₀ {target:.0%} 档  {line}')
    sim = data['sim']
    print(f'  仿真经验池  τ̄={sim["tau"]} min，服务时长 {len(sim["tauPool"])} 例次，'
          f'活度偏差 {len(sim["biasPool"])} 例次，质控损耗 {len(sim["qcPool"])} 批，'
          f'单批患者数 {len(sim["nPool"])} 批，体重分位数表 {len(sim["wq"]["m"])} 点/性别')


if __name__ == '__main__':
    main()
