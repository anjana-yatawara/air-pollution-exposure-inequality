import pandas as pd, numpy as np, sys, os, time
from scipy import stats
OUT = 'outputs'
os.makedirs(OUT, exist_ok=True)

def compute_rank_midpoints(pi):
    J = len(pi)
    pi = np.array(pi, dtype=float)
    pi_reversed = pi[::-1]
    R_reversed = np.zeros(J)
    cumsum = 0.0
    for g in range(J):
        R_reversed[g] = cumsum + pi_reversed[g] / 2.0
        cumsum += pi_reversed[g]
    R = R_reversed[::-1]
    return R

def compute_all_metrics(pi, mu):
    pi = np.array(pi, dtype=float)
    mu = np.array(mu, dtype=float)
    J = len(pi)
    assert abs(pi.sum() - 1.0) < 1e-10, f'pi must sum to 1, got {pi.sum()}'
    assert all(pi > 0), 'All pi must be positive'
    assert all(mu > 0), 'All mu must be positive (for Theil/MLD)'
    mu_bar = np.sum(pi * mu)
    R = compute_rank_midpoints(pi)
    R_bar = np.sum(pi * R)
    R_tilde = R - R_bar
    mu_tilde = mu - mu_bar
    Var_R = np.sum(pi * R_tilde ** 2)
    Delta = mu[0] - mu[-1]
    Ratio = mu[0] / mu[-1]
    Cov_R_mu = np.sum(pi * R_tilde * mu_tilde)
    SII = Cov_R_mu / Var_R
    RII = SII / mu_bar
    RCI = 2.0 / mu_bar * np.sum(pi * (2 * R - 1) * mu)
    BGV = np.sum(pi * mu_tilde ** 2)
    BGSD = np.sqrt(BGV)
    TI = np.sum(pi * (mu / mu_bar) * np.log(mu / mu_bar))
    MLD = np.sum(pi * np.log(mu_bar / mu))
    MGR = np.nan
    if J == 3:
        mu_M_pred = mu_bar + SII * (R[1] - 0.5)
        MGR = (mu[1] - mu_M_pred) / mu_bar
    RCI_check = 4.0 * Var_R * RII
    rci_error = abs(RCI - RCI_check)
    rbar_error = abs(R_bar - 0.5)
    return {'mu_bar': mu_bar, 'Delta': Delta, 'Ratio': Ratio, 'SII': SII, 'RII': RII, 'RCI': RCI, 'BGV': BGV, 'BGSD': BGSD, 'Theil': TI, 'MLD': MLD, 'MGR': MGR, 'Var_R': Var_R, 'R_bar': R_bar, '_rci_check_error': rci_error, '_rbar_check_error': rbar_error}

def run_verification():
    results = []
    tol = 1e-12
    m = compute_all_metrics([0.3, 0.4, 0.3], [10, 10, 10])
    checks = [('T1a: SII=0 at equality', abs(m['SII']) < tol), ('T1b: Delta=0', abs(m['Delta']) < tol), ('T1c: Ratio=1', abs(m['Ratio'] - 1.0) < tol), ('T1d: BGV=0', abs(m['BGV']) < tol), ('T1e: MGR=0', abs(m['MGR']) < tol), ('T1f: Theil=0', abs(m['Theil']) < tol), ('T1g: MLD=0', abs(m['MLD']) < tol), ('T1h: RCI=0', abs(m['RCI']) < tol)]
    results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [15, 10, 5])
    checks = [('T2a: SII>0 monotone', m['SII'] > 0), ('T2b: Delta>0', m['Delta'] > 0), ('T2c: Ratio>1', m['Ratio'] > 1), ('T2d: RCI>0 (disadvantaged more exposed)', m['RCI'] > 0)]
    results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [5, 10, 15])
    checks = [('T3a: SII<0 reverse', m['SII'] < 0), ('T3b: Delta<0', m['Delta'] < 0), ('T3c: Ratio<1', m['Ratio'] < 1)]
    results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [10, 15, 10])
    checks = [('T4a: SII=0 symmetric bump', abs(m['SII']) < tol), ('T4b: Delta=0', abs(m['Delta']) < tol), ('T4c: BGV>0 (dispersion exists)', m['BGV'] > 0), ('T4d: MGR>0 (middle above gradient)', m['MGR'] > 0)]
    results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [10, 5, 10])
    checks = [('T5a: MGR<0 (middle below gradient)', m['MGR'] < 0)]
    results.extend(checks)
    for pi in [[0.2, 0.3, 0.5], [0.1, 0.8, 0.1], [0.33, 0.34, 0.33]]:
        m = compute_all_metrics(pi, [10, 10, 10])
        checks = [(f'T6: R_bar=0.5 for pi={pi}', abs(m['R_bar'] - 0.5) < tol)]
        results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [12, 8, 5])
    checks = [('T7: RCI = 4*Var_R*RII', m['_rci_check_error'] < tol)]
    results.extend(checks)
    m1 = compute_all_metrics([0.3, 0.4, 0.3], [15, 10, 5])
    m2 = compute_all_metrics([0.3, 0.4, 0.3], [115, 110, 105])
    checks = [('T8: SII translation invariant', abs(m1['SII'] - m2['SII']) < tol)]
    results.extend(checks)
    m1 = compute_all_metrics([0.3, 0.4, 0.3], [15, 10, 5])
    m2 = compute_all_metrics([0.3, 0.4, 0.3], [30, 20, 10])
    checks = [('T9: RII scale invariant', abs(m1['RII'] - m2['RII']) < tol)]
    results.extend(checks)
    eps = 1e-10
    m = compute_all_metrics([0.5 - eps / 2, eps, 0.5 - eps / 2], [15, 10, 5])
    checks = [('T10: SII ≈ 2*Delta (two-group limit)', abs(m['SII'] - 2 * m['Delta']) < 0.01)]
    results.extend(checks)
    m = compute_all_metrics([0.2] * 5, [20, 16, 12, 8, 4])
    checks = [('T11a: SII>0 for J=5 monotone', m['SII'] > 0), ('T11b: R_bar=0.5 for J=5', abs(m['R_bar'] - 0.5) < tol), ('T11c: RCI=4*Var_R*RII for J=5', m['_rci_check_error'] < tol), ('T11d: MGR=NaN for J=5', np.isnan(m['MGR']))]
    results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [10, 10, 10])
    checks = [('T12a: Theil=0 at equality', abs(m['Theil']) < tol), ('T12b: MLD=0 at equality', abs(m['MLD']) < tol)]
    results.extend(checks)
    m = compute_all_metrics([0.3, 0.4, 0.3], [15, 10, 5])
    checks = [('T12c: Theil>0 when unequal', m['Theil'] > 0), ('T12d: MLD>0 when unequal', m['MLD'] > 0)]
    results.extend(checks)
    n_pass = sum((1 for _, p in results if p))
    n_total = len(results)
    report = []
    report.append('=' * 60)
    report.append('VERIFICATION REPORT')
    report.append('=' * 60)
    for name, passed in results:
        status = 'PASS' if passed else '**FAIL**'
        report.append(f'  [{status}] {name}')
    report.append(f'\n  {n_pass}/{n_total} tests passed')
    if n_pass < n_total:
        report.append('\n  *** VERIFICATION FAILED — ABORTING ***')
        print('\n'.join(report))
        sys.exit(1)
    else:
        report.append('\n  All tests passed. Proceeding with real data.')
    report_text = '\n'.join(report)
    print(report_text)
    with open(os.path.join(OUT, 'verification_report.txt'), 'w') as f:
        f.write(report_text)
    return True

def process_data(input_file):
    df = pd.read_csv(input_file)
    df = df[(df.year >= 2000) & (df.year <= 2023)].copy()
    df = df[df.pollutant != 'CO']

    def check_min_pi(row):
        J = int(row.J)
        for g in range(1, J + 1):
            pi = row[f'pi_{g}']
            if pd.isna(pi) or pi < 0.03:
                return False
        return True
    df = df[df.apply(check_min_pi, axis=1)].copy()
    print(f'After filters: {len(df)} observations')
    records = []
    errors = 0
    for idx, row in df.iterrows():
        J = int(row.J)
        pi = [row[f'pi_{g}'] for g in range(1, J + 1)]
        mu = [row[f'mu_{g}'] for g in range(1, J + 1)]
        if any((m <= 0 for m in mu)):
            errors += 1
            continue
        try:
            m = compute_all_metrics(pi, mu)
        except Exception as e:
            errors += 1
            continue
        rec = {'state_fips': row.state_fips, 'state_name': row.state_name, 'year': int(row.year), 'pollutant': row.pollutant, 'scheme': row.scheme, 'J': J, 'n_counties': int(row.n_counties)}
        for g in range(1, J + 1):
            rec[f'pi_{g}'] = row[f'pi_{g}']
            rec[f'mu_{g}'] = row[f'mu_{g}']
            rec[f'mean_mhi_{g}'] = row.get(f'mean_mhi_{g}', np.nan)
            for race_col in ['pct_white', 'pct_black', 'pct_hispanic']:
                rec[f'{race_col}_{g}'] = row.get(f'{race_col}_{g}', np.nan)
        for key in ['mu_bar', 'Delta', 'Ratio', 'SII', 'RII', 'RCI', 'BGV', 'BGSD', 'Theil', 'MLD', 'MGR', 'Var_R']:
            rec[key] = m[key]
        records.append(rec)
    print(f'Computed metrics for {len(records)} observations ({errors} errors)')
    result = pd.DataFrame(records)
    return result

def generate_outputs(metrics):
    metrics.to_csv(os.path.join(OUT, 'metrics_all.csv'), index=False)
    primary = metrics[metrics.scheme == '30_70'].copy()
    summary = []
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = primary[primary.pollutant == poll]
        if len(sub) == 0:
            continue
        summary.append({'Pollutant': poll, 'N_obs': len(sub), 'N_states': sub.state_fips.nunique(), 'Years': f'{int(sub.year.min())}-{int(sub.year.max())}', 'Mean_SII': sub.SII.mean(), 'Median_SII': sub.SII.median(), 'Mean_RII': sub.RII.mean(), 'Median_RII': sub.RII.median(), 'Pct_SII_positive': (sub.SII > 0).mean() * 100, 'Pct_Delta_positive': (sub.Delta > 0).mean() * 100, 'Mean_Delta': sub.Delta.mean(), 'Mean_Ratio': sub.Ratio.mean(), 'Mean_RCI': sub.RCI.mean(), 'Mean_BGV': sub.BGV.mean(), 'Mean_BGSD': sub.BGSD.mean(), 'Mean_Theil': sub.Theil.mean(), 'Mean_MLD': sub.MLD.mean(), 'Mean_MGR': sub.MGR.mean(), 'Median_MGR': sub.MGR.median(), 'Pct_MGR_gt_002': (sub.MGR.abs() > 0.02).mean() * 100})
    summary_df = pd.DataFrame(summary)
    summary_df.to_csv(os.path.join(OUT, 'summary_national.csv'), index=False)
    print('\n' + '=' * 60)
    print('NATIONAL SUMMARY (30/70 scheme)')
    print('=' * 60)
    print(summary_df.to_string(index=False))
    pm = primary[primary.pollutant == 'PM2.5']
    state_pm = pm.groupby(['state_fips', 'state_name']).agg(N_years=('year', 'count'), Mean_RII=('RII', 'mean'), Mean_SII=('SII', 'mean'), Mean_Delta=('Delta', 'mean'), Mean_Ratio=('Ratio', 'mean'), Mean_MGR=('MGR', 'mean'), Mean_BGSD=('BGSD', 'mean'), Pct_SII_pos=('SII', lambda x: (x > 0).mean() * 100), Pct_years_sig=('SII', lambda x: np.nan)).reset_index().sort_values('Mean_RII', ascending=False)
    state_pm.to_csv(os.path.join(OUT, 'state_rankings_pm25.csv'), index=False)
    print('\n' + '=' * 60)
    print('PM2.5 STATE RANKINGS (by Mean RII)')
    print('=' * 60)
    print('\nTop 10 (Low-income MORE exposed):')
    print(state_pm.head(10)[['state_name', 'Mean_RII', 'Mean_Delta', 'Mean_MGR', 'N_years', 'Pct_SII_pos']].to_string(index=False))
    print('\nBottom 10 (High-income MORE exposed):')
    print(state_pm.tail(10)[['state_name', 'Mean_RII', 'Mean_Delta', 'Mean_MGR', 'N_years', 'Pct_SII_pos']].to_string(index=False))
    print('\n' + '=' * 60)
    print('MGR DIAGNOSTIC')
    print('=' * 60)
    j3 = primary[primary.J == 3]
    mgr_data = []
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = j3[j3.pollutant == poll]
        if len(sub) == 0:
            continue
        n_total = len(sub)
        mono_up = ((sub.mu_1 >= sub.mu_2) & (sub.mu_2 >= sub.mu_3)).sum()
        mono_down = ((sub.mu_1 <= sub.mu_2) & (sub.mu_2 <= sub.mu_3)).sum()
        mid_high = ((sub.mu_2 > sub.mu_1) & (sub.mu_2 > sub.mu_3)).sum()
        mid_low = ((sub.mu_2 < sub.mu_1) & (sub.mu_2 < sub.mu_3)).sum()
        agree = (sub.SII > 0) & (sub.Delta > 0) | (sub.SII < 0) & (sub.Delta < 0) | (sub.SII == 0) & (sub.Delta == 0)
        mgr_data.append({'Pollutant': poll, 'N': n_total, 'Pct_monotone': 100 * (mono_up + mono_down) / n_total, 'Pct_monotone_up': 100 * mono_up / n_total, 'Pct_monotone_down': 100 * mono_down / n_total, 'Pct_mid_highest': 100 * mid_high / n_total, 'Pct_mid_lowest': 100 * mid_low / n_total, 'Pct_MGR_gt_002': 100 * (sub.MGR.abs() > 0.02).sum() / n_total, 'Mean_abs_MGR': sub.MGR.abs().mean(), 'Pct_SII_Delta_agree': 100 * agree.sum() / n_total})
    mgr_df = pd.DataFrame(mgr_data)
    mgr_df.to_csv(os.path.join(OUT, 'mgr_diagnostic.csv'), index=False)
    print(mgr_df.to_string(index=False))
    print(f'\n{100 - mgr_df.Pct_monotone.mean():.0f}% of profiles are NON-MONOTONE')
    print(f'SII and Δ agree on sign {mgr_df.Pct_SII_Delta_agree.mean():.0f}% of the time')
    metric_cols = ['Delta', 'Ratio', 'SII', 'RII', 'RCI', 'BGSD', 'Theil', 'MGR']
    corr = primary[metric_cols].corr().round(3)
    corr.to_csv(os.path.join(OUT, 'metric_correlations.csv'))
    print('\n' + '=' * 60)
    print('METRIC CORRELATION MATRIX')
    print('=' * 60)
    print(corr.to_string())
    trends = []
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        for st in primary[primary.pollutant == poll].state_fips.unique():
            sub = primary[(primary.pollutant == poll) & (primary.state_fips == st)].sort_values('year')
            if len(sub) < 10:
                continue
            name = sub.state_name.iloc[0]
            x = sub.year.values - sub.year.mean()
            y = sub.RII.values
            if len(x) > 2 and np.std(x) > 0:
                slope, intercept, r_value, p_value, std_err = stats.linregress(x, y)
                if p_value < 0.05:
                    direction = 'Worsening' if slope > 0 else 'Improving'
                else:
                    direction = 'Stable'
                trends.append({'state_fips': st, 'state_name': name, 'pollutant': poll, 'n_years': len(sub), 'RII_slope': slope, 'RII_slope_se': std_err, 'p_value': p_value, 'direction': direction, 'mean_RII': y.mean(), 'mean_MGR': sub.MGR.mean()})
    trends_df = pd.DataFrame(trends)
    trends_df.to_csv(os.path.join(OUT, 'temporal_trends.csv'), index=False)
    print('\n' + '=' * 60)
    print('TEMPORAL TRENDS')
    print('=' * 60)
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = trends_df[trends_df.pollutant == poll]
        if len(sub) == 0:
            continue
        imp = (sub.direction == 'Improving').sum()
        stab = (sub.direction == 'Stable').sum()
        wors = (sub.direction == 'Worsening').sum()
        print(f'  {poll:6s}: {imp} improving, {stab} stable, {wors} worsening (of {len(sub)} states)')
    race_data = []
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = primary[(primary.pollutant == poll) & primary.pct_white_1.notna()]
        if len(sub) == 0:
            continue
        for g, label in [(1, 'Low income'), (2, 'Middle'), (3, 'High income')]:
            race_data.append({'Pollutant': poll, 'Income_group': label, 'Group_num': g, 'Mean_pct_white': sub[f'pct_white_{g}'].mean(), 'Mean_pct_black': sub[f'pct_black_{g}'].mean(), 'Mean_pct_hispanic': sub[f'pct_hispanic_{g}'].mean(), 'Mean_pct_minority': 100 - sub[f'pct_white_{g}'].mean()})
    race_df = pd.DataFrame(race_data)
    race_df.to_csv(os.path.join(OUT, 'race_composition.csv'), index=False)
    print('\n' + '=' * 60)
    print('RACIAL COMPOSITION OF INCOME GROUPS')
    print('=' * 60)
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = race_df[race_df.Pollutant == poll]
        if len(sub) == 0:
            continue
        print(f'\n  {poll}:')
        for _, r in sub.iterrows():
            print(f'    {r.Income_group:12s}: White={r.Mean_pct_white:.1f}%, Black={r.Mean_pct_black:.1f}%, Hispanic={r.Mean_pct_hispanic:.1f}%, Minority={r.Mean_pct_minority:.1f}%')
    scheme_30 = metrics[metrics.scheme == '30_70'][['state_fips', 'year', 'pollutant', 'RII', 'MGR']].rename(columns={'RII': 'RII_30_70', 'MGR': 'MGR_30_70'})
    scheme_33 = metrics[metrics.scheme == '33_67'][['state_fips', 'year', 'pollutant', 'RII', 'MGR']].rename(columns={'RII': 'RII_33_67', 'MGR': 'MGR_33_67'})
    merged = scheme_30.merge(scheme_33, on=['state_fips', 'year', 'pollutant'], how='inner')
    if len(merged) > 0:
        rII_corr = merged.RII_30_70.corr(merged.RII_33_67)
        mgr_corr = merged.MGR_30_70.corr(merged.MGR_33_67)
        sign_agree = ((merged.RII_30_70 > 0) == (merged.RII_33_67 > 0)).mean() * 100
        print('\n' + '=' * 60)
        print('ROBUSTNESS: 30/70 vs 33/67')
        print('=' * 60)
        print(f'  RII correlation: {rII_corr:.4f}')
        print(f'  MGR correlation: {mgr_corr:.4f}')
        print(f'  RII sign agreement: {sign_agree:.1f}%')
        print(f'  N matched obs: {len(merged)}')
    return metrics
if __name__ == '__main__':
    t0 = time.time()
    print('=' * 60)
    print('COMPUTE METRICS — Air Pollution Inequality')
    print('=' * 60)
    print('\n--- VERIFICATION ---')
    run_verification()
    print('\n--- PROCESSING ---')
    metrics = process_data('analysis_ready.csv')
    print('\n--- GENERATING OUTPUTS ---')
    generate_outputs(metrics)
    t1 = time.time()
    print(f'\n{'=' * 60}')
    print(f'COMPLETE — {t1 - t0:.1f}s')
    print(f'{'=' * 60}')
    print(f'Output files in {OUT}/:')
    for f in sorted(os.listdir(OUT)):
        sz = os.path.getsize(os.path.join(OUT, f))
        print(f'  {f} ({sz / 1024:.1f} KB)')
