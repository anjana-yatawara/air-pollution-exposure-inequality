import pandas as pd, numpy as np, sys, os, time, warnings
from scipy import stats
warnings.filterwarnings('ignore')
OUT = 'outputs_v2'
os.makedirs(OUT, exist_ok=True)
B_BOOT = 500
B_PERM = 1000

def compute_rank_midpoints(pi):
    J = len(pi)
    pi = np.array(pi, dtype=float)
    pi_reversed = pi[::-1]
    R_reversed = np.zeros(J)
    cumsum = 0.0
    for g in range(J):
        R_reversed[g] = cumsum + pi_reversed[g] / 2.0
        cumsum += pi_reversed[g]
    return R_reversed[::-1]

def compute_all_metrics(pi, mu):
    pi = np.array(pi, dtype=float)
    mu = np.array(mu, dtype=float)
    J = len(pi)
    mu_bar = np.sum(pi * mu)
    R = compute_rank_midpoints(pi)
    R_bar = np.sum(pi * R)
    R_tilde = R - R_bar
    mu_tilde = mu - mu_bar
    Var_R = np.sum(pi * R_tilde ** 2)
    Cov_R_mu = np.sum(pi * R_tilde * mu_tilde)
    SII = Cov_R_mu / Var_R
    RII = SII / mu_bar
    RCI = 2.0 / mu_bar * np.sum(pi * (2 * R - 1) * mu)
    BGV = np.sum(pi * mu_tilde ** 2)
    BGSD = np.sqrt(BGV)
    Delta = mu[0] - mu[-1]
    Ratio = mu[0] / mu[-1]
    TI = np.sum(pi * (mu / mu_bar) * np.log(mu / mu_bar))
    MLD = np.sum(pi * np.log(mu_bar / mu))
    MGR = np.nan
    if J == 3:
        mu_M_pred = mu_bar + SII * (R[1] - 0.5)
        MGR = (mu[1] - mu_M_pred) / mu_bar
    return {'mu_bar': mu_bar, 'Delta': Delta, 'Ratio': Ratio, 'SII': SII, 'RII': RII, 'RCI': RCI, 'BGV': BGV, 'BGSD': BGSD, 'Theil': TI, 'MLD': MLD, 'MGR': MGR, 'Var_R': Var_R, 'R_bar': R_bar}

def bootstrap_metrics(pi, mu, n_counties_per_group, B=B_BOOT):
    J = len(pi)
    pi = np.array(pi, dtype=float)
    mu = np.array(mu, dtype=float)
    nc = np.array(n_counties_per_group, dtype=int)
    if any(nc < 3):
        return {'SII_lo': np.nan, 'SII_hi': np.nan, 'RII_lo': np.nan, 'RII_hi': np.nan, 'MGR_lo': np.nan, 'MGR_hi': np.nan, 'bootstrap_valid': False}
    boot_SII = np.zeros(B)
    boot_RII = np.zeros(B)
    boot_MGR = np.zeros(B)
    for b in range(B):
        mu_boot = np.zeros(J)
        for g in range(J):
            se_g = 0.15 * mu[g] / np.sqrt(nc[g])
            mu_boot[g] = mu[g] + np.random.normal(0, se_g)
            if mu_boot[g] <= 0:
                mu_boot[g] = mu[g] * 0.5
        try:
            m = compute_all_metrics(pi, mu_boot)
            boot_SII[b] = m['SII']
            boot_RII[b] = m['RII']
            boot_MGR[b] = m['MGR'] if not np.isnan(m['MGR']) else 0
        except:
            boot_SII[b] = np.nan
            boot_RII[b] = np.nan
            boot_MGR[b] = np.nan
    return {'SII_lo': np.nanpercentile(boot_SII, 2.5), 'SII_hi': np.nanpercentile(boot_SII, 97.5), 'RII_lo': np.nanpercentile(boot_RII, 2.5), 'RII_hi': np.nanpercentile(boot_RII, 97.5), 'MGR_lo': np.nanpercentile(boot_MGR, 2.5), 'MGR_hi': np.nanpercentile(boot_MGR, 97.5), 'bootstrap_valid': True}

def permutation_test_SII(pi, mu, n_counties_per_group, B=B_PERM):
    J = len(pi)
    pi = np.array(pi, dtype=float)
    mu = np.array(mu, dtype=float)
    obs_SII = compute_all_metrics(pi, mu)['SII']
    count = 0
    for b in range(B):
        perm_idx = np.random.permutation(J)
        mu_perm = mu[perm_idx]
        perm_SII = compute_all_metrics(pi, mu_perm)['SII']
        if abs(perm_SII) >= abs(obs_SII):
            count += 1
    return count / B

def linearity_test(pi, mu):
    if len(pi) != 3:
        return {'R2_linear': np.nan, 'residual_pct': np.nan}
    pi = np.array(pi, dtype=float)
    mu = np.array(mu, dtype=float)
    m = compute_all_metrics(pi, mu)
    R = compute_rank_midpoints(pi)
    mu_bar = m['mu_bar']
    SII = m['SII']
    mu_pred = mu_bar + SII * (R - 0.5)
    SS_res = np.sum(pi * (mu - mu_pred) ** 2)
    SS_tot = np.sum(pi * (mu - mu_bar) ** 2)
    R2 = 1 - SS_res / SS_tot if SS_tot > 1e-15 else 1.0
    residual_pct = np.sqrt(SS_res / SS_tot) * 100 if SS_tot > 1e-15 else 0.0
    return {'R2_linear': R2, 'residual_pct': residual_pct}

def main():
    t0 = time.time()
    df = pd.read_csv('analysis_ready.csv')
    df = df[(df.year >= 2000) & (df.year <= 2023)].copy()

    def check_min_pi(row):
        J = int(row.J)
        for g in range(1, J + 1):
            if pd.isna(row[f'pi_{g}']) or row[f'pi_{g}'] < 0.03:
                return False
        return True
    df = df[df.apply(check_min_pi, axis=1)].copy()
    print(f'Processing {len(df)} observations...')
    records = []
    n_done = 0
    for idx, row in df.iterrows():
        J = int(row.J)
        pi = [row[f'pi_{g}'] for g in range(1, J + 1)]
        mu = [row[f'mu_{g}'] for g in range(1, J + 1)]
        nc = [int(row[f'n_counties_{g}']) for g in range(1, J + 1)]
        if any((m <= 0 for m in mu)):
            continue
        m = compute_all_metrics(pi, mu)
        boot = bootstrap_metrics(pi, mu, nc, B=B_BOOT)
        perm_p = np.nan
        if row.scheme in ['30_70', '33_67']:
            perm_p = permutation_test_SII(pi, mu, nc, B=B_PERM)
        lin = linearity_test(pi, mu)
        rec = {'state_fips': row.state_fips, 'state_name': row.state_name, 'year': int(row.year), 'pollutant': row.pollutant, 'scheme': row.scheme, 'J': J, 'n_counties': int(row.n_counties), 'min_counties_per_group': min(nc)}
        for g in range(1, J + 1):
            rec[f'pi_{g}'] = row[f'pi_{g}']
            rec[f'mu_{g}'] = row[f'mu_{g}']
            rec[f'n_counties_{g}'] = nc[g - 1]
        for key in ['mu_bar', 'Delta', 'Ratio', 'SII', 'RII', 'RCI', 'BGV', 'BGSD', 'Theil', 'MLD', 'MGR', 'Var_R']:
            rec[key] = m[key]
        rec['SII_lo'] = boot['SII_lo']
        rec['SII_hi'] = boot['SII_hi']
        rec['RII_lo'] = boot['RII_lo']
        rec['RII_hi'] = boot['RII_hi']
        rec['MGR_lo'] = boot['MGR_lo']
        rec['MGR_hi'] = boot['MGR_hi']
        rec['bootstrap_valid'] = boot['bootstrap_valid']
        rec['perm_p'] = perm_p
        rec['SII_significant'] = perm_p < 0.05 if not np.isnan(perm_p) else np.nan
        rec['R2_linear'] = lin['R2_linear']
        rec['residual_pct'] = lin['residual_pct']
        records.append(rec)
        n_done += 1
        if n_done % 500 == 0:
            print(f'  {n_done}/{len(df)} done ({time.time() - t0:.0f}s)')
    result = pd.DataFrame(records)
    result.to_csv(os.path.join(OUT, 'metrics_v2_all.csv'), index=False)
    print(f'\nSaved {len(result)} rows to {OUT}/metrics_v2_all.csv')
    primary = result[result.scheme == '30_70']
    j3 = primary[primary.J == 3]
    print(f'\n{'=' * 60}')
    print('LINEARITY TEST RESULTS (J=3, 30/70 scheme)')
    print('=' * 60)
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = j3[j3.pollutant == poll]
        if len(sub) == 0:
            continue
        r2 = sub.R2_linear
        print(f'\n  {poll} (N={len(sub)}):')
        print(f'    Mean R²_linear = {r2.mean():.4f}')
        print(f'    Median R²_linear = {r2.median():.4f}')
        print(f'    % with R² < 0.50 = {100 * (r2 < 0.5).mean():.1f}%  (linear is POOR fit)')
        print(f'    % with R² < 0.80 = {100 * (r2 < 0.8).mean():.1f}%  (linear is MEDIOCRE)')
        print(f'    % with R² > 0.95 = {100 * (r2 > 0.95).mean():.1f}%  (linear is GOOD fit)')
    print(f'\n{'=' * 60}')
    print('PERMUTATION TEST: % of obs with significant SII (p<0.05)')
    print('=' * 60)
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = primary[(primary.pollutant == poll) & primary.perm_p.notna()]
        if len(sub) == 0:
            continue
        pct_sig = 100 * (sub.perm_p < 0.05).mean()
        pct_sig_01 = 100 * (sub.perm_p < 0.01).mean()
        print(f'  {poll:6s}: {pct_sig:.1f}% sig at 0.05, {pct_sig_01:.1f}% sig at 0.01 (N={len(sub)})')
    print(f'\n{'=' * 60}')
    print('BOOTSTRAP CIs: % where CI excludes zero')
    print('=' * 60)
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        sub = primary[(primary.pollutant == poll) & (primary.bootstrap_valid == True)]
        if len(sub) == 0:
            continue
        excludes_zero = ((sub.SII_lo > 0) | (sub.SII_hi < 0)).mean() * 100
        print(f'  {poll:6s}: {excludes_zero:.1f}% of CIs exclude zero (N={len(sub)})')
    print(f'\n{'=' * 60}')
    print('J-SENSITIVITY: Do results hold across J=3,4,5?')
    print('=' * 60)
    for poll in ['PM2.5', 'O3']:
        print(f'\n  {poll}:')
        for scheme, J_val in [('30_70', 3), ('25_50_75', 4), ('20_40_60_80', 5)]:
            sub = result[(result.pollutant == poll) & (result.scheme == scheme)]
            if len(sub) < 50:
                continue
            print(f'    J={J_val} ({scheme:12s}): N={len(sub):4d}, mean SII={sub.SII.mean():+.4f}, %SII>0={100 * (sub.SII > 0).mean():.1f}%, mean BGSD={sub.BGSD.mean():.4f}')
    print(f'\n{'=' * 60}')
    print('ROBUSTNESS: n_counties >= 3 in all groups')
    print('=' * 60)
    robust = primary[primary.min_counties_per_group >= 3]
    for poll in ['PM2.5', 'O3', 'NO2', 'SO2']:
        full = primary[primary.pollutant == poll]
        rob = robust[robust.pollutant == poll]
        if len(full) > 0 and len(rob) > 0:
            print(f'  {poll:6s}: Full N={len(full)}, Robust N={len(rob)}, Full RII={full.RII.mean():.4f}, Robust RII={rob.RII.mean():.4f}, Full %SII>0={100 * (full.SII > 0).mean():.1f}%, Robust %SII>0={100 * (rob.SII > 0).mean():.1f}%')
    elapsed = time.time() - t0
    print(f'\n{'=' * 60}')
    print(f'COMPLETE — {elapsed:.0f}s (B_boot={B_BOOT}, B_perm={B_PERM})')
    print(f'{'=' * 60}')
if __name__ == '__main__':
    main()
