import pandas as pd, numpy as np, requests, zipfile, os, io, sys, time, warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from multiprocessing import cpu_count
warnings.filterwarnings('ignore')
OUT_DIR = 'pipeline_data'
N_DL_THREADS = 8
N_PROC = min(cpu_count(), 24)
os.makedirs(OUT_DIR, exist_ok=True)
POLL_CODES = {88101: 'PM2.5', 44201: 'O3', 42602: 'NO2', 42401: 'SO2', 42101: 'CO'}
SKIP_FIPS = {'60', '66', '69', '72', '78', '11'}
BRACKETS = [('B19001_002E', 5000), ('B19001_003E', 12500), ('B19001_004E', 17500), ('B19001_005E', 22500), ('B19001_006E', 27500), ('B19001_007E', 32500), ('B19001_008E', 37500), ('B19001_009E', 42500), ('B19001_010E', 47500), ('B19001_011E', 55000), ('B19001_012E', 67500), ('B19001_013E', 87500), ('B19001_014E', 112500), ('B19001_015E', 137500), ('B19001_016E', 175000), ('B19001_017E', 250000)]
INC_VARS = ','.join(['NAME'] + [f'B19001_{str(i).zfill(3)}E' for i in range(1, 18)])
RACE_VARS = 'NAME,B03002_001E,B03002_003E,B03002_004E,B03002_005E,B03002_006E,B03002_012E'
SCHEMES = {'30_70': [30, 70], '33_67': [33, 67], '25_50_75': [25, 50, 75], '20_40_60_80': [20, 40, 60, 80]}

def _dl_epa_year(year):
    cache = os.path.join(OUT_DIR, f'epa_{year}.csv')
    if os.path.exists(cache):
        return pd.read_csv(cache, dtype={'fips': str, 'state_fips': str, 'county_fips': str}, low_memory=False)
    url = f'https://aqs.epa.gov/aqsweb/airdata/annual_conc_by_monitor_{year}.zip'
    try:
        r = requests.get(url, timeout=180)
        if r.status_code != 200:
            print(f'  EPA {year}: HTTP {r.status_code}')
            return None
        z = zipfile.ZipFile(io.BytesIO(r.content))
        df = pd.read_csv(z.open(z.namelist()[0]), low_memory=False)
        df = df[df['Parameter Code'].isin(POLL_CODES)].copy()
        df['pollutant'] = df['Parameter Code'].map(POLL_CODES)
        df['state_fips'] = df['State Code'].astype(str).str.zfill(2)
        df['county_fips'] = df['County Code'].astype(str).str.zfill(3)
        df['fips'] = df['state_fips'] + df['county_fips']
        df['year'] = df['Year']
        df = df[df['Arithmetic Mean'].notna() & (df['Observation Count'] > 0)]
        df = df.sort_values('Observation Count', ascending=False)
        df = df.drop_duplicates(subset=['fips', 'Parameter Code', 'Site Num'], keep='first')
        c = df.groupby(['fips', 'state_fips', 'county_fips', 'pollutant', 'year']).agg(county_mean=('Arithmetic Mean', 'mean'), n_monitors=('Site Num', 'nunique'), n_obs=('Observation Count', 'sum'), state_name=('State Name', 'first'), county_name=('County Name', 'first'), mean_lat=('Latitude', 'mean'), mean_lon=('Longitude', 'mean')).reset_index()
        c.to_csv(cache, index=False)
        print(f'  EPA {year}: {len(c)} records')
        return c
    except Exception as e:
        print(f'  EPA {year}: {e}')
        return None

def download_epa():
    print('=' * 60)
    print(f'STEP 1: EPA DATA (2000-2023) [{N_DL_THREADS} threads]')
    print('=' * 60)
    with ThreadPoolExecutor(N_DL_THREADS) as ex:
        futs = {ex.submit(_dl_epa_year, y): y for y in range(2000, 2024)}
        parts = [f.result() for f in as_completed(futs) if f.result() is not None]
    epa = pd.concat(parts, ignore_index=True)
    epa = epa[~epa.state_fips.isin(SKIP_FIPS)]
    print(f'  Total: {len(epa)} records, {epa.fips.nunique()} counties')
    for p in ['PM2.5', 'O3', 'NO2', 'SO2', 'CO']:
        s = epa[epa.pollutant == p]
        print(f'    {p:6s}: {len(s):6d} county-yrs, {s.fips.nunique():4d} counties')
    return epa

def _dl_census(vintage, var_str, tag):
    cache = os.path.join(OUT_DIR, f'census_{tag}_{vintage}.csv')
    if os.path.exists(cache):
        return pd.read_csv(cache, dtype=str)
    url = f'https://api.census.gov/data/{vintage}/acs/acs5'
    try:
        r = requests.get(url, params={'get': var_str, 'for': 'county:*'}, timeout=60)
        if r.status_code != 200:
            print(f'  Census {tag} {vintage}: HTTP {r.status_code}')
            return None
        d = r.json()
        if not d or len(d) < 2:
            return None
        df = pd.DataFrame(d[1:], columns=d[0])
        df['vintage'] = str(vintage)
        df.to_csv(cache, index=False)
        print(f'  Census {tag} {vintage}: {len(df)} counties')
        return df
    except Exception as e:
        print(f'  Census {tag} {vintage}: {e}')
        return None

def download_census():
    print('\n' + '=' * 60)
    print(f'STEP 2: CENSUS ACS [{N_DL_THREADS} threads]')
    print('=' * 60)
    vintages = list(range(2009, 2024))
    with ThreadPoolExecutor(N_DL_THREADS) as ex:
        inc_f = {ex.submit(_dl_census, v, INC_VARS, 'income'): v for v in vintages}
        rac_f = {ex.submit(_dl_census, v, RACE_VARS, 'race'): v for v in vintages}
        inc_parts = [f.result() for f in as_completed(inc_f) if f.result() is not None]
        rac_parts = [f.result() for f in as_completed(rac_f) if f.result() is not None]
    if not inc_parts:
        print('FATAL: No income data')
        sys.exit(1)
    income = pd.concat(inc_parts, ignore_index=True)
    income['state_fips'] = income['state'].str.zfill(2)
    income['county_fips'] = income['county'].str.zfill(3)
    income['fips'] = income['state_fips'] + income['county_fips']
    for c in [f'B19001_{str(i).zfill(3)}E' for i in range(1, 18)]:
        if c in income.columns:
            income[c] = pd.to_numeric(income[c], errors='coerce')
    income['vintage'] = income['vintage'].astype(int)
    print(f'  Income: {len(income)} records, {len(inc_parts)} vintages')
    race = None
    if rac_parts:
        race = pd.concat(rac_parts, ignore_index=True)
        race['state_fips'] = race['state'].str.zfill(2)
        race['county_fips'] = race['county'].str.zfill(3)
        race['fips'] = race['state_fips'] + race['county_fips']
        for c in ['B03002_001E', 'B03002_003E', 'B03002_004E', 'B03002_005E', 'B03002_006E', 'B03002_012E']:
            if c in race.columns:
                race[c] = pd.to_numeric(race[c], errors='coerce')
        race.rename(columns={'B03002_001E': 'total_pop', 'B03002_003E': 'nh_white', 'B03002_004E': 'nh_black', 'B03002_005E': 'nh_aian', 'B03002_006E': 'nh_asian', 'B03002_012E': 'hispanic'}, inplace=True)
        race['vintage'] = race['vintage'].astype(int)
        print(f'  Race: {len(race)} records')
    return (income, race)

def _est_mhi(row):
    tot = row.get('B19001_001E', 0)
    if pd.isna(tot) or tot <= 0:
        return np.nan
    cs = 0
    for var, mid in BRACKETS:
        c = row.get(var, 0)
        if pd.isna(c):
            c = 0
        cs += c
        if cs >= tot / 2:
            return mid
    return BRACKETS[-1][1]

def _process_state(args):
    state, epa_s, inc_s, race_s = args
    results = []
    for vintage in sorted(epa_s.vintage.unique()):
        iv = inc_s[inc_s.vintage == vintage].copy()
        if len(iv) < 10:
            continue
        iv['est_mhi'] = iv.apply(_est_mhi, axis=1)
        iv['total_hh'] = iv['B19001_001E']
        iv = iv[iv.total_hh.notna() & (iv.total_hh > 0) & iv.est_mhi.notna()].sort_values('est_mhi')
        tp = iv.total_hh.sum()
        if tp == 0:
            continue
        iv['cum_pct'] = iv.total_hh.cumsum() / tp * 100
        rv = race_s[race_s.vintage == vintage] if race_s is not None else None
        ev = epa_s[epa_s.vintage == vintage]
        for sname, cuts in SCHEMES.items():
            J = len(cuts) + 1
            if len(iv) < J * 3:
                continue
            ivc = iv.copy()

            def _ag(cp, cuts=cuts):
                for g, c in enumerate(cuts):
                    if cp <= c:
                        return g + 1
                return len(cuts) + 1
            ivc['ig'] = ivc.cum_pct.apply(_ag)
            for poll in ev.pollutant.unique():
                pe = ev[ev.pollutant == poll]
                for year in pe.year.unique():
                    ye = pe[pe.year == year]
                    m = ye.merge(ivc[['fips', 'ig', 'total_hh', 'est_mhi']], on='fips', how='inner')
                    if len(m) < J * 2:
                        continue
                    if set(m.ig.unique()) != set(range(1, J + 1)):
                        continue
                    rec = {'state_fips': state, 'state_name': ye.state_name.iloc[0], 'year': int(year), 'pollutant': poll, 'scheme': sname, 'J': J, 'n_counties': len(m)}
                    ok = True
                    for g in range(1, J + 1):
                        grp = m[m.ig == g]
                        if len(grp) == 0:
                            ok = False
                            break
                        w = grp.total_hh.values
                        rec[f'pi_{g}'] = w.sum()
                        rec[f'mu_{g}'] = np.average(grp.county_mean.values, weights=w)
                        rec[f'n_counties_{g}'] = len(grp)
                        rec[f'n_monitors_{g}'] = int(grp.n_monitors.sum())
                        rec[f'mean_mhi_{g}'] = float(np.average(grp.est_mhi.values, weights=w))
                        rec[f'mean_lat_{g}'] = float(grp.mean_lat.mean())
                        rec[f'mean_lon_{g}'] = float(grp.mean_lon.mean())
                        if rv is not None and len(rv) > 0:
                            gr = grp.merge(rv[['fips', 'total_pop', 'nh_white', 'nh_black', 'hispanic']], on='fips', how='left')
                            tp2 = gr['total_pop'].fillna(0)
                            if tp2.sum() > 0:
                                rec[f'pct_white_{g}'] = float(gr.nh_white.fillna(0).sum() / tp2.sum() * 100)
                                rec[f'pct_black_{g}'] = float(gr.nh_black.fillna(0).sum() / tp2.sum() * 100)
                                rec[f'pct_hispanic_{g}'] = float(gr.hispanic.fillna(0).sum() / tp2.sum() * 100)
                    if not ok:
                        continue
                    total = sum((rec[f'pi_{g}'] for g in range(1, J + 1)))
                    for g in range(1, J + 1):
                        rec[f'pi_{g}'] /= total
                    results.append(rec)
    return results

def build_analysis(epa, income, race):
    print('\n' + '=' * 60)
    print(f'STEP 3: BUILD DATASET [{N_PROC} threads]')
    print('=' * 60)
    epa['vintage'] = epa['year'].apply(lambda y: max(2009, min(2023, y)))
    states = sorted(epa.state_fips.unique())
    chunks = [(s, epa[epa.state_fips == s], income[income.state_fips == s], race[race.state_fips == s] if race is not None else None) for s in states]
    print(f'  Processing {len(chunks)} states...')
    all_res = []
    with ThreadPoolExecutor(N_PROC) as ex:
        futs = {ex.submit(_process_state, ch): ch[0] for ch in chunks}
        done = 0
        for f in as_completed(futs):
            try:
                r = f.result()
                all_res.extend(r)
            except Exception as e:
                print(f'    {futs[f]} ERROR: {e}')
            done += 1
            if done % 10 == 0:
                print(f'    {done}/{len(chunks)} states ({len(all_res)} obs)')
    if not all_res:
        print('FATAL: No results')
        sys.exit(1)
    out = pd.DataFrame(all_res)
    print(f'\n{'=' * 60}\nSUMMARY\n{'=' * 60}')
    print(f'Total: {len(out)} observations, {out.state_fips.nunique()} states')
    for sch in sorted(out.scheme.unique()):
        s = out[out.scheme == sch]
        J = s.J.iloc[0]
        print(f'\n  {sch} (J={J}): {len(s)} obs')
        for p in ['PM2.5', 'O3', 'NO2', 'SO2', 'CO']:
            ps = s[s.pollutant == p]
            if len(ps):
                print(f'    {p:6s}: {len(ps):5d} state-yrs, {ps.state_fips.nunique():3d} states')
    rc = [c for c in out.columns if 'pct_white' in c]
    if rc:
        n_race = out[out[rc[0]].notna()]
        print(f'\n  Race data: {len(n_race)} obs ({100 * len(n_race) / len(out):.0f}%)')
    f = os.path.join(OUT_DIR, 'analysis_ready.csv')
    out.to_csv(f, index=False)
    print(f'\nSaved: {f} ({os.path.getsize(f) / 1000000.0:.1f} MB)')
    print(f'\n>>> Upload analysis_ready.csv to Claude <<<')
    return out
if __name__ == '__main__':
    t0 = time.time()
    print('=' * 60)
    print(f'ENVIRONMENTAL INEQUALITY PIPELINE — PARALLEL')
    print(f'{N_PROC} workers, {N_DL_THREADS} download threads')
    print('=' * 60 + '\n')
    epa = download_epa()
    t1 = time.time()
    print(f'  [{t1 - t0:.0f}s]')
    income, race = download_census()
    t2 = time.time()
    print(f'  [{t2 - t1:.0f}s]')
    analysis = build_analysis(epa, income, race)
    t3 = time.time()
    print(f'  [{t3 - t2:.0f}s]')
    print(f'\n{'=' * 60}')
    print(f'DONE — {t3 - t0:.0f}s ({(t3 - t0) / 60:.1f} min)')
    print(f'{'=' * 60}')
