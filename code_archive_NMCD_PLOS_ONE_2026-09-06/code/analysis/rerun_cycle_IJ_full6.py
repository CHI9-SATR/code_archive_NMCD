#!/usr/bin/env python3
"""
rerun_cycle_IJ_full6.py
=======================
Two-cycle (2015-16 cycle I + 2017-18 cycle J) multi-system reclassification.

Rationale (2026-08-21 data completion)
--------------------------------------
After downloading BMX_J / BPX_J / TRIGLY_J / GHB_J, cycle J now has the
anthropometric + blood-pressure markers needed for the full multi-system
set (CRP, TC, HDL, SBP, DBP, BMI). This enables:
  * turning the single-cycle (cycle I, 2,878; 9 discordant deaths) headline
    into a two-cycle pooled analysis (~5,800; 11 discordant deaths) — the
    current strongest upgrade for the reclassification headline;
  * honest per-cycle reporting (J solo expected underpowered: 2 discordant
    deaths).

Design (per the validated pipeline)
-----------------------------------
  - per-cycle healthy reference (age 45-55, Ledoit-Wolf shrunk covariance,
    same as the validated pipeline);
  - pooled Z-standardization of DM;
  - Framingham-like traditional-risk proxy (age>=65 | SBP>=140 | TC/HDL
    >= 80th percentile);
  - discordance = low traditional risk + high DM (>= 67th percentile) vs
    concordant-low;
  - age/sex-adjusted Cox; pooled estimate reported both as an unstratified
    per-cycle-ref model and as a Cox model stratified by cycle;
  - full marker-set sweep (lab3, full6, full8, full6-no-CRP) on the pooled
    two-cycle cohort to mirror the cycle-I systemsweep figure.

Outputs: printed tables + output/validated_numbers.json ("cycIJ_pooled")
"""
import pandas as pd, numpy as np, os, json, warnings
from pathlib import Path
warnings.filterwarnings('ignore')
from sklearn.covariance import LedoitWolf
from lifelines import CoxPHFitter

ROOT = Path(__file__).resolve().parents[2]
OUT = str(ROOT / 'data') + os.sep
rich_sets = {
 'lab3_crp_tc_hdl':            ['ln_crp','ln_tc','ln_hdl'],
 'full6_crp_tc_hdl_sbp_dbp_bmi':['ln_crp','ln_tc','ln_hdl','sbp','dbp','bmi'],
 'full8_+creat+glu':           ['ln_crp','ln_tc','ln_hdl','sbp','dbp','bmi','ln_creat','glu_ok'],
 'full6_nocrp':                ['ln_tc','ln_hdl','sbp','dbp','bmi'],
}

# ---------------------------------------------------------------- load + prep
cc = pd.read_csv(OUT+'crp_cohort_raw.csv', low_memory=False)
IJ = cc[cc['cycle'].isin(['I','J'])].copy().reset_index(drop=True)
IJ['ln_crp']   = np.log(IJ['crp'].fillna(IJ['crp'].median()) + 1)
IJ['ln_tc']    = np.log(IJ['tc'].fillna(IJ['tc'].median()))
IJ['ln_hdl']   = np.log(IJ['hdl'].fillna(IJ['hdl'].median()))
IJ['ln_creat'] = np.log(IJ['creat'].fillna(IJ['creat'].median()))
IJ['glu_ok']   = IJ['glu'].fillna(IJ['glu'].median())
IJ = IJ[IJ['bmi'].notna() & IJ['sbp'].notna() & IJ['dbp'].notna()].copy().reset_index(drop=True)
print('='*110)
print('Cycle I + J pooled multi-system  N / deaths / CVD   (BMI/BP present)')
print(f'  I+J: {len(IJ)} / {int(IJ.died.sum())} / {int(IJ.cvd_death.sum())}')
print(f"  by cycle: {IJ.groupby('cycle')[['died','cvd_death']].sum().to_dict()}")

# ---------------------------------------------------------------- MD: per cycle
def md_per_cycle(cohort, vars_):
    out = np.full(len(cohort), np.nan)
    for cyc, sub in cohort.groupby('cycle'):
        Xall = sub[vars_].fillna(sub[vars_].median())
        h = sub[(sub['age']>=45)&(sub['age']<=55)]
        Xr = h[vars_].dropna()
        if len(Xr) < 3: Xr = sub[vars_].dropna()
        lw = LedoitWolf().fit(Xr.values); Si = np.linalg.inv(lw.covariance_)
        mu = Xr.mean().values
        out[sub.index] = [np.sqrt((x-mu).T@Si@(x-mu)) for x in np.asarray(Xall.values)]
    return out

def disc_analysis(sub, v, stratify=False, label=''):
    sub = sub.copy().reset_index(drop=True)
    sub['D'] = md_per_cycle(sub, v)
    sub['Dz'] = (sub['D'] - np.nanmean(sub['D'])) / np.nanstd(sub['D'])
    thr = sub['tc']/sub['hdl'].replace(0, np.nan); hi = thr.quantile(0.8)
    sub['trad'] = ((sub['age']>=65)|(sub['sbp']>=140)|(thr>=hi)).astype(int)
    q = sub['Dz'].quantile(0.67); sub['hi'] = (sub['Dz']>=q).astype(int)
    sub['grp'] = np.where((sub['trad']==0)&(sub['hi']==0),'CL',
                  np.where((sub['trad']==0)&(sub['hi']==1),'Disc','O'))
    d = sub[sub['grp'].isin(['Disc','CL'])].copy(); d['disc']=(d['grp']=='Disc').astype(int)
    nd=int((d['grp']=='Disc').sum()); dd=int(d[d['grp']=='Disc']['died'].sum())
    ncl=int((d['grp']=='CL').sum());  dcl=int(d[d['grp']=='CL']['died'].sum())
    if d['disc'].sum() >= 5:
        # FIX: keep 'cycle' in the model frame; without it the strata=
        # argument below was silently dropped (strata=None) and the
        # "stratified by cycle" analysis was a no-op identical to pooled.
        _cols = ['disc','fu_years','died','age','male'] + (['cycle'] if stratify else [])
        mdf = d[_cols].dropna()
        cph = CoxPHFitter().fit(mdf,'fu_years','died',
                                strata='cycle' if (stratify and 'cycle' in mdf.columns) else None)
        hr=np.exp(cph.params_['disc']); ci=np.exp(cph.confidence_intervals_.loc['disc'].values); p=cph.summary.loc['disc','p']
        res={'Disc_n':nd,'Disc_deaths':dd,'CL_n':ncl,'CL_deaths':dcl,
             'HR':round(hr,2),'CI_low':round(ci[0],2),'CI_high':round(ci[1],2),'P':round(p,4)}
        print(f'{label:<46} Disc n={nd}({dd}) vs CL n={ncl}({dcl})  HR={hr:.2f} ({ci[0]:.2f}-{ci[1]:.2f}) P={p:.4f}')
        return res
    print(f'{label:<46} too few discordant events ({nd})')
    return None

results = {}

# ---------------------------------------------------------------- per-cycle (reporting)
for cyc in ['I','J']:
    cycdf = IJ[IJ['cycle']==cyc]
    for nm, v in rich_sets.items():
        r = disc_analysis(cycdf, v, label=f'cycle {cyc}  {nm}')
        if r is not None:
            results.setdefault(cyc, {})[nm] = r

# ---------------------------------------------------------------- pooled (headline)
print('\nPooled cycle I+J (per-cycle reference, age/sex-adjusted Cox):')
for nm, v in rich_sets.items():
    r = disc_analysis(IJ, v, label=f'I+J  {nm}')
    if r is not None:
        results.setdefault('IJ_pooled', {})[nm] = r

print('\nPooled cycle I+J, Cox stratified by cycle:')
for nm, v in rich_sets.items():
    r = disc_analysis(IJ, v, stratify=True, label=f'I+J  {nm}  (~strata=cycle)')
    if r is not None:
        results.setdefault('IJ_stratified', {})[nm] = r

# ---------------------------------------------------------------- per-1-SD (headline set, pooled)
print('\nper-1-SD all-cause HR, pooled I+J (age/sex-adjusted):')
for nm in ['full6_crp_tc_hdl_sbp_dbp_bmi','lab3_crp_tc_hdl','full6_nocrp']:
    IJ['D']=md_per_cycle(IJ, rich_sets[nm]); IJ['Dz']=(IJ['D']-IJ['D'].mean())/IJ['D'].std()
    mdf=IJ[['Dz','fu_years','died','age','male']].dropna()
    cph=CoxPHFitter().fit(mdf,'fu_years','died')
    hr=np.exp(cph.params_['Dz']); ci=np.exp(cph.confidence_intervals_.loc['Dz'].values); p=cph.summary.loc['Dz','p']
    print(f'  per-1-SD {nm:<36} HR={hr:.3f} ({ci[0]:.3f}-{ci[1]:.3f}) P={p:.1e}')
    results.setdefault('IJ_persd', {})[nm] = [round(hr,3),round(ci[0],3),round(ci[1],3),f'{p:.1e}']

# persist
final = {}
if os.path.exists(OUT+'validated_numbers.json'):
    final = json.load(open(OUT+'validated_numbers.json', encoding='utf-8'))
final['cycIJ_pooled'] = results
with open(OUT+'validated_numbers.json','w',encoding='utf-8') as f:
    json.dump(final, f, indent=2, ensure_ascii=False)
print('\nUpdated output/validated_numbers.json with cycIJ_pooled')
