#!/usr/bin/env python3
"""Emit baseline-characteristics rows for the current four analysis cohorts.

The CHARLS row is rebuilt from official modules, not from the superseded
prepared CHARLS file. NHANES rows use their documented prepared inputs.
"""
import pandas as pd, numpy as np, os, sys, warnings
from pathlib import Path
warnings.filterwarnings('ignore')
from sklearn.covariance import LedoitWolf
ROOT = Path(__file__).resolve().parents[2]
OUT = str(ROOT / 'data') + os.sep
from extend_full6_threecycle_1999_2000 import prepare_threecycle, add_score_and_contrast
from charls_raw_source_reconstruction import build_source_cohort, eligible, main9_model

def zscore(x): return (x-np.nanmean(x))/np.nanstd(x)
def md(Xa,Xr):
    lw=LedoitWolf().fit(Xr.values); Si=np.linalg.inv(lw.covariance_); mu=Xr.mean().values
    return np.array([np.sqrt((x-mu).T@Si@(x-mu)) for x in np.asarray(Xa)])
def pcy(cohort,v):
    dm=np.full(len(cohort),np.nan); Xa=cohort[v].fillna(cohort[v].median())
    for cyc,sub in cohort.groupby('cycle'):
        h=sub[(sub['age']>=45)&(sub['age']<=55)]; Xr=h[v].dropna()
        if len(Xr)<3: Xr=cohort[v].dropna()
        lw=LedoitWolf().fit(Xr.values); Si=np.linalg.inv(lw.covariance_); mu=Xr.mean().values
        idx=cohort.index[cohort['cycle']==cyc]; dm[idx]=[np.sqrt((x-mu).T@Si@(x-mu)) for x in Xa.loc[idx].values]
    return dm
def med(df,c):
    s=pd.to_numeric(df[c],errors='coerce').dropna()
    if len(s)==0: return '--'
    return f'{s.median():.1f} [{s.quantile(.25):.1f}--{s.quantile(.75):.1f}]'
def dur(df):
    s=pd.to_numeric(df['fu_years'],errors='coerce').dropna(); return f'{s.median():.2f}'
def dmz(df):
    s=df['DM_z']; return f'{s.median():.2f} [{s.quantile(.25):.2f}--{s.quantile(.75):.2f}]'
def male(df): return f'{100*df["male"].mean():.0f}'  # percent

# CHARLS: current primary definition from official source modules.
charls_source_root = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / 'data' / 'raw_private' / 'CHARLS'
charls_source, _, _ = build_source_cohort(charls_source_root)
charls_primary = eligible(charls_source, 'fu_years_interview_observed', apply_disease_exclusions=True)
charls_summary = main9_model(charls_primary, 'Source-rebuilt CHARLS Table 1 summary')
chd = charls_summary['descriptives']
charls_row = ' & '.join([
    'CHARLS 2015', str(charls_summary['n']), str(charls_summary['deaths']), '--',
    f"{chd['age']['median']:.1f} [{chd['age']['q25']:.1f}--{chd['age']['q75']:.1f}]",
    f"{chd['male_percent']:.0f}",
    f"{chd['bmi']['median']:.1f} [{chd['bmi']['q25']:.1f}--{chd['bmi']['q75']:.1f}]",
    f"{chd['sbp']['median']:.1f} [{chd['sbp']['q25']:.1f}--{chd['sbp']['q75']:.1f}]",
    f"{chd['dbp']['median']:.1f} [{chd['dbp']['q25']:.1f}--{chd['dbp']['q75']:.1f}]",
    f"{chd['tc']['median']:.1f} [{chd['tc']['q25']:.1f}--{chd['tc']['q75']:.1f}]",
    f"{chd['hdl']['median']:.1f} [{chd['hdl']['q25']:.1f}--{chd['hdl']['q75']:.1f}]",
    f"{chd['crp']['median']:.1f} [{chd['crp']['q25']:.1f}--{chd['crp']['q75']:.1f}]",
    f"{chd['glu']['median']:.1f} [{chd['glu']['q25']:.1f}--{chd['glu']['q75']:.1f}]",
    f"{chd['creat']['median']:.1f} [{chd['creat']['q25']:.1f}--{chd['creat']['q75']:.1f}]",
    f"{chd['DM9_z']['median']:.2f} [{chd['DM9_z']['q25']:.2f}--{chd['DM9_z']['q75']:.2f}]",
    f"{charls_primary['fu_years'].median():.2f}",
]) + ' \\\\'
# NHANES6
nh=pd.read_csv(OUT+'nhanes_raw.csv',low_memory=False); nh['eligible']=nh['eligible'].fillna(0).astype(int); nh=nh[nh['eligible']==1].copy()
nh['cvd_bl']=nh['cvd_bl'].fillna(0).astype(int); nh['cancer_bl']=nh['cancer_bl'].fillna(0).astype(int); nh=nh[(nh['age']>=45)&(nh['cvd_bl']==0)&(nh['cancer_bl']==0)]
for m in ['tc','hdl','creat','sbp','dbp','bmi']: nh[m]=pd.to_numeric(nh[m],errors='coerce').fillna(nh[m].median())
nh['ln_tc']=np.log(nh['tc']);nh['ln_hdl']=np.log(nh['hdl']);nh['ln_creat']=np.log(nh['creat'])
nh=nh[(nh['bmi']>=15)&(nh['bmi']<=60)&(nh['sbp']>=70)&(nh['sbp']<=250)&(nh['dbp']>=30)&(nh['dbp']<=150)]
c6=['ln_tc','ln_hdl','ln_creat','sbp','dbp','bmi']
ref_nh=nh[(nh['age']>=45)&(nh['age']<=55)&(nh['bmi']>=18.5)&(nh['bmi']<25)&(nh['dm_bl'].fillna(0)==0)]
nh['DM_z']=zscore(md(nh[c6],ref_nh[c6].dropna()))
# CRP pool
cc=pd.read_csv(OUT+'crp_cohort_analytic.csv',low_memory=False); cc['DM_z']=zscore(pcy(cc,['ln_crp','ln_tc','ln_hdl']))
# full6 I+J sensitivity (retained for the marker-set subgroup printout)
cr=pd.read_csv(OUT+'crp_cohort_raw.csv',low_memory=False); IJ=cr[cr['cycle'].isin(['I','J'])].copy().reset_index(drop=True)
IJ['ln_crp']=np.log(IJ['crp'].fillna(IJ['crp'].median())+1);IJ['ln_tc']=np.log(IJ['tc'].fillna(IJ['tc'].median()));IJ['ln_hdl']=np.log(IJ['hdl'].fillna(IJ['hdl'].median()))
IJ=IJ[IJ['bmi'].notna() & IJ['sbp'].notna() & IJ['dbp'].notna()].copy().reset_index(drop=True)
f6=['ln_crp','ln_tc','ln_hdl','sbp','dbp','bmi']; IJ['DM_z']=zscore(pcy(IJ,f6))
# The fourth manuscript cohort is the post hoc three-cycle extension.  The
# helper reads the official raw 1999--2000 BMX/BPX files and applies the same
# per-cycle scoring definition used in the reported extension analysis.
threecycle, _ = prepare_threecycle(cr)
threecycle = add_score_and_contrast(threecycle)

# N rows (deaths) are printed by calling script; here we build the shared part
def row(name,df,n_deaths,n_cvd,with_dbp=True,with_crp=True,with_glu=True,with_creat=True):
    parts=[f'{name}',f'{len(df)}',f'{n_deaths}',f'{n_cvd}',med(df,'age'),male(df),med(df,'bmi'),
           med(df,'sbp'),med(df,'dbp') if with_dbp else '--',med(df,'tc'),med(df,'hdl'),
           med(df,'crp') if with_crp else '--',med(df,'glu') if with_glu else '--',
           med(df,'creat') if with_creat else '--',dmz(df),dur(df)]
    return ' & '.join(parts)+' \\\\'

rows=[]
rows.append(charls_row)
rows.append(row('NHANES pooled',nh,3446,1010,with_dbp=True,with_crp=False,with_glu=False,with_creat=True))
rows.append(row('CRP-inclusive pool',cc,1561,506,with_dbp=True,with_crp=True,with_glu=True,with_creat=True))
rows.append(row('Three-cycle full6',threecycle,int(threecycle['died'].sum()),int(threecycle['cvd_death'].sum()),with_dbp=True,with_crp=True,with_glu=True,with_creat=False))

# full6 Discordant vs Concordant-Low subgroup
thr=IJ['tc']/IJ['hdl']; IJ['trad_low']=((IJ['age']<65)&(IJ['sbp']<140)&(thr<thr.quantile(0.8))).astype(int)
q=IJ['DM_z'].quantile(0.67)
disc=IJ[(IJ['trad_low']==1)&(IJ['DM_z']>q)]; cl=IJ[(IJ['trad_low']==1)&(IJ['DM_z']<=q)]
print('=== full6 subgroup (age/sex-adj base) ===')
for label,df in [('Discordant',disc),('Concordant-Low',cl)]:
    print(label,'N',len(df),'deaths',int(df['died'].sum()),
          '| age',med(df,'age'),'| male%',male(df),'| BMI',med(df,'bmi'),
          '| SBP',med(df,'sbp'),'| DBP',med(df,'dbp'),'| TC',med(df,'tc'),'| HDL',med(df,'hdl'),
          '| CRP',med(df,'crp'),'| Glu',med(df,'glu'))

print('\n=== Table 1 rows (columns: Cohort, N, Deaths, CVD deaths, Age, Male%, BMI, SBP, DBP, TC, HDL, CRP, Glucose, Creatinine, DM_z, Follow-up) ===')
for r in rows: print(r)
(ROOT / 'data' / 'table1_reproduced_rows_2026-08-26.tex').write_text('\n'.join(rows) + '\n', encoding='utf-8')
print('Saved data/table1_reproduced_rows_2026-08-26.tex')
