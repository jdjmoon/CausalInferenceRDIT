import argparse
from pathlib import Path
import importlib.metadata as metadata
import json
import re
import sys
import numpy as np
import pandas as pd
from rdrobust import rdrobust
from statsmodels.stats.multitest import multipletests

BASE = ['age','gender','center','PC1','PC2','bmi','edu_yrs','tdi',
        'waist_hip_ratio','current_smk','log_alcohol_weekly_g']
IDS = ['eid','ATC','data_type','relative_days']
DISEASE = ['prevalence_esrd','prevalence_mi','prevalence_stroke',
           'prevalence_asthma','prevalence_copd','prevalence_dementia',
           'prevalence_mn','prevalence_parkinson']
INDICATIONS = {
    'prevalence_t2d': ['prevalence_t2d'],
    'prevalence_hypertension': ['htn'],
    'prevalence_hyperlipidemia': ['hld'],
}
MED_NAMES = {'A02BC':['ppi','ppis','proton_pump_inhibitor','proton_pump_inhibitors', 'A02BC'],
             'C10AA':['statin','statins','hmgcr_inhibitor', 'C10AA'],
             'C09AA':['acei','ace_inhibitor','ace_inhibitors', 'C09AA']}
EXPECTED_ATC = set('A02BC A10BA B01AA B01AC C03AA C07AB C08CA C09AA C09CA C10AA H02AB H03AA J01AA J01CA J01CF J01FA M01AB M01AE M02AA N02AA N02BE N06AA R01AD R03AC'.split())


def _norm(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower())


def _aliases(atc):
    # Candidate names only
    names = [atc] + MED_NAMES[atc]
    return list(dict.fromkeys([v for n in names for v in
        [n, f'{n}_3yr']]))


def _table_with_id(obj, label):
    if obj is None:
        return None
    if not isinstance(obj,pd.DataFrame):
        raise TypeError(f'{label} must be a pandas DataFrame')
    if 'eid' not in obj.columns and obj.index.name == 'eid':
        obj = obj.reset_index()
    if 'eid' not in obj.columns:
        raise ValueError(f'{label} must contain eid or have index named eid')
    if obj.columns.duplicated().any():
        raise ValueError(f'{label} has duplicate column names')
    return obj


def _resolve(key, aliases, sources, overrides, required=True):
    override = overrides.get(key)
    if override is not None:
        # An exact name, or ('df'/'cov'/'RX_FLAGS_DF', exact name).
        if isinstance(override,(tuple,list)):
            if len(override) != 2:
                raise ValueError(f'{key}: override must be (source, column)')
            source_name, col = override
            for label, tab in sources:
                if label == source_name and col in tab.columns:
                    return label,col
        else:
            for label,tab in sources:
                if override in tab.columns:
                    return label,override
        raise ValueError(f'{key}: COLUMN_OVERRIDES value {override!r} not found')
    hits = []
    wanted = {_norm(n) for n in aliases}
    for label, tab in sources:
        cols = [c for c in tab.columns if _norm(c) in wanted]
        hits.extend((label,c) for c in cols)
    if not hits:
        if required:
            raise ValueError(f'{key}: no matching binary column. Set COLUMN_OVERRIDES[{key!r}] to the actual column name.')
        return None
    # Same column name in several sources: prefer df (the v2 analysis input).
    # Distinct matching column names are ambiguous, even if in different sources.
    if len({_norm(c) for _,c in hits}) > 1 or any(
        sum(label == s for label,_ in hits)>1 for s,_ in sources
    ):
        raise ValueError(f'{key}: ambiguous candidates {hits}; set COLUMN_OVERRIDES explicitly.')
    return hits[0]


def _binary(s, key):
    x = pd.to_numeric(s, errors='raise')
    vals = set(x.dropna().unique())
    if not vals.issubset({0,1}):
        raise ValueError(f'{key}: expected 0/1/NA; observed {sorted(vals)}. Recode explicitly before running.')
    return x.astype(float)


def _version(name):
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return 'unknown'


def _audit_v2(r, e, v2_path, out):
    """Compare existing families, if the original v2 CSV is available."""
    path = Path(v2_path) if v2_path else None
    if path is None or not path.is_file():
        return {'status':'not_checked','reason':'v2 CSV not found; provide --v2-results if available'}
    old = pd.read_csv(path)
    keys = ['data_type','ATC','bandwidth','method','covariate','covariate_set']
    num = ['N_pre','N_post','N_same_day_excluded','mean_pre','mean_post','SD_pre','SD_post',
           'SMD','Beta','SE','CI_lower','CI_upper','P','Standardized_RD_Beta','FDR_P']
    new = r[r.covariate_set.isin(['primary','secondary','assessment_center'])]
    if not set(keys+num).issubset(old.columns):
        return {'status':'not_checked','reason':'v2 CSV lacks comparison columns'}
    z = old[keys+num].merge(new[keys+num],on=keys,how='outer',suffixes=('_v2','_v4'),indicator=True,validate='one_to_one')
    ok = z['_merge'].eq('both').to_numpy()
    for c in num:
        ok &= np.isclose(z[c+'_v2'],z[c+'_v4'],rtol=1e-8,atol=1e-10,equal_nan=True)
    z['matches_v2'] = ok
    z.to_csv(out/'covariate_continuity_v2_comparison_v4.csv',index=False)
    result = {'status':'match' if ok.all() else 'difference_detected','v2_rows':len(old),
              'v4_original_family_rows':len(new),'matched_rows':int(ok.sum()),
              'different_or_unmatched_rows':int((~ok).sum())}
    if not ok.all():
        print('WARNING: v2 comparison differs. Inspect comparison CSV before interpreting new results.')
    return result


def run_covariate_continuity_full(df, cov=None, rx_flags_df=None, *,
        column_overrides=None, output_dir='./covariate_results_v4',
        v2_results_path='covariate_continuity_results_v2.csv',
        extra_concurrent_flags=None, flag_time_definition='Not verified; author must document',
        require_full_atlas=True):
    """Run all v2 covariates + 8 disease flags + 3 required co-medication flags.

    Optional indications are included if found. Optional additional medication
    flags: dict {exact_column_name: ATC_to_exclude or None}. Those additional
    flags use a separate exploratory FDR family, not the original 3-drug family.
    Supply flag_time_definition to document the actual definition; this routine
    does not infer start dates or adherence. Never imputes missing flags as zero.
    """
    overrides = dict(column_overrides or {})
    extra_concurrent_flags = dict(extra_concurrent_flags or {})
    out = Path(output_dir)
    df = _table_with_id(df,'df')
    sources = [('df',df)]
    for label,obj in [('cov',cov),('RX_FLAGS_DF',rx_flags_df)]:
        if obj is not None:
            sources.append((label,_table_with_id(obj,label)))
    tabs = dict(sources)
    missing = [c for c in IDS+BASE if c not in df.columns]
    if missing:
        raise ValueError(f'Original v2 df is missing columns: {missing}')
    # Resolve all required flags before any model is run, so no silent omissions.
    specs = []
    resolution_errors = []
    optional_missing = []
    def add_flag(key, aliases, family, exclude=None, required=True, name=None):
        try:
            hit = _resolve(key,aliases,sources,overrides,required)
            if hit is None:
                optional_missing.append(key)
                return
            label,col = hit
            specs.append({'covariate':name or key,'source':label,'source_column':col,
                          'covariate_set':family,'exclude_ATC':exclude})
        except ValueError as ex:
            resolution_errors.append(str(ex))
    for col in DISEASE:
        add_flag(col,[col],'clinical_comorbidity')
    for key,aliases in INDICATIONS.items():
        add_flag(key,aliases,'clinical_indication',required=False)
    for atc in MED_NAMES:
        add_flag(atc,_aliases(atc),'concurrent_treatment',exclude=atc,name='co_rx_'+atc)
    for col,exclude in extra_concurrent_flags.items():
        if exclude is not None and exclude not in EXPECTED_ATC:
            raise ValueError(f'{col}: invalid index ATC exclusion {exclude!r}')
        add_flag(col,[col],'concurrent_treatment_extended',exclude=exclude,name=col)
    if resolution_errors:
        print('\nAvailable column names (no participant values):')
        for label,tab in sources:
            print(f'{label}: {list(tab.columns)}')
        raise ValueError('Resolve column names before running:\n'+'\n'.join(resolution_errors))
    targets = [s['covariate'] for s in specs]
    if len(set(targets))!=len(targets) or set(targets)&set(IDS+BASE):
        raise ValueError('Overlapping flag names')
    # Do not accidentally treat one flag column as multiple diseases/drugs.
    source_pairs = [(s['source'],s['source_column']) for s in specs]
    if len(set(source_pairs))!=len(source_pairs):
        raise ValueError('The same source column was resolved for more than one diagnostic; inspect overrides')
    print('\nResolved flag mapping (check against original definitions):')
    print(pd.DataFrame(specs).to_string(index=False))
    if optional_missing:
        print('Optional indications not found:', optional_missing)
    a = df[IDS+BASE].copy()
    for s in specs:
        label,col,target = s['source'],s['source_column'],s['covariate']
        if label=='df':
            a[target]=_binary(df[col],target).to_numpy()
        else:
            lookup = tabs[label][['eid',col]].copy()
            if lookup['eid'].isna().any() or lookup['eid'].duplicated().any():
                raise ValueError(f'{label}: {col} needs one nonmissing row per eid. If drug-specific, merge into df using the correct keys first.')
            lookup[col]=_binary(lookup[col],target)
            a[target]=a['eid'].map(lookup.set_index('eid')[col])
            if a[target].isna().all() and lookup[col].notna().any():
                raise ValueError(f'{target}: no usable eid matches; check eid types and participant IDs')
    for col in ['relative_days','age','PC1','PC2','bmi','edu_yrs','tdi','waist_hip_ratio','log_alcohol_weekly_g']:
        a[col]=pd.to_numeric(a[col],errors='raise')
    a=a.replace([np.inf,-np.inf],np.nan)
    n_before=len(a)
    # Existing v2 complete-case population, NOT an expanded dropna list.
    a=a.dropna(subset=IDS+BASE).reset_index(drop=True)
    if a.duplicated(['eid','ATC','data_type']).any():
        raise ValueError('Duplicate participants in medication-platform groups')
    groups=a.groupby(['data_type','ATC']).size()
    atcs=set(a.ATC.unique()); platforms=set(a.data_type.unique())
    if require_full_atlas and (atcs!=EXPECTED_ATC or len(platforms)!=3 or len(groups)!=72):
        raise ValueError(f'Expected 24 ATCs × 3 platforms. Found {len(groups)} groups, platforms={sorted(platforms)}, missing ATCs={sorted(EXPECTED_ATC-atcs)}, unexpected ATCs={sorted(atcs-EXPECTED_ATC)}')
    primary=['age','PC1','PC2']; secondary=['bmi','edu_yrs','tdi','waist_hip_ratio','log_alcohol_weekly_g']
    binary=set(targets)
    for col,family in [('gender',primary),('current_smk',secondary)]:
        if a[col].nunique()!=2:
            raise ValueError(f'{col}: expected two valid categories, got {a[col].unique()}')
        print(col,a[col].value_counts().to_dict())
        dum=pd.get_dummies(a[col],prefix=col,drop_first=True,dtype=float)
        a=pd.concat([a,dum],axis=1); family.extend(dum.columns); binary.update(dum.columns)
    centers=pd.get_dummies(a['center'],prefix='center',drop_first=False,dtype=float)
    a=pd.concat([a,centers],axis=1); binary.update(centers.columns)
    families={**dict.fromkeys(primary,'primary'),**dict.fromkeys(secondary,'secondary'),
              **dict.fromkeys(centers.columns,'assessment_center'),
              **{s['covariate']:s['covariate_set'] for s in specs}}
    if a.columns.duplicated().any():
        raise ValueError('Duplicate columns after encoding')
    exclude={s['covariate']:s['exclude_ATC'] for s in specs if s['exclude_ATC'] is not None}
    print(f'\nComplete-case rows: {len(a):,} / {n_before:,}; drug-platform groups: {len(groups)}')
    print('Covariates per family:',pd.Series(families).value_counts().to_dict())
    if len(centers.columns)!=21:
        print('WARNING: expected 21 center indicators in v2; observed',len(centers.columns))
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(specs).to_csv(out/'covariate_continuity_column_mapping_v4.csv',index=False)
    print('Medication flag time definition:',flag_time_definition)
    # Exact v2 specification (1,095-day fixed uniform kernel, conventional).
    h=1095
    method='Conventional'
    results=[]; errors=[]
    for (platform,atc), group in a.groupby(['data_type','ATC']):
        print(f'Running {platform} / {atc}',flush=True)
        w=group.loc[group.relative_days.abs()<=h]
        same_day=int(w.relative_days.eq(0).sum())
        w=w.loc[w.relative_days.ne(0)]
        for col,family in families.items():
            if exclude.get(col)==atc:
                continue
            tmp=w[['relative_days',col]].dropna()
            pre=tmp.loc[tmp.relative_days.lt(0),col]; post=tmp.loc[tmp.relative_days.gt(0),col]
            npre,npost=len(pre),len(post)
            isbin=col in binary
            cp=int(pre.sum()) if isbin else np.nan
            cq=int(post.sum()) if isbin else np.nan
            sparse=bool(min(cp,cq,npre-cp,npost-cq)<5) if isbin else False
            pooled=np.sqrt((pre.var()+post.var())/2)
            key=dict(data_type=platform,ATC=atc,bandwidth='3_years',bandwidth_days=h,
                covariate=col,covariate_set=family,method=method,N_pre=npre,N_post=npost,
                N_same_day_excluded=same_day,N_missing_outcome=len(w)-len(tmp),
                N_cases_pre=cp,N_cases_post=cq,Sparse_binary=sparse,
                mean_pre=pre.mean(),mean_post=post.mean(),SD_pre=pre.std(),SD_post=post.std(),
                SMD=(post.mean()-pre.mean())/pooled if pooled>0 else np.nan)
            def fail(reason):
                errors.append(dict(**key,status='non_estimable',error=reason))
            if npre<30 or npost<30:
                fail('Fewer than 30 participants on at least one side'); continue
            if tmp[col].nunique()<2:
                fail('Constant or missing outcome'); continue
            if (tmp.loc[tmp.relative_days.lt(0),'relative_days'].nunique()<5 or
                tmp.loc[tmp.relative_days.gt(0),'relative_days'].nunique()<5):
                fail('Fewer than 5 distinct days on at least one side'); continue
            try:
                fit=rdrobust(y=tmp[col].to_numpy(dtype=float),x=tmp.relative_days.to_numpy(dtype=float),
                             c=0,p=1,q=2,kernel='uniform',h=[h,h],b=[h,h],masspoints='adjust')
                beta=np.asarray(fit.coef).ravel()[0]; se=np.asarray(fit.se).ravel()[0]
                pv=np.asarray(fit.pv).ravel()[0]; lo,hi=np.asarray(fit.ci)[0,:2]
                if not np.isfinite([beta,se,pv,lo,hi]).all() or se<=0 or not 0<=pv<=1:
                    fail('Non-finite or degenerate inference'); continue
                results.append(dict(**key,status='estimable',Beta=beta,SE=se,CI_lower=lo,
                    CI_upper=hi,P=pv,Standardized_RD_Beta=beta/pooled if pooled>0 else np.nan))
            except Exception as ex:
                fail(str(ex))
    r=pd.DataFrame(results); e=pd.DataFrame(errors)
    if e.empty:
        e=pd.DataFrame(columns=['data_type','ATC','bandwidth','bandwidth_days','covariate','covariate_set','method','status','error'])
    if r.empty:
        e.to_csv(out/'covariate_continuity_errors_v4.csv',index=False)
        raise RuntimeError('No estimable tests; inspect errors CSV')
    # BH correction separately across all drugs and platforms for each family.
    r['FDR_P']=np.nan
    for _,ix in r.groupby(['bandwidth','method','covariate_set']).groups.items():
        r.loc[ix,'FDR_P']=multipletests(r.loc[ix,'P'],method='fdr_bh')[1]
    r['FDR_significant']=r.FDR_P.lt(.05); r['Nominal_significant']=r.P.lt(.05)
    r['Absolute_SMD']=r.SMD.abs(); r['Absolute_standardized_RD']=r.Standardized_RD_Beta.abs()
    all_results=pd.concat([r,e],ignore_index=True,sort=False)
    if all_results.duplicated(['data_type','ATC','bandwidth','method','covariate']).any():
        raise RuntimeError('Duplicate result keys')
    expected=len(groups)*len(families)-sum(int((groups.index.get_level_values('ATC')==atc).sum()) for atc in exclude.values())
    if len(all_results)!=expected:
        raise RuntimeError(f'Expected {expected} attempts; obtained {len(all_results)}')
    all_results['error']=all_results.get('error',pd.Series(index=all_results.index,dtype=object))
    all_results['estimable']=all_results.status.eq('estimable')
    all_results['nominal_sig_count']=all_results['Nominal_significant'].eq(True)
    all_results['fdr_sig_count']=all_results['FDR_significant'].eq(True)
    all_results['sparse_count']=all_results['Sparse_binary'].eq(True)
    def summarize(keys):
        return all_results.groupby(keys,dropna=False).agg(N_attempted=('status','size'),
            N_tests=('estimable','sum'),N_nominal_significant=('nominal_sig_count','sum'),
            N_FDR_significant=('fdr_sig_count','sum'),median_absolute_SMD=('Absolute_SMD','median'),
            max_absolute_SMD=('Absolute_SMD','max'),median_absolute_RD=('Absolute_standardized_RD','median'),
            max_absolute_RD=('Absolute_standardized_RD','max'),N_sparse_binary=('sparse_count','sum')).reset_index().assign(
                N_non_estimable=lambda s:s.N_attempted-s.N_tests)
    family_summary=summarize(['bandwidth','method','covariate_set'])
    summary=summarize(['data_type','ATC','bandwidth','method','covariate_set'])
    significant=r[r.FDR_significant].sort_values(['covariate_set','FDR_P']).copy()
    # Write all results including failed tests; retain full numeric precision.
    for label,tab in [('results',r),('errors',e),('all_attempts',all_results.drop(columns=['estimable','nominal_sig_count','fdr_sig_count','sparse_count'])),
                      ('summary',summary),('significant',significant),('family_summary',family_summary)]:
        tab.to_csv(out/f'covariate_continuity_{label}_v4.csv',index=False)
    audit=_audit_v2(r,e,v2_results_path,out)
    info={'specification':{'kernel':'uniform','p':1,'q':2,'h':[h,h],'b':[h,h],
                           'method':method,'day_zero':'excluded','minimum_per_side':30,'min_unique_days_per_side':5,
                           'covariate_adjustment':'none','FDR':'BH per family across all drugs/platforms; estimable tests'},
          'n_groups':len(groups),'n_centers':len(centers.columns),'n_attempted':len(all_results),
          'n_estimable':len(r),'n_non_estimable':len(e),'missing_optional_indications':optional_missing,
          'flag_time_definition':flag_time_definition,'v2_audit':audit,
          'versions':{'python':sys.version.split()[0],**{n:_version(n) for n in ['rdrobust','numpy','pandas','statsmodels']}}}
    (out/'covariate_continuity_run_info_v4.json').write_text(json.dumps(info,indent=2,ensure_ascii=False),encoding='utf-8')
    print('\n'+family_summary.to_string(index=False))
    print('\nV2 verification:',audit)
    print(f'\nCompleted. {len(r):,} estimable / {len(all_results):,} attempts. Outputs: {out.resolve()}')
    return r,e,summary,significant,family_summary


def repository_root():
    script_dir = Path(__file__).resolve().parent
    for directory in (script_dir, *script_dir.parents):
        if (directory / ".git").exists():
            return directory
    if script_dir.parent.name == "analysis":
        return script_dir.parent.parent
    if (script_dir / "data").is_dir():
        return script_dir
    return script_dir.parent


def read_participant_csv(path):
    """Read EIDs consistently across CSVs, including optional lookup files."""
    return pd.read_csv(path, dtype={"eid": "string"}, low_memory=False)


def read_json_object(path):
    if path is None:
        return {}
    with path.open(encoding="utf-8") as handle:
        value = json.load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"{path}: expected a JSON object")
    return value


def main(argv=None):
    root = repository_root()
    parser = argparse.ArgumentParser(
        description="Run the fixed-window RDiT covariate continuity diagnostics (Table S24).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--input", type=Path, default=root / "data" / "processed_data" / "covariate_continuity_input.csv",
        help="Prepared participant-level analysis CSV",
    )
    parser.add_argument("--covariates", type=Path, help="Optional lookup CSV with one row per eid")
    parser.add_argument("--rx-flags", type=Path, help="Optional medication flag CSV with one row per eid")
    parser.add_argument(
        "--column-overrides", type=Path,
        help='JSON file mapping flag names to columns or [source, column] (df, cov, RX_FLAGS_DF)',
    )
    parser.add_argument(
        "--extra-concurrent-flags", type=Path,
        help="JSON file mapping extra medication columns to an excluded ATC code or null",
    )
    parser.add_argument(
        "--flag-time-definition", default="Not verified; author must document",
        help="Document the timing and definition of the co-medication flags",
    )
    parser.add_argument("--v2-results", type=Path, help="Optional original v2 results CSV for comparison")
    parser.add_argument(
        "--out-dir", type=Path, default=root / "result" / "covariate_continuity",
        help="Directory for aggregate results",
    )
    parser.add_argument(
        "--allow-partial-atlas", action="store_true",
        help="Allow a subset of drug-platform groups for a pilot run; omit for Table S24",
    )
    args = parser.parse_args(argv)
    for label, path in (
        ("--input", args.input), ("--covariates", args.covariates),
        ("--rx-flags", args.rx_flags), ("--column-overrides", args.column_overrides),
        ("--extra-concurrent-flags", args.extra_concurrent_flags),
        ("--v2-results", args.v2_results),
    ):
        if path is not None and not path.is_file():
            parser.error(f"{label}: file not found: {path}")
    return run_covariate_continuity_full(
        read_participant_csv(args.input),
        cov=read_participant_csv(args.covariates) if args.covariates is not None else None,
        rx_flags_df=read_participant_csv(args.rx_flags) if args.rx_flags is not None else None,
        column_overrides=read_json_object(args.column_overrides),
        extra_concurrent_flags=read_json_object(args.extra_concurrent_flags),
        output_dir=args.out_dir,
        v2_results_path=args.v2_results,
        flag_time_definition=args.flag_time_definition,
        require_full_atlas=not args.allow_partial_atlas,
    )


if __name__ == "__main__":
    main()
