"""Local-only preparation of externally acquired inputs. No data are downloaded or distributed here."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]

def stafford(path):
    fields=['patient','d','beta_times_1000','delta','production','J']
    d=pd.read_csv(path)
    if list(d.columns)!=fields or len(d)!=10 or sorted(d.patient.tolist())!=list(range(1,11)):
        raise ValueError('Expected Table 2, ten rows, with the supplied template columns.')
    if not np.isfinite(d.to_numpy(dtype=float)).all() or (d[fields[1:]]<=0).any().any():
        raise ValueError('All Table 2 parameters must be finite and positive.')
    d.sort_values('patient').to_csv(ROOT/'data/stafford_table2.csv',index=False)
    print('Prepared local Stafford input; verify every cell against Table 2.')

def actg(path):
    d=pd.read_csv(path,sep=r'\s+',encoding='utf-8-sig')
    required=['Obs.No','Patid','Day','log10(RNA)']
    if not set(required).issubset(d.columns):
        raise ValueError('Expected the original UTHealth text header: Obs.No Patid Day log10(RNA) CD4')
    d=d[required].apply(pd.to_numeric,errors='raise').sort_values('Obs.No')
    if len(d)!=361 or d.Patid.nunique()!=46 or d.duplicated(['Patid','Day']).any() or not np.isfinite(d.to_numpy()).all():
        raise ValueError('Expected 361 observations from 46 coded participants, with unique participant/day pairs.')
    if not np.array_equal(d['Obs.No'].to_numpy(),np.arange(1,362)) or not np.all(d[['Patid','Day']].to_numpy()%1==0):
        raise ValueError('Unexpected source row numbering or noninteger participant/day values.')
    cens=np.isclose(d['log10(RNA)'],1.6990,rtol=0,atol=1e-8)
    if not (d.loc[~cens,'log10(RNA)']>=2).all():
        raise ValueError('Unexpected assay censoring convention.')
    lines=['# Patient ID followed by day:log10(RNA) pairs, in original row order. CD4 not transcribed.']
    for pid,g in d.groupby('Patid',sort=False):
        lines.append(str(int(pid))+' '+' '.join(f'{int(day)}:{v:.4f}' for day,v in zip(g.Day,g['log10(RNA)'])))
    (ROOT/'data/actg315_transcription.txt').write_text('\n'.join(lines)+'\n')
    print('Prepared local ACTG input (361 observations; 46 participants; CD4 omitted). Do not redistribute.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--stafford',type=Path);p.add_argument('--actg',type=Path);a=p.parse_args()
    if not (a.stafford or a.actg):p.error('Provide --stafford or --actg or both.')
    if a.stafford:stafford(a.stafford)
    if a.actg:actg(a.actg)
