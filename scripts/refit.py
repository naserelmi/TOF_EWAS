"""Independently select and refit restricted variants before comparing with PLINK."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t, chi2

parser = ArgumentParser(description=__doc__)
parser.add_argument('plink_dir', type=Path, help='Directory with archived PLINK files')
parser.add_argument('clinical_dir', type=Path, help='Directory with coded phenotypes')
parser.add_argument('output_dir', type=Path, help='Private output directory outside the repository')
args = parser.parse_args()
if not __debug__:
    parser.error('Run with assertions enabled to verify input consistency.')
repo = Path(__file__).resolve().parents[1]
if repo in [args.output_dir.resolve(), *args.output_dir.resolve().parents]:
    parser.error('Choose a private output directory outside the repository.')
args.output_dir.mkdir(parents=True, exist_ok=True)

base, ph, out = args.plink_dir, args.clinical_dir, args.output_dir
ids=pd.read_table(base/'plink_vcffiltered_wPhen.psam')['#IID']
fam=pd.read_table(base/'plink_vcffiltered.fam',header=None,sep=r'\s+')
assert ids.equals(fam[1]) and len(ids)==78 and ids.is_unique
y=pd.read_table(ph/'Phenotype.txt').set_index('IID').zscore.reindex(ids).values
present=np.isfinite(y)
assert present.sum()==77
scores=y[present]
# Require BED, BIM, PVAR to agree in shape, site order and allele coding.
a=np.fromfile(base/'plink_vcffiltered.bed',dtype=np.uint8)
assert a[:3].tolist()==[108,27,1]
bits=(a[3:].reshape(-1,20,1)>>np.arange(0,8,2,dtype=np.uint8))&3
g=np.array([2,-1,1,0],dtype=np.int8)[bits.reshape(-1,80)[:,:78]][:,present]
del bits
b=pd.read_table(base/'plink_vcffiltered.bim',header=None,names=['chr','id','cm','pos','alt','ref'])
p=pd.read_table(base/'plink_vcffiltered_wPhen.pvar',comment='#',header=None,usecols=[0,1,3,4,6],names=['chr','pos','ref','alt','filter'],dtype={'chr':str})
p=p[p.chr.isin([str(i) for i in range(1,23)])].reset_index(drop=True)
p.chr=p.chr.astype(int)
keys=['chr','pos','ref','alt']
assert p[keys].equals(b[keys]) and len(p)==len(g)==965872
# Independently select sites directly from the full genotype matrix, before loading PLINK statistics.
n=(g>=0).sum(1); ac=g.clip(min=0).sum(1); mac=np.minimum(ac,2*n-ac)
keep=(n>=.95*len(scores))&(mac>=10)&(mac>=.1*n)&(p['filter']=='PASS')&~p.duplicated(['chr','pos'],keep=False)
sel=p[keep].copy()
calls=g[keep]
print('Retained genotype records',len(sel),'with REF/REF',sum((calls==0).any(axis=1)))
# Restrict to estimable regressions and refit with explicit intercept and ALT dosage.
constant=np.array([np.ptp(raw[raw>=0])==0 for raw in calls])
print('Constant dosage exclusions',sum(constant),'every available genotype heterozygous',np.all(calls[constant][calls[constant]>=0]==1))
sel=sel.loc[~constant].copy()
calls=calls[~constant]
vals=[]
for raw in calls:
    ok=raw>=0
    x=raw[ok].astype(float); z=scores[ok]; N=len(x)
    x-=x.mean()
    if x@x==0: continue
    slope=(x@z)/(x@x)
    resid=z-z.mean()-slope*x
    se=np.sqrt((resid@resid)/(N-2)/(x@x))
    assert se>1e-10
    vals.append([N,sum(raw==0),sum(raw==1),sum(raw==2),slope,se,2*t.sf(abs(slope/se),N-2)])
assert len(sel)==len(vals)
col=['N','REF_REF','REF_ALT','ALT_ALT','beta_ALT','SE_refit','P_refit']
sel[col]=np.array(vals)
sel[col[:4]]=sel[col[:4]].astype(int)
s=pd.read_table(base/'filtered_nopca.zscore.glm.linear').rename(columns={'#CHROM':'chr','POS':'pos','REF':'ref','ALT':'alt'})
test=sel.merge(s,on=keys,how='left')
assert len(test)==len(sel) and test.P.notna().all() and test.N.eq(test.OBS_CT).all()
assert np.allclose(test.beta_ALT,np.where(test.A1==test.alt,test.BETA,-test.BETA),rtol=1e-5,atol=1e-9)
assert np.allclose(test.P_refit,test.P,rtol=1e-5,atol=1e-10)
print('OLS refits verified',len(test),'Minimum P',sel.P_refit.min(),'Bonferroni',.05/len(test),'crossings',sum(sel.P_refit<.05/len(test)),'lambda',np.median(chi2.isf(sel.P_refit,1))/chi2.isf(.5,1))
sel[keys+col].to_csv(out/'diagnostic_refits.tsv',index=False,sep='\t',float_format='%.10g')
