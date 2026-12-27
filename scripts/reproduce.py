"""Reproduce the study-specific exome screen, fit checks and aggregate plots."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import combinations
from scipy.stats import chi2, t as student
from figures import make_figures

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

d, clinical, here = args.plink_dir, args.clinical_dir, args.output_dir
geno=pd.read_csv(d/'plink_vcffiltered_wPhen.psam',sep='\t')
fam=pd.read_csv(d/'plink_vcffiltered.fam',sep=r'\s+',header=None)
assert geno['#IID'].is_unique and geno['#IID'].equals(fam[1]) and len(geno)==78
assert geno.SEX.isna().all()
ph=pd.read_table(clinical/'Phenotype.txt')
local=pd.read_csv(clinical/'TOF_local.csv',dtype=str)
baseline=pd.read_csv(clinical/'TOF_zcores.csv',dtype={'LocalID':str})
check=ph.merge(local,left_on='IID',right_on='SampleID',how='left',validate='1:1').merge(
    baseline,on='LocalID',how='left',validate='1:1')
assert len(ph)==78 and ph.IID.equals(ph.FID) and (check.zScore==check.zscore).all()
y=ph.set_index('IID').zscore.reindex(geno['#IID']).to_numpy()
cross=geno.merge(local,left_on='#IID',right_on='SampleID',how='left',validate='1:1').merge(
    baseline,on='LocalID',how='left',validate='1:1')
assert np.allclose(cross.zScore,y,equal_nan=True) and np.isfinite(y).sum()==77
ok=np.isfinite(y)
print('Matched 77 of 78 genotype IDs. Matched values agree with the initial score sheet.')
# PLINK SNP-major BED, A1 in this BIM equals the PVAR ALT.
raw=np.fromfile(d/'plink_vcffiltered.bed',dtype=np.uint8)
assert raw[:3].tolist()==[108,27,1]
bits=(raw[3:].reshape(-1,20,1)>>np.arange(0,8,2,dtype=np.uint8))&3
g=np.array([2,-1,1,0],dtype=np.int8)[bits.reshape(-1,80)[:,:78]]
del bits
v=pd.read_table(d/'plink_vcffiltered.bim',header=None,names=['chr','id','cm','pos','alt','ref'])
p=pd.read_table(d/'plink_vcffiltered_wPhen.pvar',comment='#',header=None,usecols=[0,1,3,4,6],
                names=['chr','pos','ref','alt','filter'],dtype={'chr':str})
p=p[p.chr.isin(map(str,range(1,23)))].reset_index(drop=True)
p.chr=p.chr.astype(int)
key=['chr','pos','ref','alt']
assert v[key].equals(p[key]) and len(g)==len(p)==965872
p['unique_pos']=~p.duplicated(['chr','pos'],keep=False)
p['snv']=p.alt.str.fullmatch('[ACGT]') & p.ref.str.fullmatch('[ACGT]')
p['row']=np.arange(len(p))
p['n78']=(g>=0).sum(1)
ac=g.clip(min=0).sum(1)
p['mac78']=np.minimum(ac,2*p.n78-ac)
print('All autosomal genotype cells missing', (g<0).mean())
h=g[:,ok]
for k,name in enumerate(['homref','het','homalt']):
    p[name]=(h==k).sum(1)
p['n']=p.homref+p.het+p.homalt
p['a']=p.het+2*p.homalt
p['mac']=np.minimum(p.a,2*p.n-p.a)
# Match by alleles, usable N and ALT copies. Preserve order for repeated records.
s=pd.read_table(d/'filtered_nopca.zscore.glm.linear').rename(columns={'#CHROM':'chr','POS':'pos','REF':'ref','ALT':'alt','OBS_CT':'n'})
assert s.TEST.eq('ADD').all() and s.ERRCODE.eq('.').all() and s.P.between(0,1).all() and s.P.min()>0
altac=np.where(s.A1==s.alt,s.A1_FREQ,1-s.A1_FREQ)*2*s.n
s['a']=np.rint(altac).astype(int)
assert abs(altac-s.a).max()<0.0001
sk=key+['n','a']
for tab in (p,s):
    tab['occ']=tab.groupby(sk,sort=False).cumcount()
w=s.merge(p,on=sk+['occ'],how='left',validate='1:1')
assert len(w)==325488 and w.row.notna().all() and w.row.is_monotonic_increasing
assert ((w.A1==w.ref)|(w.A1==w.alt)).all()
w['A1_carriers']=np.where(w.A1==w.ref,w.homref,w.homalt)+w.het
w['ALT_carriers']=w.homalt+w.het
w['maf']=w.mac/(2*w.n)
# Check the selected study records against least-squares fits using observed genotypes.
vlist=[(12,6905798,3),(15,100402839,3),(14,96398037,3),(19,48703291,3),
       (19,8932740,3),(15,39016881,3),(2,95950411,39),(9,132988098,21)]
out=[]
for chrom,pos,n in vlist:
    rows=w[(w.chr==chrom)&(w.pos==pos)&(w.n==n)]
    assert len(rows)==1
    r=rows.iloc[0].copy()
    gt=g[int(r.row)]
    keep=ok&(gt>=0)
    x=gt[keep] if r.A1==r.alt else 2-gt[keep]
    yy=y[keep]
    X=np.column_stack((np.ones(n),x))
    coef=np.linalg.lstsq(X,yy,rcond=None)[0]
    rss=np.sum((yy-X@coef)**2)
    assert abs(coef[1]-r.BETA)<1e-5
    assert abs(2*student.sf(abs(r.T_STAT),n-2)/r.P-1)<0.0001
    r['refit_beta']=round(coef[1],8)
    r['df']=n-2
    r['exact_fit']=rss<1e-20
    if n==3:
        assert r.exact_fit and r.het==2 and r.homalt==1 and np.ptp(yy[x==1])==0
    else:
        t=coef[1]/np.sqrt(rss/(n-2)/np.sum((x-x.mean())**2))
        assert abs(2*student.sf(abs(t),n-2)/r.P-1)<1e-4
    out.append(r)
cols=key+['A1','n','homref','het','homalt','A1_carriers','ALT_carriers','mac','maf',
          'filter','unique_pos','ERRCODE','BETA','refit_beta','df','exact_fit','SE','T_STAT','P']
pd.DataFrame(out)[cols].to_csv(here/'Table_2_check.tsv',sep='\t',index=False)
def inflation(P):
    return np.median(chi2.isf(P,1))/chi2.isf(.5,1)
freq=w[(w.mac>=10)&(w.maf>=.05)]
high=freq[freq.n>=.95*ok.sum()]
restricted=high[high['filter'].eq('PASS')&high.unique_pos]
sets={'Archived':w,'MAF and MAC':freq,'Plus 95% completeness':high,'Plus PASS and unique position':restricted}
results=[]
for label,r in sets.items():
    cut=.05/len(r)
    results.append([label,len(r),len(r.drop_duplicates(key)),r.n.median(),cut,r.P.min(),sum(r.P<cut),inflation(r.P),sum(r.homref==0)])
    if label=='Archived':
        print('Threshold crossings with n=3:',sum((r.P<cut)&(r.n==3)))
summary=pd.DataFrame(results,columns=['Cumulative screen','Rows','Distinct allele keys','Median N','Bonferroni','Smallest P','Below Bonferroni','Lambda GC','No REF/REF'])
summary.to_csv(here/'Screening.tsv',sep='\t',index=False)
print(summary.to_string(index=False))
assert len(restricted)==3628 and restricted.homref.eq(0).all()
# Between-family KING-robust estimator, Manichaikul et al. (2010), Eq. 11.
# Check use of the formula only. This marker set is unsuitable for pedigree calls.
pairs=[]
for fraction in [.95,1.]:
    mask=p.snv&p.unique_pos&p['filter'].eq('PASS')&(p.n78>=78*fraction)&(p.mac78>=10)&(p.mac78>=.1*p.n78)
    gg=g[mask]
    scores=[]
    for i,j in combinations(range(78),2):
        a,b=gg[:,i],gg[:,j]
        valid=(a>=0)&(b>=0)
        a,b=a[valid],b[valid]
        het=min((a==1).sum(),(b==1).sum())
        assert het>0
        scores.append(.5-((a-b)**2).sum()/(4*het))
    pairs.append([fraction,len(gg),(gg==0).sum(),len(scores),np.median(scores),sum(np.array(scores)>.0884)])
print('Diagnostics only. No relative classification.',pairs)
pd.DataFrame(pairs,columns=['Minimum completeness','SNPs','REF/REF calls','Pairs','Median coefficient','Above 0.0884']).to_csv(here/'Kinship_diagnostics.tsv',sep='\t',index=False)
make_figures(w, restricted, inflation, here)
