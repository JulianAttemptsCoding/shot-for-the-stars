"""Field, quality and magnitude checks for a candidate group."""
from verify import *
from scipy.stats import spearmanr
def profile(name,t):
    x=t[t.r<6]
    print(name,len(x),round(sum(t.r.between(12,28))*36/640,1),np.median(grid_check(t)) if name!='early release' else 'limited field')
profile('all bright within query',g[g.phot_g_mean_mag<18.5])
profile('early release',g3[(g3.z<2.5)&(g3.phot_g_mean_mag<18.5)])
profile('tighter astrometry',g[(g.ruwe<1.2)&(g.z<2.5)&(g.phot_g_mean_mag<18.5)])
print('age and distance',read('xp20282')[['age_gspphot','distance_gspphot']].median().to_dict())
print('radial velocity counts',f.radial_velocity.notna().sum(),len(read('lrs20282')))
x=z[z.ipd_frac_multi_peak==0]
print('clean sequence',len(x),spearmanr(x.bp_rp,x.phot_g_mean_mag).statistic)
cl=read('cassclose')
dist=cKDTree(xyz(cl)).query(xyz(s),k=2)[0][:,1]*206265
print('nearest neighbour in full source cone, arcsec',dist.min(),sum(dist<2))
r=read('cassvari_classifier_result')
print('variability',r.prob_ecl.iloc[0],len(read('cassvari_eclipsing_binary')))
# Compare independent spatial controls for the same stars within the full velocity domain.
bright=g[(g.phot_g_mean_mag<18.5)&(g.r<6)]
rows=[]
for ang in np.arange(72)*2*np.pi/72:
    for shift in [.45,.9,1.5]:
        test=np.hypot((bright.pmra-pm-shift*np.cos(ang))/np.hypot(bright.pmra_error,.05),(bright.pmdec-pn-shift*np.sin(ang))/np.hypot(bright.pmdec_error,.05))
        matched=(test<2.5)&(abs(bright.parallax-pl)<2.5*np.hypot(bright.parallax_error,.02))
        rows.append([shift,ang,matched.sum()])
trial=pd.DataFrame(rows,columns=['shift_mas_year','angle_radians','count'])
trial.to_csv(out/'velocity_controls.csv',index=False)
print(trial.groupby('shift_mas_year')['count'].agg(['median','max']))
from scipy.stats import chi2
for stars in [s,x]:
    for key in ['parallax','pmra','pmdec']:
        values=stars[key].values
        sigma=stars[key+'_error'].values
        w=1/sigma**2
        avg=np.average(values,weights=w)
        dof=len(values)-1
        chisquare=sum(w*(values-avg)**2)
        print(key,len(stars),round(avg,4),round(sum(w)**(-.5),4),round(chisquare,2),dof,round(chi2.sf(chisquare,dof),4))
from scipy.optimize import minimize_scalar
for stars in [s,x]:
    def neglog(sig):
        cost=0
        for col in ['pmra','pmdec']:
            value=stars[col].to_numpy()
            variance=stars[col+'_error'].to_numpy()**2+sig**2
            mu=np.average(value,weights=1/variance)
            cost+=np.sum(np.log(variance)+(value-mu)**2/variance)
        return cost/2
    best=minimize_scalar(neglog,bounds=(0,.2),method='bounded')
    print('motion dispersion in mas/yr',len(stars),best.x,'rough km/s at 4 kpc',best.x*4.74047*4)
