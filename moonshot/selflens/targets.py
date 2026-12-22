"""Self-lensing target list: Gaia DR4 orbits with K1, P 15-1000 d; minimum companion mass, conjunction time (companion in FRONT) with error, and predicted net pulse."""
import glob,numpy as np,pandas as pd
d=pd.concat([pd.read_csv(f) for f in glob.glob('../.moonshot-local/sl_q*.csv')+glob.glob('../.moonshot-local/sl_s*.csv')]).sort_values('semi_amplitude_primary_error').drop_duplicates('source_id'); print('orbits',len(d),d.solution_type.value_counts().to_dict())
d=d.dropna(subset=['mass_flame','radius_flame','t_periastron','eccentricity','arg_periastron']); e,P,K,M=d.eccentricity.values,d.period.values,d.semi_amplitude_primary.values,d.mass_flame.values; f=1.0361e-7*(1-e**2)**1.5*K**3*P; m=np.full(len(d),.5)
for _ in range(60): m=(f*(M+m)**2)**(1/3)
d['m2min']=m; w=np.radians(d.arg_periastron.values)
def conj(w,e,P,tp): nu=np.pi/2-w; E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); return tp+((E-e*np.sin(E))/2/np.pi%1)*P
tp=d.t_periastron.values+936.875; d['Tfront']=conj(w,e,P,tp)     # BTJD
d['Tback']=conj(w+np.pi,e,P,tp)   # companion BEHIND: a hot white dwarf disappears
# conjunction-time error at the Gaia epoch from K S/N (phase error ~ sK/K/2pi, valid for near-circular orbits), plus period drift to TESS epochs
d['sT']=np.hypot(d.semi_amplitude_primary_error/K/2/np.pi*P*1.2, d.period_error*np.abs(2500-1000)/P)
a=215.03*((M+m)*(P/365.25)**2)**(1/3); nu=np.pi/2-w; r=a*(1-e**2)/(1+e*np.cos(nu)); q=np.minimum(m,1.35)/1.44; R=.01125*np.sqrt(q**(-2/3)-q**(2/3)); d['net_ppm']=1e6*(8*2.1227e-6*m*r-R**2)/d.radius_flame**2; d['ptr']=d.radius_flame/r; d['T14_h']=P*24*d.radius_flame/a/np.pi*np.sqrt(1-e**2)/(1+e*np.cos(nu))
s=d[(d.m2min.between(.45,1.4))&(d.net_ppm>150)&(d.sT<.1*d.period)&(d.significance>10)]; s.to_csv('selflens/targets.csv',index=False)
print('selected',len(s),s.solution_type.value_counts().to_dict(),'| P<60:',(s.period<60).sum(),'| pure SB1:',(s.solution_type=='SB1').sum(),'| expected transiting if ALL companions were WDs',round(s.ptr.sum(),1)); print(s[['period','m2min','net_ppm','sT','T14_h','phot_g_mean_mag']].describe().round(2).loc[['25%','50%','75%']].to_string())
b=d[(d.m2min.between(.45,1.4))&d.period.between(30,300)&(d.sT<1.5)&(d.significance>10)&d.solution_type.str.contains('SB1')].copy(); nu2=np.pi/2-np.radians(b.arg_periastron)-np.pi; b['ptr']=b.radius_flame/(215.03*((b.mass_flame+b.m2min)*(b.period/365.25)**2)**(1/3)*(1-b.eccentricity**2)/(1+b.eccentricity*np.cos(nu2))); b.to_csv('selflens/targets_back.csv',index=False); print('occultation sample',len(b),b.solution_type.value_counts().to_dict(),'sum ptr %.1f'%b.ptr.sum())
f=d[(d.m2min.between(.05,1.4))&d.period.between(30,300)&(d.sT<1.5)&(d.significance>10)&d.solution_type.str.contains('SB1')]; f.to_csv('selflens/targets_front.csv',index=False); print('front-eclipse sample',len(f),'by m2 bin',np.histogram(f.m2min,[.05,.08,.15,.3,.45,1.4])[0].tolist(),'sum ptr %.0f'%f.ptr.sum())
