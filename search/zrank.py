from density import *
def rank():
 t=pd.concat([pd.read_csv(f) for f in dir.glob('densp*.csv')],ignore_index=True)
 # expected inner /outer volume ratio 0.014 for uniform 5d; allow 0.048 for gradients
 p=.05
 a=np.maximum(t.N-1,0);b=t.outer-t.N
 from scipy.special import xlogy
 t['Z']=np.sqrt(np.maximum(0,2*(xlogy(a,a/(p*(a+b)))+xlogy(b,b/((1-p)*(a+b))))))*(a/(a+b)>p)
 t=t[(t.N>=7)&(t.Z>3)].sort_values('Z',ascending=False)
 t['unknown']=((t.sep>np.maximum(.12,t.scale))|(abs(t.px-t.pl)>.18))&((t.sepH>np.maximum(.16,t.scale))|(t.dv>1.))
 t.to_csv(dir/'zscore.csv',index=False)
 print(len(t),t.unknown.sum())
 print(t[t.unknown]['patch k scale N outer ra dec pl pm pn ucc sep px hr sepH dv Z'.split()].head(10).round(2).to_string(index=False))
if __name__=='__main__':rank()
