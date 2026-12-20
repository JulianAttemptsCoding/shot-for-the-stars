from photometry_data import *
sample=pd.read_csv(HERE/'prior_screen.csv')
for i in [15,12,28,0,13]:
    row=next(sample[sample.row==i].itertuples())
    for sector in sectors(row):
        try:
            p=cut(row,sector)
            print(p.name,p.stat().st_size,flush=True)
        except Exception as e:
            print(i,sector,str(e)[:120],flush=True)
