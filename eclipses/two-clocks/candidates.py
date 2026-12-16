"""Compare early-sector predictions with later TESS observations."""
from fetch import *
import matplotlib.pyplot as plt

SECTORS = {364822480:[14,15,16,41,54,55,56,81,82,83],
           454543162:[11,12,37,38,64,65],63894419:[7,33,34,87]}


def run(download=False):
    fig,axes = plt.subplots(2,3,figsize=(12,5.4))
    models,events = [],[]
    sample = pd.read_csv(ROOT/'screen.csv').set_index('tic')
    for col,(tic,sectors) in enumerate(SECTORS.items()):
        row = sample.loc[tic]
        key = str(tic)
        star = (tic,row.source_id,key,row.ra,row.dec,sectors)
        if download:
            fetch(star)
        blocks = [reduce_sector(star,i) for i in sectors]
        e = pd.DataFrame([r for rows,_ in blocks for r in rows]).sort_values('center')
        e['secondary'] = False
        lc = pd.concat([b for _,b in blocks])
        split = {364822480:41,454543162:38,63894419:34}[tic]
        e['late'] = e.sector>split
        rv = pd.read_csv(CACHE/f'alias_{key}_orb').query("solution_type=='SB1'").iloc[0]
        early = orbit(e[~e.late],rv.period)
        fit = orbit(e,rv.period)
        moment = orbit(e,rv.period,'moment')
        e['early_oc_min'] = offsets(e.center.to_numpy(),early)[0]*1440
        e['oc_min'] = offsets(e.center.to_numpy(),fit)[0]*1440
        events.append(e)
        near,dist = neighbor(star)
        print(tic,len(e),early,fit,moment,dist)
        print(e.groupby('sector')[['depth','offset_pix','wide_pix','early_oc_min','oc_min']].median().round(3))
        models.append(dict(tic=tic,source_id=row.source_id,epoch_btjd=fit[0],period_d=fit[1],
                           early_epoch=early[0],early_period=early[1],moment_period=moment[1],
                           rv_period=rv.period,rv_sigma=rv.period_error,neighbor=near[0],arcsec=dist,
                           count=len(e),late_count=e.late.sum(),max_prediction_min=e[e.late].early_oc_min.abs().max(),
                           max_offset=e.offset_pix.max(),max_wide=e.wide_pix.max()))
        a,b = axes[:,col]
        w = [5,4,8][col]
        for late,c,label in [(False,'#235675','Early'),(True,'#cb5726','Later')]:
            sub = lc[(lc.sector>split)==late]
            t = offsets(sub.t.to_numpy(),early)[0]*24
            mask = abs(t)<w
            a.scatter(t[mask],sub.flux[mask],s=4,alpha=.32,color=c,lw=0,rasterized=True)
            sub = e[e.late==late]
            b.scatter(sub.center,sub.early_oc_min,color=c,s=24,label=label)
        a.set_title(f'TIC {tic}   /   {fit[1]:.5f} d',fontsize=11,weight='bold')
        if col==2:
            a.set_title('TIC 63894419   /   prior report',fontsize=11,color='#943600',weight='bold')
        a.set_xlabel('Hours from early prediction')
        a.set_ylim([.90,.88,.81][col],1.045)
        b.set_xlabel('TESS time (BTJD)')
        b.axhline(0,color='#868686',ls='--',lw=.8)
        for ax in [a,b]:
            ax.grid(axis='y',alpha=.17)
            ax.spines[['top','right']].set_visible(False)
    axes[0,0].set_ylabel('Relative brightness')
    axes[1,0].set_ylabel('Timing residual (min)')
    axes[1,0].legend(frameon=False,fontsize=8)
    fig.suptitle('Do the eclipses return on schedule?',weight='bold',fontsize=16)
    fig.tight_layout()
    fig.savefig(ROOT/'predictions.png',dpi=160)
    write(pd.DataFrame(models),'candidates')
    write(pd.concat(events),'eclipses')


if __name__=='__main__':
    import sys
    run('--fetch' in sys.argv)
