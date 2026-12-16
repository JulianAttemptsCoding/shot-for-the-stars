from fetch import *
import matplotlib.pyplot as plt


def score(z,fit,w):
    dim = z[z.dm>.08]
    t = dim.t.to_numpy()
    nights = np.floor(t)
    counts = [len(np.unique(nights[abs(offsets(t-shift,fit)[0])<w]))
              for shift in np.arange(2000)*fit[1]/2000]
    inside = abs(offsets(z.t.to_numpy(),fit)[0])<w
    return dict(total=len(z),inside=sum(inside),deep=len(t),deep_inside=sum(inside&(z.dm>.08)),
                deep_nights=len(np.unique(nights)),matched_nights=counts[0],
                shifts_as_good=sum(np.array(counts)>=counts[0]))


def conjunction(e,w):
    f = np.array([90,270])*np.pi/180-np.deg2rad(w)
    E = np.arctan2(np.sqrt(1-e**2)*np.sin(f),e+np.cos(f))
    phase = (np.diff(E-e*np.sin(E))[0]/(2*np.pi))%1
    return max(phase,1-phase)


def report():
    events,ground_data,scores,models = [],[],[],[]
    fig,axes = plt.subplots(2,3,figsize=(12,5.1),sharex='col',sharey='row')
    for i,star in enumerate(STARS):
        tic,_,key,*_ = star
        e,lc,z,fit = check(star)
        events.append(e)
        ground_data.append(z)
        w = [.12,.06][i]
        rv = pd.read_csv(CACHE/f'alias_{key}_orb').iloc[0]
        alt = orbit(e,rv.period,'moment')
        phase = fit[2]/fit[1] if i==0 else np.nan
        predicted = conjunction(rv.eccentricity,rv.arg_periastron) if i==0 else np.nan
        models.append(dict(tic=tic,epoch_btjd=fit[0],period_days=fit[1],secondary_phase=phase,
                           rv_period=rv.period,rv_error=rv.period_error,rv_long_phase=predicted,
                           moment_period=alt[1],moment_epoch=alt[0]))
        assert abs(fit[1]-rv.period)<2*rv.period_error and e.offset_pix.max()<.3
        assert e.oc_min.abs().max()<2 and len(e)==[4,9][i]
        assert i or abs(phase-predicted)<.005
        comp,sep = neighbor(star)
        cases = [('target',z),('moment',z),('dense_oid',z[z.groupby('oid').t.transform('size')>100])]
        if (CACHE/f'alias_{comp[2]}_ztf').exists():
            cases.append((str(comp[0]),ground(comp)))
        for name,data in cases:
            scores.append(dict(tic=tic,test=name,half_width_d=w,
                               **score(data,alt if name=='moment' else fit,w)))
        dt,kind = offsets(lc.t.to_numpy(),fit)
        for j in range(len(fit)-1):
            a,b = axes[:,2*i+j]
            mask = (abs(dt)<2.5*w)&(kind==j)
            a.scatter(dt[mask]*24,lc.flux[mask],s=5,color='#175577',alpha=.55,lw=0)
            a.set_title(f'TIC {tic}   /   '+['Primary','Secondary'][j],fontsize=11,loc='left',weight='bold')
            sel = z[(z.secondary==j)&(abs(z.dt)<2.5*w)]
            for band,c in [('zg','#00886d'),('zr','#c64d22')]:
                pts = sel[sel.filtercode==band]
                b.scatter(pts.dt*24,pts.dm,s=15,color=c,alpha=.8,lw=0,label=band[-1])
            b.set_xlabel('Hours from TESS prediction')
            for ax in [a,b]:
                ax.axvspan(-w*24,w*24,color='#f6e7be',alpha=.5,zorder=-2)
                ax.axvline(0,color='#746a54',lw=.7,ls='--')
                ax.spines[['top','right']].set_visible(False)
                ax.grid(axis='y',alpha=.15)
                ax.set_xlim(-60*w,60*w)
    axes[0,0].set_ylabel('TESS relative flux')
    axes[1,0].set_ylabel('ZTF dimming (mag)')
    axes[1,0].set_ylim(.29,-.07)
    axes[1,0].legend(frameon=False,ncol=2,loc='lower left')
    fig.suptitle('Eclipses seen from space and the ground',x=.065,ha='left',weight='bold',fontsize=16)
    fig.tight_layout()
    fig.savefig(ROOT/'profiles.png',dpi=160)
    write(pd.concat(events),'timings')
    write(pd.concat(ground_data),'ztf')
    write(pd.DataFrame(scores),'checks')
    write(pd.DataFrame(models),'models')


if __name__=='__main__':
    report()
